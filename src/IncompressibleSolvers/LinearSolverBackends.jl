#############################################################################
# Linear-solver backend selection
#############################################################################
#
# Three backends, selected by `AdjointSolverParameters(linear_backend = ...)`:
#
#   :cpu    UMFPACK LU (Gridap `LUSolver`). Direct and robust. On several ranks
#           the matrix is gathered on MAIN and factorized there: the exact
#           verification solve, not the production one. Default.
#   :petsc  PETSc KSP with the options prefix `adj_`, configured by
#           `AdjointSolverParameters.petsc_options` (default: GMRES with
#           additive Schwarz, LU on each rank's block; no parallel direct
#           solver, owner 2026-12-19). Requires the whole solve to run inside
#           `with_petsc(solverp) do ... end`.
#   :block  GridapSolvers FGMRES preconditioned by a block-triangular
#           velocity/pressure splitting with a Cahouet-Chabard pressure Schur
#           approximation. Serial today, distributed-ready.
#
# Backends that need to know about the FE spaces (`:block`) receive a
# `SolverContext`; the others ignore it.
#############################################################################

"""
    SolverContext(; P, Q, dΩ, ν, τ)

Everything a linear-solver backend may need beyond the assembled matrix:

- `P`, `Q`  — pressure trial/test space (to assemble the Schur approximation)
- `dΩ`      — volume measure
- `ν`       — kinematic viscosity
- `τ`       — effective time scale of the stage operator: `θ*dt` for a transient
              solve, `Inf` for a steady one (see [`schur_biform`](@ref)).

The default (all-`nothing`) context is what the backends that ignore it get.
"""
@with_kw struct SolverContext
    P::Any = nothing
    Q::Any = nothing
    dΩ::Any = nothing
    ν::Float64 = 0.0
    τ::Float64 = Inf
end

"Backends whose matrices must be assembled block-wise (velocity/pressure blocks)."
needs_block_assembly(backend::Symbol) = backend === :block

"""
    multifield_style(backend)

`MultiFieldStyle` for the velocity/pressure product space: block-wise for the
`:block` backend (GridapSolvers block preconditioners index the blocks
directly), Gridap's default interleaved layout otherwise.
"""
multifield_style(backend::Symbol) =
    needs_block_assembly(backend) ? BlockMultiFieldStyle() : ConsecutiveMultiFieldStyle()

#############################################################################
# PETSc
#############################################################################

"Options prefix of VA's PETSc solvers: their options in `AdjointSolverParameters.petsc_options` start with `-adj_`."
const PETSC_PREFIX = "adj_"

function adj_kspsetup(ksp)
    GridapPETSc.@check_error_code GridapPETSc.PETSC.KSPSetOptionsPrefix(ksp[], PETSC_PREFIX)
    GridapPETSc.@check_error_code GridapPETSc.PETSC.KSPSetFromOptions(ksp[])
end

"""
    with_petsc(f, solverp::AdjointSolverParameters; stage = "the PETSc session")

Run `f()` in a PETSc session of its own, configured with `solverp.petsc_options`
and `solverp.mesh_petsc_options`, and finalize PETSc after it. Collective: every
rank calls it. The optimization opens one session per design, around
the whole design step (mesh motion, SVMS primal, adjoint, gradient), not one per
solve. Needed around any solve with `linear_backend = :petsc`, and around an SVMS
primal that should not open and close a session of its own:

    with_petsc(adjp.solver.solverp) do
        ...   # one design
    end

VA's solvers read the options with the prefixes `adj_` (adjoint, `-adj_ksp_type ...`)
and `mesh_` (mesh motion), so they do not mix with SVMS's `vel_`/`pres_` options,
which SVMS adds to the session itself.

No PETSc object may outlive the session: one still referenced when PETSc is
finalized keeps its handle, and its finalizer may destroy it later, in another
session. So `f` returns plain Julia data, and before finalizing,
[`check_petsc_objects`](@ref) warns if any PETSc object is left.
"""
function with_petsc(f::Function, solverp::AdjointSolverParameters; stage::AbstractString="the PETSc session")
    GridapPETSc.Init(args=split(solverp.petsc_options * " " * solverp.mesh_petsc_options))
    out = f()
    check_petsc_objects(stage)
    GridapPETSc.Finalize()
    return out
end

"""
    petsc_objects_left() -> Int

Collective. The number of PETSc objects of GridapPETSc still alive, after a full
garbage collection, the largest over the MPI ranks. Objects no longer referenced are
destroyed by that collection; those left are still referenced somewhere.

It reads GridapPETSc's internal counter `_NREFS` (GridapPETSc 0.5.3 and 0.5.9; SVMS
reads it too), which counts the vectors, matrices, solvers and index sets it creates.
"""
function petsc_objects_left()
    GC.gc()
    return MPI.Allreduce(GridapPETSc._NREFS[], max, MPI.COMM_WORLD)
end

"""
    check_petsc_objects(stage) -> Int

Collective. Warn, on the main rank, if PETSc objects are still alive after `stage`
(see [`petsc_objects_left`](@ref)), and return their number. Called at the end of
every PETSc session, and inside a design after each stage, to locate a leak: drop
the reference that keeps the object, or destroy it with `GridapPETSc.Finalize(obj)`.
The run goes on (owner, 2026-12-18); the tests fail on a nonzero count.
"""
function check_petsc_objects(stage::AbstractString)
    n = petsc_objects_left()
    n == 0 || MPI.Comm_rank(MPI.COMM_WORLD) != 0 ||
        @warn "$n PETSc objects are still alive after $stage: they would outlive the PETSc session of this " *
              "design. Something still references them (see check_petsc_objects)."
    return n
end

#############################################################################
# Block-preconditioned Krylov (GridapSolvers)
#############################################################################

"""
    schur_biform(ctx::SolverContext)

Cahouet-Chabard-style approximation of the pressure Schur complement
`S = B A⁻¹ Bᵀ` of the velocity/pressure system, as a single bilinear form:

    ŝ(p,q) = τ ∫ ∇p⋅∇q  +  (1/ν) ∫ p q

The two limits it interpolates between:

- `τ = θ·dt → 0` (small time step): the velocity block is mass-dominated,
  `A ≈ M/(θ dt)`, hence `S ≈ θ dt · Lp` — the pressure Laplacian term.
- `τ → ∞` (steady problem): the velocity block is diffusion-dominated,
  `A ≈ νK`, hence `S ≈ Mp/ν` — the pressure mass term.

Summing the two operators (rather than their inverses, as in the original
Cahouet-Chabard preconditioner) costs one solve per application instead of two
and is the variant normally used in practice; it is spectrally equivalent to
`S` uniformly in `dt` for Stokes and degrades gracefully with Reynolds number.
"""
function schur_biform(ctx::SolverContext)
    @unpack dΩ, ν, τ = ctx
    # a steady solve has no mass term: drop the Laplacian contribution rather
    # than multiplying it by Inf
    τ_eff = isfinite(τ) ? τ : 0.0
    return (p, q) -> ∫(τ_eff * (∇(p) ⋅ ∇(q)) + (1 / ν) * (p * q))dΩ
end

"""
    block_schur_solver(ctx::SolverContext; kwargs...)

FGMRES preconditioned by an upper block-triangular velocity/pressure solver:

    │ A  B │        │ Ã  B │⁻¹
    │ Bᵀ C │   ≈    │ 0  S̃ │

with `Ã` the assembled velocity block (solved by `solver_u`) and `S̃` the
[`schur_biform`](@ref) approximation of the pressure Schur complement (solved
by `solver_p`). The off-diagonal `B` block is taken straight from the assembled
system (`LinearSystemBlock`), so the preconditioner tracks the current
linearization for free.

Both block solves default to `LUSolver()`. That already beats the monolithic LU
— each block is much smaller and far better conditioned than the saddle-point
system — while keeping the method as robust as a direct solver. For the
distributed case, substituting `PETScLinearSolver()` or `GMGLinearSolver` per
block is the only change needed; the block structure is unchanged.
"""
function block_schur_solver(ctx::SolverContext;
    solver_u=LUSolver(), solver_p=LUSolver(),
    m::Int=30, rtol::Float64=1e-8, maxiter::Int=200, verbose::Bool=false)

    isnothing(ctx.Q) && error(
        "linear_backend = :block needs a SolverContext carrying the pressure spaces; " *
        "it cannot be built from `linear_solver(:block)` alone.")

    blocks = [LinearSystemBlock() LinearSystemBlock();
        LinearSystemBlock() BiformBlock(schur_biform(ctx), ctx.P, ctx.Q)]
    precond = BlockTriangularSolver(blocks, [solver_u, solver_p])

    return FGMRESSolver(m, precond; rtol=rtol, maxiter=maxiter, verbose=verbose)
end

#############################################################################
# Dispatch
#############################################################################

const LINEAR_BACKENDS = (:cpu, :petsc, :block)

"""
    linear_solver(backend::Symbol, [ctx::SolverContext])

Build the Gridap `LinearSolver` of the requested backend:
- `:cpu`   -> `LUSolver()` (UMFPACK, default)
- `:petsc` -> `PETScLinearSolver` with the options prefix `adj_` (requires an enclosing [`with_petsc`](@ref))
- `:block` -> [`block_schur_solver`](@ref) (needs a populated `ctx`)
"""
linear_solver(backend::Symbol) = linear_solver(backend, SolverContext())

function linear_solver(backend::Symbol, ctx::SolverContext)
    backend === :cpu && return LUSolver()
    backend === :petsc && return GridapPETSc.PETScLinearSolver(adj_kspsetup)
    backend === :block && return block_schur_solver(ctx)
    throw(ArgumentError("linear_backend must be one of $LINEAR_BACKENDS, got :$backend"))
end
