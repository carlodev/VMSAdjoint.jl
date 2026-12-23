#############################################################################
# VA's linear solver: PETSc
#############################################################################
#
# VA solves its coupled velocity–pressure systems (the adjoint, steady and
# unsteady, and the steady Picard primal) with PETSc only, distributed over the
# MPI processes, as SVMS solves its own (owner, 2026-12-20: the UMFPACK backend
# `:cpu`, which gathered the matrix on one process, and the GridapSolvers
# backend `:block` are gone). The options are `AdjointSolverParameters.
# petsc_options`, prefix `adj_`: a monolithic Krylov solver, or PETSc's field
# split with VA's velocity and pressure rows (PETScFieldSplit.jl). The setup
# and the in-place update of the PETSc matrix are SVMS's (`create_PETSc_setup`,
# `numerical_setup!` of a `VMSPETScNS`).
#############################################################################

"Options prefix of VA's PETSc solvers: their options in `AdjointSolverParameters.petsc_options` start with `-adj_`."
const PETSC_PREFIX = "adj_"

"""
    with_petsc(f, solverp::AdjointSolverParameters; stage = "the PETSc session")

Run `f()` in a PETSc session of its own, configured with `solverp.petsc_options`
and `solverp.mesh_petsc_options`, and finalize PETSc after it. Collective: every
rank calls it. The optimization opens one session per design, around
the whole design step (mesh motion, SVMS primal, adjoint, gradient), not one per
solve:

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
    register_schur_complement()   # PETSc 3.15.2 forgets it from the second session on
    out = f()
    check_petsc_objects(stage)
    GridapPETSc.Finalize()
    return out
end

"""
    in_petsc_session(f, solverp::AdjointSolverParameters; stage)

Collective. Run `f()` in the PETSc session already open (the design's, with its
options), or in a session of its own ([`with_petsc`](@ref) with `solverp`) when
none is, as SVMS's `solve_case` does. The adjoint and the Picard primal run in it,
so they can be called alone, outside an optimization.
"""
in_petsc_session(f::Function, solverp::AdjointSolverParameters; stage::AbstractString) =
    GridapPETSc.Initialized() ? f() : with_petsc(f, solverp; stage)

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
# The solver of the coupled systems
#############################################################################

"""
    CoupledPETScSolver(field_split = nothing)

The Gridap `LinearSolver` of VA's coupled velocity–pressure systems: the adjoint,
steady and unsteady, and the steady Picard primal. PETSc's KSP with the options
prefix `adj_` (`AdjointSolverParameters.petsc_options`), set up by SVMS's
`create_PETSc_setup`; when the options choose the preconditioner `fieldsplit`, its
splits `u` and `p` are the rows of `field_split` ([`FieldSplitRows`](@ref)). It
runs in a PETSc session ([`with_petsc`](@ref)), on distributed matrices (VA is
distributed-only: one part per MPI process). Build it with [`coupled_solver`](@ref).

One PETSc matrix and one KSP serve every system the solver is given, as in SVMS's
time loop: the first numerical setup creates them, each next one copies the new
values into the same matrix (SVMS's `numerical_setup!` of a `VMSPETScNS`, through
`copy_to_petsc!`), so PETSc keeps its symbolic setup (the additive Schwarz
subdomains, the symbolic LU factorization of each block) and only refactorizes.
The systems must have the same sparsity pattern: the same spaces and the same
forms, as the chunks of the unsteady adjoint and the Picard sweeps have;
`copy_to_petsc!` throws otherwise. SVMS's `solve!` of a `VMSPETScNS` also skips the
full garbage collection that GridapPETSc's own runs before every distributed solve.

[`release!`](@ref) destroys the matrix and the KSP: call it, inside the session,
when the solver is done.
"""
mutable struct CoupledPETScSolver <: LinearSolver
    field_split::Union{Nothing,FieldSplitRows}
    setup::Union{Nothing,VMSPETScNS}
    "numerical setups so far: the first created the PETSc matrix and KSP, the others copied into them"
    setups::Int
end
CoupledPETScSolver(field_split::Union{Nothing,FieldSplitRows}=nothing) = CoupledPETScSolver(field_split, nothing, 0)

"""
    coupled_solver(Y, D) -> CoupledPETScSolver

Collective. The [`CoupledPETScSolver`](@ref) of the systems assembled on the
velocity–pressure test space `Y` of dimension `D`, with their velocity and pressure
rows ([`field_split_rows`](@ref)) for a field split.
"""
coupled_solver(Y, D::Integer) = CoupledPETScSolver(field_split_rows(Y, D))

struct CoupledPETScSS <: SymbolicSetup
    solver::CoupledPETScSolver
end

Algebra.symbolic_setup(s::CoupledPETScSolver, ::AbstractMatrix) = CoupledPETScSS(s)

function Algebra.numerical_setup(ss::CoupledPETScSS, A::AbstractMatrix)
    s = ss.solver
    s.setups += 1
    if isnothing(s.setup)
        s.setup = create_PETSc_setup(A, petsc_ksp_setup(PETSC_PREFIX, s.field_split))
    else
        update_matrix!(s, A)
    end
    return s.setup
end

# SVMS's update of the PETSc matrix and KSP. SVMS prints an unlabelled `@time` of its
# copy there, on every rank: it is discarded, and MAIN says what was done.
function update_matrix!(s::CoupledPETScSolver, A::AbstractMatrix)
    seconds = @elapsed redirect_stdout(devnull) do
        numerical_setup!(s.setup, A)
    end
    @info_main "Coupled system, matrix $(s.setups): new values copied into the PETSc matrix and KSP set up " *
               "in $(round(seconds, digits=2))s ($(num_ranks()) MPI processes)"
    return s
end

"""
    release!(s::CoupledPETScSolver) -> s

Collective; in the PETSc session of the solves. Destroy the PETSc matrix and the
KSP of `s`, now rather than at a later garbage collection. A later solve with `s`
creates new ones.
"""
function release!(s::CoupledPETScSolver)
    isnothing(s.setup) && return s
    ns = s.setup.ns
    GridapPETSc.Finalize(ns)     # the KSP
    GridapPETSc.Finalize(ns.B)   # the matrix
    destroy_petsc_objects()      # SVMS's: PETSc's registered destructions, collective
    s.setup = nothing
    return s
end
