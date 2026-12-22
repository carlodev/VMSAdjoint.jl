#############################################################################
# The mesh of an airfoil: AirfoilGmsh's options
#############################################################################

const MeshOption = Union{DomainMeshDivisions,DomainInfo,BoundaryLayer,HybridSizes}

"""
    AirfoilMesh(options...; folder = "MeshFiles")

How VA meshes an airfoil, with AirfoilGmsh: its options, in any order and each at most once:
- `DomainMeshDivisions`: the node counts (airfoil surfaces, leading edge, wake, ...);
- `DomainInfo`: the domain, the angle of attack `AoA`, the element type (`elements = :quad` or `:tri`), structured or
  hybrid (`hybrid`), the boundary layer of a hybrid mesh (`bl_mesh`);
- `BoundaryLayer`: the stretched cells at the wall (the refinement band of the structured mesh);
- `HybridSizes`: the element sizes of a hybrid mesh, which it requires (default `HybridSizes()`).

A missing option takes AirfoilGmsh's default, except `DomainInfo`, which defaults to `DomainInfo(dimension = 2)`:
AirfoilGmsh's own default is 3D. The `.geo` and `.msh` files are written in `folder`.

The angle of attack is `DomainInfo.AoA` ([`angle_of_attack`](@ref)): AirfoilGmsh rotates the airfoil nose up about
the origin, and the free stream is along +x.

A mesh has one element type, as Gridap needs:
- structured C-mesh (`hybrid = false`): `elements = :quad` or `:tri`;
- hybrid mesh (`hybrid = true`), a boundary layer inside an unstructured far field: `elements = :tri`, or
  `elements = :quad` with `bl_mesh = :structured`. A `:field` boundary layer recombined into quadrilaterals leaves a
  few triangles, which GridapGmsh cannot read, so that combination is refused.

AirfoilGmsh's README, "The meshes of VMSAdjoint", gives the options of the two meshes VA built with its own Gmsh code
before AirfoilGmsh.
```julia
# structured C-mesh of triangles
AirfoilMesh(DomainInfo(dimension = 2, AoA = 2.5, C = 8.0, L = 8.0, elements = :tri),
            BoundaryLayer(H_levels = 0.35, N_levels = 50, G = 1.15))
# triangles with a boundary layer inside an unstructured far field
AirfoilMesh(DomainInfo(dimension = 2, AoA = 2.5, C = 3.0, L = 3.0, elements = :tri, hybrid = true),
            BoundaryLayer(H_levels = 0.01, N_levels = 24, G = 1.12), HybridSizes())
```
"""
struct AirfoilMesh <: MeshInfo
    divisions::DomainMeshDivisions
    domain::DomainInfo
    boundary_layer::BoundaryLayer
    sizes::Union{Nothing,HybridSizes}
    folder::String
    function AirfoilMesh(divisions::DomainMeshDivisions, domain::DomainInfo, boundary_layer::BoundaryLayer,
                         sizes::Union{Nothing,HybridSizes}, folder::AbstractString)
        domain.hybrid || sizes === nothing ||
            throw(ArgumentError("HybridSizes applies to hybrid meshes only: set DomainInfo(hybrid = true)"))
        if domain.hybrid && domain.elements isa AirfoilGmsh.QUAD && domain.bl_mesh === :field
            throw(ArgumentError("a hybrid mesh of quadrilaterals needs DomainInfo(bl_mesh = :structured): a :field " *
                                "boundary layer recombined into quadrilaterals leaves triangles, and Gridap reads one " *
                                "element type per mesh. Use elements = :tri, or bl_mesh = :structured"))
        end
        sizes = domain.hybrid && sizes === nothing ? HybridSizes() : sizes
        return new(divisions, domain, boundary_layer, sizes, String(folder))
    end
end

function AirfoilMesh(options::MeshOption...; folder::AbstractString = "MeshFiles")
    function option(::Type{T}, default) where {T}
        given = filter(o -> o isa T, options)
        length(given) <= 1 || throw(ArgumentError("AirfoilMesh: $(length(given)) options of type $T given, at most one"))
        return isempty(given) ? default : only(given)
    end
    return AirfoilMesh(option(DomainMeshDivisions, DomainMeshDivisions()), option(DomainInfo, DomainInfo(dimension = 2)),
                       option(BoundaryLayer, BoundaryLayer()), option(HybridSizes, nothing), folder)
end

"""
    angle_of_attack(mesh::AirfoilMesh)
    angle_of_attack(case)

The angle of attack, in degrees, of a mesh, or of a flow case through its `AirfoilMesh`: the airfoil is rotated
nose up by it about the origin, and the free stream is along +x.
"""
angle_of_attack(m::AirfoilMesh) = m.domain.AoA
angle_of_attack(case::VelocityBoundaryCase) = angle_of_attack(mesh_params(case).meshinfo)


#############################################################################
# The finite-element setting on one mesh
#############################################################################

"""
    AdjFEProblem

The finite-element setting of VA's adjoint, and of its steady verification
primal, on one mesh; built by `AdjFEProblem(model, simcase)`.

- `model`: the mesh, a GridapDistributed model (one part per MPI process,
  `va_parts`): VA is distributed-only (phase 5).
- `V`, `Q`: the adjoint test spaces, with the adjoint boundary conditions:
  velocity Dirichlet on `airfoil`, `outlet` and `limits` (every component, as
  SVMS's primal), pressure Dirichlet on `inlet`. The trial
  spaces are built per solve, because the airfoil value -dJ/d[CD, CL] changes
  from one adjoint to the next.
- `Ω`, `dΩ`: the volume triangulation and its measure, of quadrature degree
  `degree = 2·order`, as SVMS.
- `stab_coeff`: SVMS's `compute_stab_coeff(simcase, Ω, D)`, which depends on
  the mesh only.
- `sides`: `tag => WallForce(model, tag, order, ν)` (SVMS), one per side of the
  airfoil, from the mesh tags (`side_tags`): `airfoil_top`, `airfoil_bottom`
  and, on a blunt trailing edge, `airfoil_base`. Their measure `dΓ` (each face
  once, no ghost faces) and normal `n_Γ` (from the body into the fluid) serve
  the force integral (SVMS's `wall_force`) and the gradient integrals. No code
  assumes a number of sides.
- `span`: the extent of the airfoil along z on a 3D mesh, 1 in 2D (SVMS's
  `wall_span`): the coefficients and the gradient are per unit span
  (`force_reference`).

Immutable: a new design is a new mesh, hence a new object. It holds no
solution data: the solvers return their fields, and the callers pass them on.
Nothing in it depends on the space dimension D, which comes from the case.
"""
struct AdjFEProblem{Tm,TV,TQ,TΩ,TdΩ,TS,TW}
    model::Tm
    V::TV
    Q::TQ
    Ω::TΩ
    dΩ::TdΩ
    order::Int
    degree::Int
    stab_coeff::TS
    sides::TW
    span::Float64
end

"""
    AirfoilModel

The mesh of one airfoil, and VA's finite-element setting on it:
- `airfoil`: the airfoil the mesh is of: the points of the design (`AirfoilPoints`), in physical coordinates, before
  the rotation by the angle of attack. They come from the design, never from the mesh.
- `problem`: the [`AdjFEProblem`](@ref) of the mesh: the model, the spaces, the measures and the sides.
- `mesh_motion`: the mesh-motion operator of the mesh (its assembled matrix, no PETSc object), built on first use
  (`mesh_motion_cache!`) and shared by every deformation of this mesh.

Built by `AirfoilModel(airfoil, case)` (mesh the airfoil with AirfoilGmsh) or `AirfoilModel(airfoil, mesh, case)` (a
`.geo` or `.msh` file, or a model): see `Interfaces/Meshes.jl`.
"""
struct AirfoilModel{TA<:AirfoilPoints,TP<:AdjFEProblem}
    airfoil::TA
    problem::TP
    mesh_motion::Base.RefValue{Any}
end


#############################################################################
# Optimization settings
#############################################################################

"""
IdF(y)
    Identity function - regularization not happening
"""
function IdF(x::Vector{Float64}, y::Vector{Float64})
    return y
end

@with_kw struct Regularization
    active::Bool = false
    iter_reg::Int64 = 2
    fun::Function = IdF
end

"""
    ThickPenalty(; active = true, min_thickness = 0.005, weight = 1000.0)

The minimum-thickness penalty added to the objective: AirfoilTools' `thickness_penalty` of the design's points,
`weight * Σ max(min_thickness - t(x), 0)²` over 201 chordwise stations. It is evaluated in the design frame (unit
chord), so it does not depend on the angle of attack. It is zero where the airfoil is at least `min_thickness` thick,
and everywhere when `active = false`. See `thickness_penalty(ap, tp)`.
"""
Base.@kwdef struct ThickPenalty
    active::Bool = true
    min_thickness::Float64 = 0.005
    weight::Float64 = 1000.0
end

"""
    thickness_penalty(ap::AirfoilPoints, tp::ThickPenalty)
    thickness_penalty(am::AirfoilModel, tp::ThickPenalty)

The penalty `tp` of the airfoil `ap` (of the airfoil of `am`): AirfoilTools' `thickness_penalty` with the settings of
`tp`, or 0 when `tp` is inactive.
"""
AirfoilTools.thickness_penalty(ap::AirfoilPoints, tp::ThickPenalty) =
    tp.active ? thickness_penalty(ap; min_thickness = tp.min_thickness, weight = tp.weight) : 0.0
AirfoilTools.thickness_penalty(am::AirfoilModel, tp::ThickPenalty) = thickness_penalty(am.airfoil, tp)


"""
    PicardParameters(; maxiter=200, tol=1e-6, stall_window=5, stall_ratio=0.5)

Settings of the Picard loop of VA's steady primal, the small verification case
for gradients (its matrix is rebuilt around the last iterate every sweep).

- `maxiter`: a generous cap on the sweeps, not the expected count; the loop
  normally ends at the tolerance.
- `tol`: the loop has converged when `max(rel Δu, rel Δp) ≤ tol`.
- `stall_window`, `stall_ratio`: the loop has stalled when the best
  `max(rel Δu, rel Δp)` of the last `stall_window` sweeps is not below
  `stall_ratio` times the best of the sweeps before them. A converging case
  falls well inside that (the coarse 4 + 4 case shrinks by about ×0.46 per
  sweep, ×0.02 over 5); a stall suggests the steady state is unstable at this
  operating point, and more sweeps will not reach it.
"""
Base.@kwdef struct PicardParameters
    maxiter::Int = 200
    tol::Float64 = 1e-6
    stall_window::Int = 5
    stall_ratio::Float64 = 0.5
    function PicardParameters(maxiter, tol, stall_window, stall_ratio)
        maxiter >= 1 || throw(ArgumentError("maxiter must be >= 1, got $maxiter"))
        tol > 0 || throw(ArgumentError("tol must be positive, got $tol"))
        stall_window >= 1 || throw(ArgumentError("stall_window must be >= 1, got $stall_window"))
        0 < stall_ratio < 1 || throw(ArgumentError("stall_ratio must be in (0, 1), got $stall_ratio"))
        new(maxiter, tol, stall_window, stall_ratio)
    end
end

"""
    AdjointSolverParameters(; petsc_options=default_adjoint_petsc_options(),
                              mesh_petsc_options=default_mesh_petsc_options(),
                              transient_steps=10, picard=PicardParameters(), θ=nothing)

VA's own solver settings: those of the adjoint, of the mesh motion, and of VA's
steady verification primal.

VA solves its coupled velocity–pressure systems (the adjoint, the Picard primal)
with PETSc only, distributed over the MPI processes, as SVMS does (owner,
2026-12-20: never on one process; the UMFPACK and GridapSolvers backends `:cpu` and
`:block` are gone, and with them `linear_backend`).

- `petsc_options`: the PETSc options of the coupled systems, every one with the
  `adj_` prefix. Default [`default_adjoint_petsc_options`](@ref): GMRES with ASM and LU
  sub-blocks, no parallel direct solver (owner, 2026-12-19: no MUMPS).
- `mesh_petsc_options`: the PETSc options of the mesh motion, every one with the
  `mesh_` prefix. Default [`default_mesh_petsc_options`](@ref): CG with GAMG.
- `transient_steps`: how many time steps of adjoint start-up transient the
  unsteady adjoint discards from its averaging (see
  [`IncompressibleSolvers.solve_inc_adj_unsteady`](@ref)). A convergence
  parameter, not a physical constant: sweep it, together with the primal
  averaging window, before trusting an unsteady gradient.
- `picard`: the [`PicardParameters`](@ref) of the steady primal.
- `θ`: the parameter of the unsteady adjoint's θ-method, `0 < θ ≤ 1`; `nothing`,
  the default, takes the primal's (SVMS's `SolverParameters.θ`). It may differ from
  the primal's: the adjoint equations are discretized on their own. For example
  θ = 1 (implicit Euler) for the adjoint of a primal with θ = 0.5. The steady
  adjoint has no θ.

What the two solves must share is not here but in the flow case: the physical
parameters, the time step, the time interval and the averaging window. Nor is the
interval of the unsteady adjoint's matrix updates: the adjoint reads it from SVMS's
`SolverParameters.matrix_freq_update` (owner, 2026-12-20: decided as in SVMS).
"""
Base.@kwdef struct AdjointSolverParameters
    petsc_options::String = default_adjoint_petsc_options()
    mesh_petsc_options::String = default_mesh_petsc_options()
    transient_steps::Int = 10
    picard::PicardParameters = PicardParameters()
    θ::Union{Nothing,Float64} = nothing
    function AdjointSolverParameters(petsc_options, mesh_petsc_options, transient_steps, picard, θ)
        transient_steps >= 0 || throw(ArgumentError("transient_steps must be non-negative, got $transient_steps"))
        isnothing(θ) || 0 < θ <= 1 || throw(ArgumentError("θ must be in (0, 1], or nothing for the primal's, got $θ"))
        for (name, opts, prefix) in (("petsc_options", petsc_options, "-adj_"), ("mesh_petsc_options", mesh_petsc_options, "-mesh_"))
            bad = filter(o -> startswith(o, "-") && !startswith(o, prefix), split(opts))
            isempty(bad) || throw(ArgumentError("every option of $name starts with $prefix, not $(join(bad, ", "))"))
        end
        new(petsc_options, mesh_petsc_options, transient_steps, picard, θ)
    end
end

"""
    default_adjoint_petsc_options() -> String

The default PETSc options of VA's coupled systems (prefix `adj_`): GMRES
preconditioned by the additive Schwarz method with four layers of overlap, and an
LU factorization of each rank's block (PETSc's own serial LU). On one rank the
block is the whole matrix: a direct solve, in one iteration. No parallel direct
solver (owner, 2026-12-19: no MUMPS). The stabilized pressure block (PSPG) is
nonzero, so the blocks need no pivoting tricks.

The overlap sets the speed on several ranks (phase 6, measured 2026-12-20 on the
figure mesh, 177 k unknowns, unsteady system, GMRES iterations at rtol 1e-12): one
layer is one ring of matrix neighbours, about one P2 element, thin across the
boundary layer. Two ranks: overlap 1 86 iterations, 4 21; four: 121 and 27; six: 157
and 31 (overlap 6: 22). On four ranks the unsteady adjoint's march took 80.8 s with
overlap 4 against 157.9 s with 1, the gradient unchanged (6.8e-10 from UMFPACK's exact solve).
Overlaps 4 to 6 are within about 10 % of each other on two to six ranks; 4 has the
cheaper factorization. Block Jacobi (no overlap) broke GMRES down (error 82). The
field splits PETSc offers (`-adj_pc_type fieldsplit`, with VA's index sets:
[`field_split_rows`](@ref)) were slower on one rank and did not converge on four.

Measured on the coarse case of the tests (2026-12-19, overlap 1):
- GMRES orthogonalizes by modified Gram-Schmidt. With the classical one (PETSc's
  default) the 200-vector restart lost orthogonality on two ranks (PETSc stopped:
  the recursion's residual far from the true one); FGMRES, BiCGStab, block Jacobi,
  an overlap of 2 and right preconditioning, all without modified Gram-Schmidt,
  did not converge in 3000 iterations. With it: 110 iterations on two ranks.
- rtol 1e-12, on the preconditioned residual: on four ranks, 159 iterations and
  the gradient 2.6e-8 from the exact solve (UMFPACK), where rtol 1e-10 took 151
  iterations and left 1.5e-6.

As in SVMS's options, PETSc prints each solve's reason and iterations
(`-adj_ksp_converged_reason`, on the first process) and a solve that does not
converge is an error (`-adj_ksp_error_if_not_converged`), after at most 500
iterations (owner, 2026-12-20: not PETSc's default 10 000). On several processes
PETSc's error handler prints the error on the first process and ends the job.
"""
default_adjoint_petsc_options() =
    "-adj_ksp_type gmres -adj_ksp_gmres_restart 200 -adj_ksp_gmres_modifiedgramschmidt -adj_ksp_rtol 1e-12 " *
    "-adj_ksp_atol 0.0 -adj_ksp_max_it 500 -adj_ksp_converged_reason -adj_ksp_error_if_not_converged " *
    "-adj_pc_type asm -adj_pc_asm_overlap 4 -adj_sub_pc_type lu"

"""
    default_mesh_petsc_options() -> String

The default PETSc options of the mesh motion (prefix `mesh_`): conjugate gradients
with algebraic multigrid (GAMG) on the stiffened Laplacian, which is symmetric
positive definite, to a relative residual of 1e-12. As in SVMS's options, PETSc
prints each solve's reason and iterations (`-mesh_ksp_converged_reason`) and a solve
that does not converge is an error (`-mesh_ksp_error_if_not_converged`), after at
most 500 iterations (owner, 2026-12-20).

On several processes GAMG is not bitwise reproducible: its setup assembles the
coarse operators from contributions of other ranks, which PETSc adds in the order
they arrive. On four processes, one of five job meshes and one primal–adjoint job
pair differed in the last bits (2026-12-19). So the separate jobs compare their
meshes within a tolerance (`mesh_fingerprint`), not bit for bit (owner,
2026-12-19). Block Jacobi with LU blocks (`-mesh_pc_type bjacobi -mesh_sub_pc_type
lu`) is reproducible (8 of 8 identical meshes on four processes) but scales worse:
305 CG iterations against GAMG's 269 on the coarse case of the tests.
"""
default_mesh_petsc_options() = "-mesh_ksp_type cg -mesh_pc_type gamg -mesh_ksp_rtol 1e-12 -mesh_ksp_atol 0.0 " *
                               "-mesh_ksp_max_it 500 -mesh_ksp_converged_reason -mesh_ksp_error_if_not_converged"

"The fields the adjoint can write to its `.vtu` files (`AdjointExportParameters.vtu_export`)."
const ADJOINT_VTU_EXPORTS = ["uh", "ph", "uhadj", "phadj"]

"""
    AdjointExportParameters(; vtu_export=["uh", "ph", "uhadj", "phadj"], vtu_interval=nothing)

The `.vtu` output of the adjoint. The primal's output is set by SVMS's
`ExportParameters`, in the flow case.

- `vtu_export`: the fields written: the primal velocity and pressure `"uh"`, `"ph"`,
  the adjoint ones `"uhadj"`, `"phadj"`. The steady adjoint writes the primal it is
  linearized about (the time average of an unsteady primal); the unsteady adjoint,
  the primal snapshot at the physical time of the file. Empty: no `.vtu` file.
- `vtu_interval`: the unsteady adjoint writes a file every `vtu_interval` time
  steps, and always one at `tF`, where its march starts; 0: only that one.
  `nothing`, the default, takes the primal's (`ExportParameters.vtu_interval`). The
  steady adjoint writes its one file whatever the interval.

The files are not set here: they are in the folder of the adjoint, `adjoint/` in
the design's folder (see [`IncompressibleSolvers.solve_inc_adj`](@ref)).
"""
Base.@kwdef struct AdjointExportParameters
    vtu_export::Vector{String} = copy(ADJOINT_VTU_EXPORTS)
    vtu_interval::Union{Nothing,Int} = nothing
    function AdjointExportParameters(vtu_export, vtu_interval)
        bad = setdiff(vtu_export, ADJOINT_VTU_EXPORTS)
        isempty(bad) || throw(ArgumentError("vtu_export: unknown fields $(join(bad, ", ")); the adjoint writes " *
                                            join(ADJOINT_VTU_EXPORTS, ", ")))
        isnothing(vtu_interval) || vtu_interval >= 0 ||
            throw(ArgumentError("vtu_interval must be >= 0, or nothing for the primal's, got $vtu_interval"))
        new(unique(vtu_export), vtu_interval)
    end
end

"""
    AdjSolver

Options of the adjoint optimization loop: the design perturbation `δ`, the
bounds, the thickness penalty, the regularization, the NLopt algorithm and the
mesh motion. The solver settings are `solverp`, an
[`AdjointSolverParameters`](@ref), and the adjoint's output `exportp`, an
[`AdjointExportParameters`](@ref).

What the primal and the adjoint must share (physical parameters, time step, time
interval, averaging window) is in the flow case; what the adjoint may choose for
itself is here.

- `bounds`: the bounds of the design parameters, either keywords for
  AirfoilTools' `default_bounds` of the design, as a named tuple (e.g.
  `(; upper = 0.3, Δy = 0.01)` for an RBF design; `(;)`, the default, takes its
  defaults), or the bounds themselves, a tuple `(lb, ub)` of vectors.
- `mesh_stiffening` is the exponent χ of the cell-wise mesh stiffness
  `(V_max/V_cell)^χ` of the mesh motion; raise it if boundary-layer cells
  distort, lower it towards 0 for a plain harmonic extension.
- `primal`: the primal solver of the optimization and of the finite differences:
  `:svms`, SVMS (the production primal, phase 4, steady or unsteady; its solver
  options are the case's `SolverParameters`), or `:picard`, VA's steady coupled
  primal (verification only). See `solve_primal`.
- `xtol_rel`, `ftol_rel`, `maxeval`: NLopt's stopping criteria (relative change
  of the design parameters, relative change of the objective, number of
  evaluations); the optimization stops at the first one met.

Every perturbed and updated airfoil deforms a baseline mesh: the gradient and the
finite differences see meshes of identical topology, which differ only by the
displacement being differentiated. A design update is remeshed only when the
deformed mesh fails the quality check (`design_model`).
"""
@with_kw struct AdjSolver
    δ::Float64=0.0001 #Perturbation of the design parameters for finite differences
    bounds::Union{NamedTuple,Tuple{AbstractVector{<:Real},AbstractVector{<:Real}}} = NamedTuple()
    thick_penalty::ThickPenalty=ThickPenalty()
    regularization::Regularization=Regularization()
    opt_alg::Symbol = :LD_LBFGS
    mesh_stiffening::Float64 = 1.0
    solverp::AdjointSolverParameters = AdjointSolverParameters()
    exportp::AdjointExportParameters = AdjointExportParameters()
    primal::Symbol = :svms
    xtol_rel::Float64 = 1e-4
    ftol_rel::Float64 = 1e-6
    maxeval::Int = 100
    @assert mesh_stiffening >= 0.0 "mesh_stiffening (χ) must be non-negative"
    @assert maxeval >= 1 "maxeval must be >= 1"
    @assert primal in (:svms, :picard) "primal must be :svms or :picard, got :$primal"
end


"""
    AdjointProblem(adesign, vbcase, [solver::AdjSolver,] timesol, J)

The optimization problem: the design, the flow case, the solver options,
`timesol = (primal, adjoint)` with each `:steady` or `:unsteady`, and the
objective `J([CD, CL])`.
"""
struct AdjointProblem{TD<:AirfoilDesign,TC<:VelocityBoundaryCase,TJ<:Function}
    adesign::TD
    vbcase::TC
    solver::AdjSolver
    timesol::Tuple{Symbol,Symbol}
    J::TJ #(objective function)
    function AdjointProblem(adesign::TD, vbcase::TC, solver::AdjSolver, timesol::Tuple{Symbol,Symbol}, J::TJ) where {TD<:AirfoilDesign,TC<:VelocityBoundaryCase,TJ<:Function}
        for at in timesol
            if at ∉ (:steady, :unsteady)
                throw(ArgumentError("Invalid timesol: $timesol. Must be :steady, :unsteady"))
            end
        end
        timesol == (:steady, :unsteady) && throw(ArgumentError(
            "timesol = (:steady, :unsteady): the unsteady adjoint marches on the primal's snapshots, which a steady " *
            "primal does not have. Use (:unsteady, :unsteady), or (:unsteady, :steady) for the steady adjoint on " *
            "the time-averaged flow"))
        timesol[1] === :unsteady && solver.primal === :picard && throw(ArgumentError(
            "VA's Picard primal is steady only: an unsteady primal needs AdjSolver(primal = :svms)"))

        new{TD,TC,TJ}(adesign, vbcase, solver, timesol, J)
    end
end

function AdjointProblem(    adesign::AirfoilDesign,vbcase::VelocityBoundaryCase,timesol::Tuple{Symbol,Symbol}, J::Function)
    solver=AdjSolver()
return     AdjointProblem(    adesign,vbcase,solver,timesol,J)
end

"""
    AdjSolution

The results of one iteration of the optimization:
- `fitnessval`: value of the objective (with the thickness penalty)
- `CDCL`: `[CD, CL]`
- `βv`: the design parameters (e.g. CST weights)
- `fgrad`: ∂J/∂βv, the gradient of the objective with respect to `βv`
- `airfoil_model`: the [`AirfoilModel`](@ref) of the design
- `bc_adj`: the adjoint boundary value on the airfoil, -dJ/d[CD, CL]
- `uh`, `ph`, `uhadj`, `phadj`: the primal and adjoint fields

Cp and Cf are SVMS's (its surface export), not VA's.
"""
struct AdjSolution{TA<:AirfoilModel,TU,TP,TUA,TPA}
    iter::Int64
    fitnessval::Float64
    CDCL::Vector{Float64}
    βv::Vector{Float64}
    fgrad::Vector{Float64}
    airfoil_model::TA
    bc_adj::Vector{Float64}
    uh::TU
    ph::TP
    uhadj::TUA
    phadj::TPA
end
