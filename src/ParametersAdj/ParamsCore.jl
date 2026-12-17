abstract type MeshStructure end
struct Structured   <: MeshStructure end
struct Unstructured <: MeshStructure end


"""
    AirfoilNormals(nu,nl)

upper and lower sides normals
"""
struct AirfoilNormals
    nu::Vector{Vector{Float64}}
    nl::Vector{Vector{Float64}}
end

"""
    AdjFEProblem

The finite-element setting of VA's adjoint, and of its steady verification
primal, on one mesh; built by `AdjFEProblem(model, simcase)`.

- `model`: the mesh.
- `V`, `Q`: the adjoint test spaces, with the adjoint boundary conditions:
  velocity Dirichlet on `airfoil`, `outlet` and `limits` (`limits`: the y
  component only, as VA's primal), pressure Dirichlet on `inlet`. The trial
  spaces are built per solve, because the airfoil value -dJ/d[CD, CL] changes
  from one adjoint to the next.
- `Ω`, `dΩ`: the volume triangulation and its measure, of quadrature degree
  `degree = 2·order`, as SVMS.
- `stab_coeff`: SVMS's `compute_stab_coeff(simcase, Ω, D)`, which depends on
  the mesh only.
- `sides`: `tag => WallForce(model, tag, order, ν)` (SVMS), whose measure `dΓ`
  and normal `n_Γ` (from the body into the fluid) serve the force integral and
  the gradient integrals. Only `airfoil` until the meshes carry the side tags;
  no code assumes a number of sides.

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
end

"""
    AirfoilModel

- `ap`: the airfoil surface nodes of the mesh, split into top and bottom (in the mesh frame)
- `model`: the mesh
- `an`: the outward normals at those nodes
- `surface`: indices of the top and bottom nodes among the airfoil boundary nodes,
  to sample fields on them (`get_nodes_idx`)
- `problem`: the [`AdjFEProblem`](@ref) of the mesh
- `mesh_motion`: the mesh-motion operator of the mesh, built on first use
  (`mesh_motion_cache!`) and shared by every perturbation of this baseline

`ap`, `an` and `surface` come from a geometric split of the mesh nodes, which
goes once the sides come from the mesh tags.
"""
struct AirfoilModel{TM,TS,TP<:AdjFEProblem}
    ap::AirfoilPoints
    model::TM
    an::AirfoilNormals
    surface::TS
    problem::TP
    mesh_motion::Base.RefValue{Any}
end

"""
    AirfoilScalar

General structure for a scalar value on the surface of the airfoil (Cp or Cf)
"""
struct AirfoilScalar
    uval::Vector{Float64}
    lval::Vector{Float64}
end


function AirfoilScalar(am::AirfoilModel)
    nu = length(am.ap.xu)
    nl = length(am.ap.xl)
    return AirfoilScalar(zeros(nu), zeros(nl))
end

"""
    DesignBounds

Bounds on the design variables; consumed by `bounds_w` (one method per
parametrization).

- RBF designs use `upper`, `lower`, `Δy`.
- CST designs use `upper`/`lower` as the main weight bounds plus:
  `nose` — minimum magnitude of the three leading-edge weights (keeps a
  round nose), and `cross` — how far the remaining weights of one side may
  cross zero towards the other side.
"""
@with_kw struct DesignBounds
    upper::Float64=0.5
    lower::Float64=-0.5
    Δy::Float64=0.005
    nose::Float64=0.08
    cross::Float64=0.15
end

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

function thickness_penalty_default(pp; tmin=0.005, α=1_000.0)
    @assert α>0.0 "α has to be positive, α = $α not valid"

    xx, yu,yl = pp

    # Calculate thickness
    Δy = yu - yl

    # Check for minimum thickness violations
    thickness_violations = tmin .- Δy
    violations_locations = findall(thickness_violations.>0)
    !isempty(violations_locations) && println("Violations Locations x= $(xx[violations_locations])")

    #Σviolations^2
    penalty = sum((violation > 0) ? violation^2 : 0.0 for violation in thickness_violations)


    if isnan(penalty) || isinf(penalty)
        @error "Invalid penalty value detected. Check airfoil coordinates."
        return α   # Return a large penalty for invalid configurations
    end

    return penalty * α
end

"""
    ThickPenalty

Contains info on the thickness penalty constraint
"""
@with_kw struct ThickPenalty
    valid::Bool=true #decide to compute or not the penalty based on airfoil points
    thickness_penalty::Function= thickness_penalty_default
end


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
    AdjointSolverParameters(; linear_backend=:cpu, petsc_options=..., matrix_freq_update=4,
                              transient_steps=10, picard=PicardParameters())

VA's own solver settings: those of the adjoint, and of VA's primal solvers
while they remain (the steady one stays as a verification case). SVMS's
`SolverParameters` goes to the primal only: VA used to read its fields with
other meanings (`M` as an output interval, `matrix_freq_update` as the Picard
count, `petsc_options` for the coupled system).

- `linear_backend` selects how VA's linear systems are solved:
  - `:cpu`   UMFPACK LU (default)
  - `:petsc` PETSc KSP with the options prefix `adj_`, configured by
             `petsc_options`; the run must be wrapped in `with_petsc(solverp) do ... end`
  - `:block` GridapSolvers FGMRES with a block velocity/pressure preconditioner
- `petsc_options`: the PETSc options of the `:petsc` backend, every one with
  the `adj_` prefix.
- `matrix_freq_update`: the unsteady adjoint's chunk length: its operator is
  rebuilt and refactorized every `matrix_freq_update` steps.
- `transient_steps`: how many time steps of adjoint start-up transient the
  unsteady adjoint discards from its averaging (see
  [`IncompressibleSolvers.solve_inc_adj_unsteady`](@ref)). A convergence
  parameter, not a physical constant: sweep it, together with the primal
  averaging window, before trusting an unsteady gradient.
- `picard`: the [`PicardParameters`](@ref) of the steady primal.

The time-integration parameter θ is not here: the adjoint reads it from SVMS's
`SolverParameters`, so it cannot drift from the primal's.
"""
Base.@kwdef struct AdjointSolverParameters
    linear_backend::Symbol = :cpu
    petsc_options::String = "-adj_ksp_type preonly -adj_pc_type lu"
    matrix_freq_update::Int = 4
    transient_steps::Int = 10
    picard::PicardParameters = PicardParameters()
    function AdjointSolverParameters(linear_backend, petsc_options, matrix_freq_update, transient_steps, picard)
        linear_backend in (:cpu, :petsc, :block) ||
            throw(ArgumentError("linear_backend must be one of (:cpu, :petsc, :block), got :$linear_backend"))
        matrix_freq_update >= 1 || throw(ArgumentError("matrix_freq_update must be >= 1, got $matrix_freq_update"))
        transient_steps >= 0 || throw(ArgumentError("transient_steps must be non-negative, got $transient_steps"))
        new(linear_backend, petsc_options, matrix_freq_update, transient_steps, picard)
    end
end

"""
    AdjSolver

Options of the adjoint optimization loop: the design perturbation `δ`, the
bounds, the thickness penalty, the regularization, the NLopt algorithm and the
mesh motion. The solver settings are `solverp`, an
[`AdjointSolverParameters`](@ref).

`mesh_motion` selects how the perturbed geometries of the sensitivity loop are
obtained:
- `true`  (default) deform the baseline mesh — no Gmsh call per design
          parameter, guaranteed topology match, exact mesh velocity
- `false` regenerate the mesh with Gmsh for every perturbation (previous
          behaviour; the fallback when a design step is too large to deform)

`mesh_stiffening` is the exponent χ of the cell-wise mesh stiffness
`(V_max/V_cell)^χ` used by the deformation; raise it if boundary-layer cells
distort, lower it towards 0 for a plain harmonic extension.
"""
@with_kw struct AdjSolver
    δ::Float64=0.0001 #Perturbation of the design parameters for finite differences
    bounds::DesignBounds = DesignBounds()
    thick_penalty::ThickPenalty=ThickPenalty()
    regularization::Regularization=Regularization()
    opt_alg::Symbol = :LD_LBFGS
    mesh_motion::Bool = true
    mesh_stiffening::Float64 = 1.0
    solverp::AdjointSolverParameters = AdjointSolverParameters()
    @assert mesh_stiffening >= 0.0 "mesh_stiffening (χ) must be non-negative"
end

@with_kw struct MeshSize
    BL_fl::Float64 = 1e-4 #fist layer height
    BL_tt::Float64 = 0.02 #total thickness
    airfoil_divisions::Int64 = 301
    meshref::Real=1.0 #increase it, and it wil increase the resolution. Put = 0 and it will be very coarse, useful to debug
    H::Real = 8
    Lback::Real = 8
    curv_turn_deg::Float64 = 5.0 #max turning angle (deg) of one airfoil surface element; 0 ⇒ uniform sizing
    @assert curv_turn_deg >= 0.0 "curv_turn_deg must be non-negative (0 disables curvature-based sizing)"
end

"""
    AirfoilMesh{Structured|Unstructured}

Mesh recipe for the airfoil domain. Supported element types:
- `Structured`:   `:TRI` or `:QUAD` (transfinite C-type mesh, optionally recombined)
- `Unstructured`: `:TRI` only (a quad/mixed unstructured mesh cannot be read by GridapGmsh)

The combination is validated in `create_msh`; CST designs additionally require a
`Structured` mesh (see `validate_mesh_config`).
"""
@with_kw struct AirfoilMesh{S<:MeshStructure} <:MeshInfo
    elements::Symbol=:TRI
    AoA::Real #Angle of Attack - degrees
    folder::String="MeshFiles"
    MS::MeshSize = MeshSize()
end

# AirfoilMesh(; kwargs...) = AirfoilMesh{Structured}(; kwargs...) #Default Constructor for AirfoilMesh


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
- `pressure_distribution`: Cp on the top and bottom surfaces
- `uh`, `ph`, `uhadj`, `phadj`: the primal and adjoint fields
"""
struct AdjSolution{TA<:AirfoilModel,TU,TP,TUA,TPA}
    iter::Int64
    fitnessval::Float64
    CDCL::Vector{Float64}
    βv::Vector{Float64}
    fgrad::Vector{Float64}
    airfoil_model::TA
    bc_adj::Vector{Float64}
    pressure_distribution::AirfoilScalar
    uh::TU
    ph::TP
    uhadj::TUA
    phadj::TPA
end




