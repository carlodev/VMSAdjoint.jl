using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef
using Gridap: num_cells

# =============================================================================
# Adjoint shape gradient of a NACA 0012 (AoA = 2.5 deg, Re = 1000) on two
# meshes made with AirfoilGmsh:
#   1. structured C-mesh of quadrilaterals
#   2. hybrid: triangles with a boundary layer inside an unstructured far field
#
# A mesh has one element type, as Gridap needs: structured meshes :quad or
# :tri; hybrid meshes :tri, or :quad with DomainInfo(bl_mesh = :structured).
# The options are those of AirfoilGmsh's README, "The meshes of VMSAdjoint".
#
#   julia +1.12.6 --startup-file=no --project=. examples/EX_Sensitivity_MeshTypes_Robustness.jl
# =============================================================================

# ---------------------------------------------------------------------------
# Geometry and design: 20 + 20 RBF control points
# ---------------------------------------------------------------------------
# closing_tol = 0 keeps the blunt trailing edge open: the mesh has an airfoil_base
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "n0012.csv"))...; closing_tol=0)
control_px = collect(LinRange(0.05, 0.95, 20))
rbfd = RBFDesign(RBFGeometry(ControlPoints(control_px, control_px),
    RBFFunctionLocalSupport(RBF_CP4, 0.15)), ap0)

# ---------------------------------------------------------------------------
# The two meshes
# ---------------------------------------------------------------------------
AoA = 2.5
h = 0.005   # node spacing on the airfoil of the hybrid mesh, beyond x = 0.07
surface_nodes(x, y) = (k = findall(≥(0.07), x); round(Int, sum(hypot.(diff(x[k]), diff(y[k]))) / h) + 1)

meshes = [
    "structured_quad" => AirfoilMesh(DomainInfo(dimension=2, AoA=AoA, C=8.0, L=8.0, elements=:quad),
        DomainMeshDivisions(inlet=DomainDivision(25, 1.0), vertical=DomainDivision(20, 1.15),
            shear=DomainDivision(25, 1.1), airfoil_top=DomainDivision(60, 1.0),
            airfoil_bottom=DomainDivision(35, 1.0)),
        BoundaryLayer(H_levels=0.35, N_levels=50, G=1.15); folder="MeshFiles_structured_quad"),
    "hybrid_tri" => AirfoilMesh(DomainInfo(dimension=2, AoA=AoA, C=3.0, L=3.0, elements=:tri, hybrid=true),
        DomainMeshDivisions(airfoil_top=DomainDivision(surface_nodes(ap0.xu, ap0.yu), 1.0),
            airfoil_bottom=DomainDivision(surface_nodes(ap0.xl, ap0.yl), 1.0)),
        BoundaryLayer(H_levels=0.01, N_levels=24, G=1.12), HybridSizes(); folder="MeshFiles_hybrid_tri"),
]

# ---------------------------------------------------------------------------
# Flow and solver parameters (shared by both meshes)
# ---------------------------------------------------------------------------
sprob = StabilizedProblem(VMS(2))
physicalp = PhysicalParameters(Re=1000, u_in=[1.0, 0.0])
timep = TimeParameters(dt=0.05, tF=19.0, time_window=(10.0, 13.0))   # see test/reference/README.md
solverp = SolverParameters(θ=1.0, matrix_freq_update=4)
exportp = ExportParameters(vtu_interval=0, printinitial=false, printmodel=false,
    name_tags=["airfoil"], fieldexport=[["uh", "ph"]])

# Solve mode: (primal, adjoint).
#   (:steady,   :steady)   -> fast; exact for this attached, steady flow.
#   (:unsteady, :unsteady) -> time-accurate gradient. The unsteady adjoint builds the
#                             time-averaged wall-shear correlation ⟨(∂v_t/∂n)(∂ψ_t/∂n)⟩,
#                             keeping the primal–adjoint covariance term (Srinath &
#                             Mittal, JCP 2010) that a product of time averages drops.
timesol = (:steady, :steady)

# Objective: drag. The adjoint boundary value on the airfoil is -dJ/d[CD, CL].
# (Try `8*(CD)^2 + (CL - 1.0)^2` for a lift-target inverse design instead.)
J(CDCL) = CDCL[1]

thick_penalty = ThickPenalty()   # zero on a 12 % thick airfoil
solver = AdjSolver(δ=1e-4)

# ---------------------------------------------------------------------------
# Gradient on each mesh: mesh, primal, adjoint, then each perturbed design
# deforms the mesh and its displacement gives the normal velocity
# ---------------------------------------------------------------------------
gradients = map(meshes) do (tag, meshinfo)
    case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
        SimulationParameters(timep, physicalp, solverp, exportp), sprob)
    am = AirfoilModel(rbfd, case)   # meshed with AirfoilGmsh, in meshinfo.folder

    primal = solve_inc_primal(am, case, "primal_$tag", timesol[1])
    (; uh, ph) = primal
    _, CDCL = obj_fun(am, case, uh, ph, thick_penalty, J)

    adjoint = solve_inc_adj(am, case, -dJobj_fun(J, CDCL), "adj_$tag", timesol[2], uh, ph;
        history=get(primal, :history, nothing))
    wall_shear_corr = get(adjoint, :wall_shear_corr, nothing)

    steps = perturbation_steps(rbfd, solver.δ)   # outward on both surfaces
    grad = map(eachindex(steps)) do i
        _, dh = perturbed_airfoil_model(rbfd, i, steps[i], am, case, solver)
        first(compute_sensitivity(am, rbfd, i, steps[i], case, thick_penalty, uh, adjoint.ϕu;
            mesh_velocity=dh, wall_shear_corr))
    end
    @info "$tag: CD = $(CDCL[1]), CL = $(CDCL[2]), $(num_cells(am.problem.model)) cells"
    tag => grad
end

# The two meshes agree to the discretization error: the largest difference,
# relative to the largest component of the gradient
g1, g2 = last.(gradients)
@info "largest difference between the meshes: $(maximum(abs, g1 - g2) / maximum(abs, g1))"
