using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef

# =============================================================================
# Finite-difference gradient of a NACA 0012 (AoA = 2.5 deg, Re = 1000) on the
# hybrid mesh of triangles, to check the adjoint gradient against.
#
# The baseline is meshed once with AirfoilGmsh; each perturbed design deforms
# that mesh, as the adjoint gradient does, so that the differences see no
# remeshing noise. Writes FD/FD_gradient.csv.
#
#   julia +1.12.6 --startup-file=no --project=. examples/FD_tri.jl
# =============================================================================

# closing_tol = 0 keeps the blunt trailing edge open: the mesh has an airfoil_base
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "n0012.csv"))...; closing_tol=0)
control_px = collect(LinRange(0.05, 0.95, 20))     # 20 + 20 = 40 control points
rbfd = RBFDesign(RBFGeometry(ControlPoints(control_px, control_px),
    RBFFunctionLocalSupport(RBF_CP4, 0.15)), ap0)

# Triangles with a boundary layer inside an unstructured far field
# (AirfoilGmsh's README, "The meshes of VMSAdjoint")
h = 0.005
surface_nodes(x, y) = (k = findall(≥(0.07), x); round(Int, sum(hypot.(diff(x[k]), diff(y[k]))) / h) + 1)
meshinfo = AirfoilMesh(DomainInfo(dimension=2, AoA=2.5, C=3.0, L=3.0, elements=:tri, hybrid=true),
    DomainMeshDivisions(airfoil_top=DomainDivision(surface_nodes(ap0.xu, ap0.yu), 1.0),
        airfoil_bottom=DomainDivision(surface_nodes(ap0.xl, ap0.yl), 1.0)),
    BoundaryLayer(H_levels=0.01, N_levels=24, G=1.12), HybridSizes(); folder="MeshFiles_tri")

airfoil_case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(TimeParameters(dt=0.05, tF=10.0),
        PhysicalParameters(Re=1000, u_in=[1.0, 0.0]),
        SolverParameters(θ=1.0, matrix_freq_update=4),
        ExportParameters(vtu_interval=0, printinitial=false, printmodel=false,
            name_tags=["airfoil"], fieldexport=[["uh", "ph"]]),
        InitialParameters(u0=[1.0, 0.0, 0.0])),   # the free stream, not at rest
    StabilizedProblem(VMS(2)))

J(CDCL) = CDCL[1]   # drag

# A step of 5e-4 is above the solver tolerance and below the nonlinear range
adj_solver = AdjSolver(δ=5e-4)
problem = AdjointProblem(rbfd, airfoil_case, adj_solver, (:steady, :steady), J)

dJ, dCDCL = finite_difference_analysis(problem)   # idxs = [1, 21] for a quick check
