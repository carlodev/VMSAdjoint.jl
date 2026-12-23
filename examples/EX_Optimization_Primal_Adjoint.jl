using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef

# =============================================================================
# Adjoint shape optimization of a NACA 0012 (AoA = 2.5 deg, Re = 1000)
#
# Each iteration of the optimization is one design:
#   1. the baseline mesh deformed to the design,
#   2. the primal (SegregatedVMSSolver),
#   3. the objective J(CD, CL),
#   4. the adjoint and the gradient dJ/dw,
# and NLopt (L-BFGS) updates the 40 RBF weights from it.
#
# The output goes to ./results (run from the package root):
#   results/history.csv          one row per design: iter, J, CD, CL, w_i, dJ_i
#   results/design_<k>/          mesh, SVMS fields, adjoint, summary.jld2
# The meshes are in ./MeshFiles (the baseline is meshed once, every design deforms it).
#
#   julia +1.12.6 --startup-file=no --project=. examples/EX_Optimization_Primal_Adjoint.jl
#
# On several processes, one MPI rank per part (see test/mpi/):
#   mpiexecjl --project=. -n 4 examples/EX_Optimization_Primal_Adjoint.jl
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
# Mesh (AirfoilGmsh): triangles with a boundary layer inside an unstructured far
# field. A structured C-mesh is `hybrid = false` (see EX_Sensitivity_MeshTypes_Robustness.jl)
# ---------------------------------------------------------------------------
AoA = 2.5
meshinfo = AirfoilMesh(DomainInfo(dimension=2, AoA=AoA, C=3.0, L=3.0, elements=:tri, hybrid=true),
    DomainMeshDivisions(airfoil_top=DomainDivision(100, 1.0), airfoil_bottom=DomainDivision(100, 1.0)),   # spacing 0.005 beyond x = 0.07
    BoundaryLayer(H_levels=0.01, N_levels=10, G=1.12),   # first cell 1e-4 thick
    HybridSizes(farfield=0.5, wake=0.1))

# ---------------------------------------------------------------------------
# Flow and solver parameters
# ---------------------------------------------------------------------------
sprob = StabilizedProblem(VMS(2))
physicalp = PhysicalParameters(Re=1000, u_in=[1.0, 0.0])
timep = TimeParameters(dt=0.05, tF=3.0, time_window=(2.0, 3.0))   # see test/reference/README.md
solverp = SolverParameters(θ=1.0, matrix_freq_update=4, petsc_options=svms_petsc_options())   # SVMS's solves
exportp = ExportParameters(vtu_interval=1, printinitial=false, printmodel=false,
    name_tags=["airfoil"], fieldexport=[["uh", "ph"]])

case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(timep, physicalp, solverp, exportp,
        InitialParameters(u0=[1.0, 0.0, 0.0])), sprob)

# ---------------------------------------------------------------------------
# Objective of [CD, CL]: the drag-to-lift ratio. The adjoint boundary value on the
# airfoil is -dJ/d[CD, CL]. Other choices, e.g. drag at a target lift:
#   J(CDCL) = CDCL[1] + 10 * (CDCL[2] - 0.3)^2
# ---------------------------------------------------------------------------
J(CDCL) = CDCL[1] / CDCL[2]

# ---------------------------------------------------------------------------
# Optimization settings
# ---------------------------------------------------------------------------
adj_solver = AdjSolver(
    primal = :svms,                      # SegregatedVMSSolver is the primal of every design
    thick_penalty = ThickPenalty(),      # zero on a 12 % thick airfoil: keeps it from thinning
    bounds = (;),                        # AirfoilTools' default bounds of the design parameters
    opt_alg = :LD_LBFGS,                 # NLopt
    maxeval = 10,                        # designs (primal + adjoint each); raise for a real run
    xtol_rel = 1e-4, ftol_rel = 1e-6,    # the optimization stops at the first criterion met
    solverp = AdjointSolverParameters())

# Solve mode: (primal, adjoint).
#   (:steady,   :steady)   -> fast; exact for this attached, steady flow
#   (:unsteady, :steady)   -> unsteady primal, steady adjoint about the time-averaged flow
#   (:unsteady, :unsteady) -> time-accurate gradient (marches the adjoint backward over the window)
timesol = (:unsteady, :unsteady)

problem = AdjointProblem(rbfd, case, adj_solver, timesol, J)

# ---------------------------------------------------------------------------
# Run: every design is a primal, an adjoint and a gradient
# ---------------------------------------------------------------------------
minJ, minw, ret = solve_adjoint_optimization(problem)

@info_main "Optimization finished ($ret): J = $minJ"
@info_main "History in results/history.csv; load a design with load_design(\"results\", k) " *
           "and replot its airfoil with summary_airfoil"
