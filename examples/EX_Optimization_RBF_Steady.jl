using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef

# =============================================================================
# RBF design, steady primal, steady adjoint: the least drag of a NACA 0012 at a
# target lift (AoA = 2.5 deg, Re = 1000)
#
# This example goes through the options of the DESIGN and of the OPTIMIZER: the
# RBF control points and kernels, the bounds, the thickness penalty, the
# regularization, NLopt.
#
# Before you optimize, choose the design with EX_Design_RBF.jl: it draws what the
# control points, the kernel and its radius do, without solving any flow.
#
# The output goes to ./RUNS/RBF_Steady (run from the package root):
#   results/history.csv          one row per design: iter, J, CD, CL, w_i, dJ_i
#   results/design_<k>/          mesh, SVMS fields, adjoint, summary.jld2
#   MeshFiles/                   the baseline mesh, which every design deforms
#   best_airfoil.csv             the best airfoil, in Selig order
# A second run appends to history.csv: delete the folder first, or rename it.
# On one process a design takes about 4 minutes.
#
#   julia +1.12.6 --startup-file=no --project=. examples/EX_Optimization_RBF_Steady.jl
# =============================================================================

# ---------------------------------------------------------------------------
# Baseline airfoil
# ---------------------------------------------------------------------------
# closing_tol = 0 keeps the blunt trailing edge open: the mesh has an airfoil_base.
# Other sources (AirfoilTools):
#   AirfoilPoints(naca4("2412")...; name="NACA 2412")      a NACA 4-digit airfoil, sharp trailing edge
#   from_url_to_csv("https://m-selig.ae.illinois.edu/ads/coord/e387.dat", "e387.csv")   then read_airfoil
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "n0012.csv"))...; closing_tol=0)

# ---------------------------------------------------------------------------
# Design: RBF control points
# ---------------------------------------------------------------------------
# The design parameters are the y of the control points, upper surface first. Each
# control point sits on the airfoil point nearest to its x, so two of them must not
# share a point, and none may be the leading or the trailing edge (they never move).
# The two surfaces can have different control points: here 12 above and 8 below.
control_top = collect(LinRange(0.05, 0.95, 12))
control_bottom = collect(LinRange(0.10, 0.90, 8))

# The kernel, which spreads the move of a control point over the surface:
#   RBFFunctionLocalSupport(fun, R)   zero beyond the distance R (in chords), with fun one of
#       RBF_CP0, RBF_CP2, RBF_CP4, RBF_CP6   compact polynomials, smoother and smoother
#       RBF_CTPS0, RBF_CTPS1                 compact thin plate splines
#   RBFFunctionGlobalSupport(fun)     fun = RBF_IQB or RBF_GAUSS: no radius to choose
# Take R at least 2 to 3 times the spacing of the control points: with a smaller one, each
# control point makes a separate bump. Avoid RBF_GAUSS with many control points: its matrix is
# ill-conditioned (with these 20, a unit move of one point moves the surface by up to 35).
kernel = RBFFunctionLocalSupport(RBF_CP4, 0.3)

rbfd = RBFDesign(RBFGeometry(ControlPoints(control_top, control_bottom), kernel), ap0)

# ---------------------------------------------------------------------------
# Mesh (AirfoilGmsh): a structured C-mesh of quadrilaterals (hybrid = false).
# DomainDivision(n, g): n nodes along a curve, growing by g.
# EX_Mesh_Deformation.jl shows the other mesh types, and how they follow the airfoil.
# ---------------------------------------------------------------------------
AoA = 2.5
meshinfo = AirfoilMesh(
    DomainInfo(dimension=2, AoA=AoA, C=8.0, L=8.0, elements=:quad),   # inlet radius C, outlet at x = L; or :tri
    DomainMeshDivisions(
        inlet=DomainDivision(20, 1.0),            # around the leading edge (x < 0.07)
        airfoil_top=DomainDivision(45, 1.0),      # upper surface, from x = 0.07 to the trailing edge
        airfoil_bottom=DomainDivision(35, 1.0),   # lower surface
        edge=DomainDivision(3, 1.0),              # base of the blunt trailing edge
        vertical=DomainDivision(18, 1.2),         # from the refinement band to the far field
        shear=DomainDivision(22, 1.15)),          # along the wake
    # In a structured mesh, the refinement band around the airfoil: it must be thicker than the airfoil
    BoundaryLayer(H_levels=0.35, N_levels=35, G=1.2);
    folder="MeshFiles")

# ---------------------------------------------------------------------------
# Flow and solver parameters
# ---------------------------------------------------------------------------
sprob = StabilizedProblem(VMS(2))                            # quadratic elements
physicalp = PhysicalParameters(Re=1000, u_in=[1.0, 0.0])     # the AoA rotates the airfoil: keep u_in along x

# Steady with SVMS: the flow is marched from t0 to tF, and the fields at tF are the steady primal.
# tF must be long enough for the flow to settle: on the baseline CL is 0.172 at t = 2, 0.1376 at t = 10 and
# 0.1362 at t = 12, against 0.1356 for the converged steady flow. Every design starts from the fields of
# the previous one.
timep = TimeParameters(dt=0.05, tF=12.0)
solverp = SolverParameters(θ=1.0, matrix_freq_update=4, petsc_options=svms_petsc_options())
exportp = ExportParameters(vtu_interval=0, printinitial=false, printmodel=false,   # 0: no .vtu of the march
    name_tags=["airfoil"], fieldexport=[["uh", "ph"]])

case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(timep, physicalp, solverp, exportp,
        InitialParameters(u0=[1.0, 0.0, 0.0])), sprob)

# ---------------------------------------------------------------------------
# Objective of [CD, CL]: the drag, with a quadratic penalty on the distance from the
# target lift. NLopt gets no constraints from VMSAdjoint, only the bounds: a constraint
# goes in J. J must be differentiable: its derivative is taken with ForwardDiff.
# ---------------------------------------------------------------------------
CL_target = 0.3
J(CDCL) = CDCL[1] + 10 * (CDCL[2] - CL_target)^2

# ---------------------------------------------------------------------------
# Bounds of the design parameters, either
#   - keywords of AirfoilTools' default_bounds. For an RBF design: the upper control points
#     in [-Δy, upper], the lower ones in [lower, Δy]; the first of each surface stays Δy away
#     from the chord, on its side;
#   - or the two vectors themselves, for example each control point within 0.02 of the baseline:
#       w0 = design_parameters(rbfd); bounds = (w0 .- 0.02, w0 .+ 0.02)
# The baseline must be inside them.
# ---------------------------------------------------------------------------
bounds = (; upper=0.12, lower=-0.12, Δy=0.01)

# ---------------------------------------------------------------------------
# Thickness penalty: weight * Σ max(min_thickness - t(x), 0)^2, added to J. It keeps the
# surfaces from crossing. t(x) is checked from 1 % to 99 % of the chord: a min_thickness of
# 0.01 or more already penalizes the thin trailing edge of the NACA 0012 itself.
# ---------------------------------------------------------------------------
thick_penalty = ThickPenalty(active=true, min_thickness=0.005, weight=1000.0)

# ---------------------------------------------------------------------------
# Regularization (RBF designs only, off by default): every iter_reg designs, `fun(x, y)`
# smooths the y of each surface, and the smoothed airfoil becomes the baseline of that design.
# `fun` must leave the leading edge (the first point) where it is. It changes the airfoil
# without the optimizer knowing, which can mislead L-BFGS: use it only if the surface wiggles.
# ---------------------------------------------------------------------------
function smooth_surface(x, y)
    ys = copy(y)
    for k in 2:length(y)-1
        ys[k] = (y[k-1] + 2 * y[k] + y[k+1]) / 4
    end
    return ys
end
regularization = Regularization(active=false, iter_reg=5, fun=smooth_surface)

# ---------------------------------------------------------------------------
# Optimization settings
# ---------------------------------------------------------------------------
adj_solver = AdjSolver(
    primal=:svms,                        # or :picard, VA's own steady primal: faster, to check gradients
    bounds=bounds,
    thick_penalty=thick_penalty,
    regularization=regularization,
    # NLopt, any gradient-based algorithm with bounds: :LD_LBFGS (quasi-Newton),
    # :LD_MMA or :LD_CCSAQ (conservative steps), :LD_SLSQP, :LD_TNEWTON_PRECOND_RESTART
    opt_alg=:LD_LBFGS,
    maxeval=10,                          # designs (primal + adjoint each); raise for a real run. L-BFGS may run
                                         # one more, to finish the step it is in
    xtol_rel=1e-4, ftol_rel=1e-6,        # the optimization stops at the first criterion met
    mesh_stiffening=1.0,                 # mesh motion: raise it if the cells at the wall distort, 0 for none
    δ=1e-4)                              # step of finite_difference_analysis only: the gradient has no step

# Solve mode: (primal, adjoint)
timesol = (:steady, :steady)

problem = AdjointProblem(rbfd, case, adj_solver, timesol, J)

# ---------------------------------------------------------------------------
# Run, in a folder of its own
# ---------------------------------------------------------------------------
outdir = joinpath("RUNS", "RBF_Steady")
on_main(() -> mkpath(outdir))   # the first process makes the folder, then every process enters it
cd(outdir)

minJ, minw, ret = solve_adjoint_optimization(problem)
@info_main "Optimization finished ($ret): J = $minJ"

# ---------------------------------------------------------------------------
# Results: one line per design, and the best airfoil as a CSV file
# ---------------------------------------------------------------------------
on_main() do
    designs = load_designs("results")
    for r in designs
        # J includes the thickness penalty: a large one means that the step was too long
@info "design $(r.iter): J = $(r.objective.J) (penalty $(r.objective.penalty)), CD = $(r.objective.CD), CL = $(r.objective.CL)"
    end
    best = designs[argmin([r.objective.J for r in designs])]
    write_airfoil_csv("best_airfoil.csv", summary_airfoil(best))
    @info "best design: $(best.iter), airfoil in $(joinpath(outdir, "best_airfoil.csv"))"
end
