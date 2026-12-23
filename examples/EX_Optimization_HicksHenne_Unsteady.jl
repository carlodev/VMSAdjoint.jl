using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef

# =============================================================================
# Hicks-Henne design, unsteady primal, unsteady adjoint: the mean drag-to-lift
# ratio of a NACA 0012 that sheds vortices (AoA = 10 deg, Re = 1000)
#
# This example goes through the options of the FLOW and of the SOLVERS: the time
# window, the stabilization, the unsteady adjoint, the output, PETSc.
#
# What differs from the steady problem of EX_Optimization_RBF_Steady.jl:
#   - the angle of attack: at 2.5 deg the flow is steady, at 10 deg it sheds vortices
#     and has no steady state to optimize. The objective is that of the MEAN CD and CL;
#   - a time_window, over which the primal and the gradient are averaged;
#   - the adjoint marches backward in time over the whole record, on the primal's
#     snapshots: it needs time after the window, and disk space.
# On one process a design takes about 35 minutes, 28 of them for the adjoint, and 0.5 GB of
# disk. To try the script first, shorten tF and time_window, and set maxeval = 1.
#
# The output goes to ./RUNS/HicksHenne_Unsteady (run from the package root), as in
# EX_Optimization_RBF_Steady.jl. A second run appends to history.csv: delete the
# folder first, or rename it.
#
#   julia +1.12.6 --startup-file=no --project=. examples/EX_Optimization_HicksHenne_Unsteady.jl
#
# On several processes, one MPI rank per part (see also svms_options below):
#   mpiexecjl --project=. -n 4 examples/EX_Optimization_HicksHenne_Unsteady.jl
# =============================================================================

# closing_tol = 0 keeps the blunt trailing edge open: the mesh has an airfoil_base
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "n0012.csv"))...; closing_tol=0)

# 8 + 8 Hicks-Henne bumps (EX_Design_HicksHenne.jl shows what their options do)
hhd = HicksHenneDesign(ap0, 8; t=3)

# ---------------------------------------------------------------------------
# Mesh (AirfoilGmsh): triangles with a boundary layer, finer in the wake, where the vortices are
# (EX_Mesh_Deformation.jl shows the mesh types)
# ---------------------------------------------------------------------------
AoA = 10.0
meshinfo = AirfoilMesh(DomainInfo(dimension=2, AoA=AoA, C=4.0, L=5.0, elements=:tri, hybrid=true),
    DomainMeshDivisions(airfoil_top=DomainDivision(100, 1.0), airfoil_bottom=DomainDivision(80, 1.0)),
    BoundaryLayer(H_levels=0.02, N_levels=12, G=1.2),
    HybridSizes(farfield=0.6, wake=0.06, wake_length=2.0, wake_width=0.4);
    folder="MeshFiles")

# ---------------------------------------------------------------------------
# Stabilization: VMS(order), with elements of that order. Its options, in full:
#   StabilizedProblem(VMS(2), TensorFormulation(r=2, Ci=[4, 36], dt_limiter=NoLimiter()), false)
#   - VMS(2; reynolds_stress=true) adds the second VMS term, the Reynolds stress of the fine scales,
#     to the primal and its counterpart to the adjoint (primal=:svms only);
#   - Ci are the constants of τm: advective, diffusive;
#   - dt_limiter keeps τm from vanishing with a small dt: AdvectiveLimiter(C_adv=1.0),
#     DiffusiveLimiter(C_diff=1.0), CombinedLimiter(C_adv=1.0, C_diff=1.0).
# Keep VMS and the last argument (skew) false: the adjoint is that of the VMS formulation.
# ---------------------------------------------------------------------------
sprob = StabilizedProblem(VMS(2))
physicalp = PhysicalParameters(Re=1000, u_in=[1.0, 0.0])

# ---------------------------------------------------------------------------
# Time. The record of one design, with the primal marching forward and the adjoint backward:
#
#   t0 = 0             t = 20            t = 26.4        tF = 32.5
#   |------------------|=================|---------------|
#    the shedding       time_window: the  the adjoint, from tF
#    develops           averages          back, settles
#
# - dt: 32 steps per period here (the period is 1.6 time units);
# - time_window: whole periods, here 4, after the start-up. On the baseline the shedding starts
#   around t = 10 and is periodic from t = 20. The next designs start from the fields of the
#   previous one, so only the first design needs all of the start-up;
# - tF: the adjoint starts from zero at tF and needs a few chords of time to settle before it
#   enters the window, here 6. Raise tF until the gradient stops changing.
# t_endramp and ramp_type ramp the inflow velocity up from 0. Leave them out here: the case
# starts from the free stream in the whole domain (InitialParameters below), not from rest.
# ---------------------------------------------------------------------------
timep = TimeParameters(t0=0.0, dt=0.05, tF=32.5, time_window=(20.0, 26.4))

# ---------------------------------------------------------------------------
# Solver of the primal (SegregatedVMSSolver)
# ---------------------------------------------------------------------------
# svms_petsc_options() is a string of PETSc options: GMRES, additive Schwarz with an overlap of 1, an LU
# factorization of each block. On several processes a larger overlap is much faster: on the mesh of
# test/reference, four processes took 10.4 s per step with 1 and 1.6 s with 6. On one process it has no effect.
svms_options = replace(svms_petsc_options(), "asm_overlap 1" => "asm_overlap 6")

solverp = SolverParameters(
    θ=1.0,                      # 1: implicit Euler, robust, but it damps the vortices; 0.5: second order, but on
                                # this mesh the start-up diverges with 0.5 and 0.7
    matrix_freq_update=4,       # steps between two updates of the matrices, of the primal AND of the adjoint.
                                # Compare the gradient with 1 on one design before trusting a larger value
    M=20,                       # at most M + 1 inner iterations (velocity, pressure) per step
    petsc_options=svms_options)

# ---------------------------------------------------------------------------
# Output of the primal, in results/design_<k>/primal
# ---------------------------------------------------------------------------
exportp = ExportParameters(
    vtu_interval=50,            # a .vtu every 50 steps, 13 per design; 0: none. For a film of the vortices take 4
    printinitial=false, printmodel=false,
    # surface data, every step. Cp, Cf and the forces on the airfoil are always there, for the summary
    name_tags=["airfoil"], fieldexport=[["uh", "ph", "friction"]],
    snapshot_eltype=Float64)    # the snapshots the adjoint reads, one per step; Float32: half the disk space

case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(timep, physicalp, solverp, exportp,
        InitialParameters(u0=[1.0, 0.0, 0.0])), sprob)

J(CDCL) = CDCL[1] / CDCL[2]   # of the mean CD and CL

# ---------------------------------------------------------------------------
# Solver of the adjoint
# ---------------------------------------------------------------------------
adjoint_solverp = AdjointSolverParameters(
    θ=1.0,                      # its own θ; nothing (the default) takes the primal's
    # Steps after tF - transient_steps * dt never enter the averages. A guard for a window that
    # ends near tF: here it ends 122 steps before, so it changes nothing
    transient_steps=10,
    # PETSc options, every one with the prefix adj_ (the adjoint) or mesh_ (the mesh motion).
    # The defaults, written out here: GMRES with additive Schwarz, conjugate gradients with multigrid.
    # Add to them with *, for example default_adjoint_petsc_options() * " -adj_ksp_monitor"
    petsc_options=default_adjoint_petsc_options(),
    mesh_petsc_options=default_mesh_petsc_options())

# Output of the adjoint, in results/design_<k>/adjoint
adjoint_exportp = AdjointExportParameters(
    vtu_export=["uhadj", "phadj"],   # any of "uh", "ph" (the primal at the same time), "uhadj", "phadj"; [] for none
    vtu_interval=50)                 # nothing (the default) takes the primal's; 0: only the start, at tF

# ---------------------------------------------------------------------------
# Optimization settings (EX_Optimization_RBF_Steady.jl has them all)
# ---------------------------------------------------------------------------
adj_solver = AdjSolver(
    primal=:svms,                        # the only unsteady primal
    bounds=(; amplitude=0.02),
    thick_penalty=ThickPenalty(),
    opt_alg=:LD_LBFGS,
    maxeval=5,                           # designs (primal + adjoint each); raise for a real run
    xtol_rel=1e-4, ftol_rel=1e-6,
    solverp=adjoint_solverp,
    exportp=adjoint_exportp)

# Solve mode: (primal, adjoint). The gradient pairs the primal and the adjoint at each time step of the
# window, which the product of their averages, in (:unsteady, :steady), does not
timesol = (:unsteady, :unsteady)

problem = AdjointProblem(hhd, case, adj_solver, timesol, J)

# ---------------------------------------------------------------------------
# Run, in a folder of its own
# ---------------------------------------------------------------------------
outdir = joinpath("RUNS", "HicksHenne_Unsteady")
on_main(() -> mkpath(outdir))   # the first process makes the folder, then every process enters it
cd(outdir)

minJ, minw, ret = solve_adjoint_optimization(problem)
@info_main "Optimization finished ($ret): J = $minJ"

on_main() do
    designs = load_designs("results")
    for r in designs
        # J includes the thickness penalty
@info "design $(r.iter): J = $(r.objective.J) (penalty $(r.objective.penalty)), " *
      "mean CD = $(r.objective.CD), mean CL = $(r.objective.CL)"
    end
    best = designs[argmin([r.objective.J for r in designs])]
    write_airfoil_csv("best_airfoil.csv", summary_airfoil(best))
    @info "best design: $(best.iter), airfoil in $(joinpath(outdir, "best_airfoil.csv"))"
end
