# =============================================================================
# The unsteady adjoint grows without bound on a coarse structured case
#
# NACA 0012, AoA 2.5 deg, Re 1000, structured mesh (meshref 0.5), VMS(1):
# the case of test/steady_workflow.jl. Run by hand:
#
#   julia +1.12.6 --startup-file=no --project=. test/unsteady_adjoint_divergence/unsteady_adjoint_divergence.jl
#
#   1. steady primal (Picard), and how far it converged;
#   2. steady adjoint;
#   3. unsteady adjoint, linearized about that same steady flow at every time
#      step (no primal history involved), marched from scratch to each τ in
#      τ_ends: does it approach the steady adjoint, or grow?
#   4. is the steady flow a steady state of the unsteady primal? The unsteady
#      primal is started from it and its drift printed.
#
# The time step enters the stabilization, so the steady flow, the steady
# adjoint and the unsteady adjoint all use the same dt.
# =============================================================================

using VMSAdjoint
using AirfoilTools
using SegregatedVMSSolver.ParametersDef
using LinearAlgebra
using Printf

using Gridap

dt = 0.1                                   # time step, also in the stabilization
τ_ends = [2.5, 5.0, 10.0, 20.0, 40.0]      # adjoint time of each unsteady adjoint run
t_drift = 10.0                             # how long the unsteady primal runs from the steady flow
adj_bc = [0.0, -1.0]                       # adjoint of CL; [-1.0, 0.0] for CD

# ---------------------------------------------------------------------------
# Geometry, design and flow (as in test/steady_workflow.jl)
# ---------------------------------------------------------------------------
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "..", "examples", "n0012.csv"))...;
    closing_tol=0)
control_px = collect(LinRange(0.1, 0.9, 4))
rbfd = RBFDesign(RBFGeometry(ControlPoints(control_px, control_px),
    RBFFunctionLocalSupport(RBF_CP4, 0.25)), ap0)

physicalp = PhysicalParameters(Re=1000, u_in=[1.0, 0.0])
meshinfo = AirfoilMesh{Structured}(AoA=2.5, MS=MeshSize(meshref=0.5))
exportp = ExportParameters(printinitial=false, printmodel=false, name_tags=["airfoil"],
    fieldexport=[["uh", "ph"]],vtu_interval=1)

# One case per run length. `freq` is how often the unsteady solvers rebuild
# their matrix: the frozen adjoint is linearized about one fixed flow, so once is
# exact. `window` is where the unsteady solvers average (physical time).
case(tF; freq=4, window=(0.0, dt)) = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(TimeParameters(dt=dt, tF=tF, time_window=window), physicalp,
        SolverParameters(θ=1.0, matrix_freq_update=freq), exportp),
    StabilizedProblem(VMS(1)))


# The mesh and the results are written to a temporary folder.
cd(mktempdir())
case0 = case(1.0)
am = AirfoilModel(generate_model(rbfd, 0, 0.0, meshinfo, physicalp, "MeshFiles"), case0)

# ---------------------------------------------------------------------------
# 1. Steady primal: Picard until the relative change is below 1e-6
# ---------------------------------------------------------------------------
uh, ph = solve_inc_primal(am, case0, :steady; picard_iters=200)
u_s, p_s = copy(uh.free_values), copy(ph.free_values)
picard = am.params[:picard_residual]
_, (CD, CL) = obj_fun(am, case0, uh, ph, ThickPenalty(), first)



# ---------------------------------------------------------------------------
# 2. Steady adjoint
# ---------------------------------------------------------------------------
uhadj, phadj = solve_inc_adj(am, case0, adj_bc, :steady, uh, ph)
ψ_s = copy(uhadj.free_values)



    n = round(Int,  10.0/ dt) + 1
    am.params[:UH] = fill(u_s, n)   # the primal "history": the steady flow at every time
    am.params[:PH] = fill(p_s, n)

uhadj_u, phadj_u = solve_inc_adj(am, case(10.0; freq=2), adj_bc, :unsteady, uh, ph;
        adj_transient_steps=0)




# ---------------------------------------------------------------------------
# 4. Unsteady primal started from the steady flow
# ---------------------------------------------------------------------------
solve_inc_primal(am, case(t_drift; window=(t_drift - dt, t_drift)), :unsteady; uh0=uh, ph0=ph)
UH = am.params[:UH]
drift_rows = [(t, relnorm(UH[round(Int, t / dt)+1], u_s)) for t in 1.0:1.0:t_drift]

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
println("\n==== dt = $dt, adjoint boundary value $adj_bc ====")
@printf("1. steady primal: CD = %.6f, CL = %.6f; last Picard change: rel Δu = %.1e, rel Δp = %.1e (tol %.0e)\n",
    CD, CL, picard.rel_du, picard.rel_dp, picard.tol)
println("3. unsteady adjoint, linearized about the steady flow:")
println("       τ     |ψ(τ)|/|ψ_steady|   |ψ(τ) - ψ_steady|/|ψ_steady|")
for (T, r, e) in adjoint_rows
    @printf("   %6.1f    %14.4g    %14.4g\n", T, r, e)
end
println("4. unsteady primal started from the steady flow:")
println("       t     |u(t) - u_steady|/|u_steady|")
for (t, d) in drift_rows
    @printf("   %6.1f    %14.4g\n", t, d)
end


######################


############################



Ω = Triangulation(am.model)

writevtk(Ω, "SteadyPrimal"; nsubcells=1, cellfields=["uh" => uh, "ph" => ph])
writevtk(Ω, "SteadyAdjoint"; nsubcells=1, cellfields=["uhadj" => uhadj, "phadj"=>phadj])
