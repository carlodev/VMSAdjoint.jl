# =============================================================================
# The linear solvers of the coupled adjoint (phase 6), measured on the figure
# case's mesh (test/reference/figure_mesh_ag.msh: P2/P2, VMS(2), Re 1000):
#
#   mpiexec -n N julia +1.12.6 --startup-file=no --project=. test/perf/adjoint_solvers.jl [--out=DIR] [--tF=1.0] [--flow=svms|uniform] [--only=a,b] [--usolves=4]
#       [--svms_overlap=1]
#
# (MPI.jl's mpiexec: `using MPI; mpiexec()`). What a run does:
# 1. the primal: SVMS from the free stream to tF (dt 0.05, the figure case's
#    solver options), with SVMS's profiling on, so its time steps are measured
#    on the same processes; or, with --flow=uniform, the free stream itself
#    (only to check the solvers quickly);
# 2. two adjoint systems linearized on it, the CD adjoint (airfoil value [-1, 0]):
#    - steady: the operator of `solve_inc_adj(:steady)`, one solve;
#    - unsteady: the stage operator of the backward march, M/dt + K (θ = 1),
#      set up once and solved `usolves` times, as within one chunk of
#      `matrix_freq_update` steps; its right-hand side has the mass term of
#      the steady adjoint's solution;
# 3. every candidate PETSc solver (CANDIDATES, each with its own options prefix,
#    all in one PETSc session) on both systems: setup and solve times between
#    barriers (so the slowest rank's), iterations, PETSc's reason, and the error
#    against the exact solution (UMFPACK on the matrix gathered on MAIN).
#
# Writes DIR/solvers_n<N>.csv and DIR/svms_steps_n<N>.csv on MAIN.
# =============================================================================

using VMSAdjoint
using AirfoilTools
using Gridap
using Gridap.Algebra: symbolic_setup, numerical_setup, solve!, allocate_in_domain
using GridapPETSc
using MPI
using PartitionedArrays: getany, own_values, consistent!
using SegregatedVMSSolver.ParametersDef
import SegregatedVMSSolver
import VMSAdjoint.IncompressibleSolvers as VIS
import SegregatedVMSSolver.SolverOptions as SO
using VMSAdjoint.Equations: equations_adjoint

include(joinpath(@__DIR__, "..", "reference", "figure_case.jl"))

cli_option(name, default) = (a = filter(startswith("--$name="), ARGS); isempty(a) ? default : split(last(a), "="; limit=2)[2])

const NP = num_ranks()
const OUT = bcast_main(abspath(cli_option("out", joinpath(pwd(), "adjoint_solvers"))))
const TF = parse(Float64, cli_option("tF", "1.0"))
const FLOW = Symbol(cli_option("flow", "svms"))
const USOLVES = parse(Int, cli_option("usolves", "4"))
# SVMS's ASM overlap for both fields (svms_petsc_options() has 1)
const SVMS_OVERLAP = parse(Int, cli_option("svms_overlap", "1"))
const ONLY = let o = cli_option("only", "")
    isempty(o) ? nothing : split(o, ",")
end

# Options common to every candidate: the true (unpreconditioned) residual, so the
# tolerance means the same for every preconditioner (FGMRES and right-preconditioned
# GMRES), and no error on divergence: the reason is recorded instead.
common(p) = "-$(p)ksp_rtol 1e-10 -$(p)ksp_atol 0.0 -$(p)ksp_max_it 300 "

# GMRES(200) with ASM and LU blocks, as phase 5's default, with another overlap or
# classical Gram–Schmidt refined at every step (two reductions per iteration, not one per vector)
asm_options(p; overlap, cgs=false) =
    "-$(p)ksp_type gmres -$(p)ksp_gmres_restart 200 " *
    (cgs ? "-$(p)ksp_gmres_cgs_refinement_type refine_always " : "-$(p)ksp_gmres_modifiedgramschmidt ") *
    "-$(p)ksp_rtol 1e-12 -$(p)ksp_atol 0.0 -$(p)ksp_max_it 2000 " *
    "-$(p)pc_type asm -$(p)pc_asm_overlap $overlap -$(p)sub_pc_type lu"

# name => options (prefix `name_`)
const CANDIDATES = [
    # phase 5's default, left-preconditioned (its rtol is on the preconditioned residual)
    "asm" => p -> "-$(p)ksp_type gmres -$(p)ksp_gmres_restart 200 -$(p)ksp_gmres_modifiedgramschmidt " *
                  "-$(p)ksp_rtol 1e-12 -$(p)ksp_atol 0.0 -$(p)ksp_max_it 2000 " *
                  "-$(p)pc_type asm -$(p)pc_asm_overlap 1 -$(p)sub_pc_type lu",
    # the same, right-preconditioned
    "asmr" => p -> common(p) * "-$(p)ksp_type gmres -$(p)ksp_gmres_restart 200 -$(p)ksp_gmres_modifiedgramschmidt " *
                   "-$(p)ksp_pc_side right -$(p)pc_type asm -$(p)pc_asm_overlap 1 -$(p)sub_pc_type lu",
    # monolithic, incomplete factorizations of the blocks
    "asmilu" => p -> common(p) * "-$(p)ksp_type gmres -$(p)ksp_gmres_restart 200 -$(p)ksp_gmres_modifiedgramschmidt " *
                     "-$(p)ksp_pc_side right -$(p)pc_type asm -$(p)pc_asm_overlap 1 -$(p)sub_pc_type ilu " *
                     "-$(p)sub_pc_factor_levels 1",
    # Schur complement factorizations with SIMPLE's approximation (selfp:
    # A11 - A10 diag(A00)⁻¹ A01, with the PSPG block A11), one application of each
    # block solver per iteration: velocity ASM + LU (as SVMS's velocity solve),
    # pressure GAMG or ASM + LU
    "fsu" => p -> common(p) * "-$(p)ksp_type fgmres -$(p)ksp_gmres_restart 200 -$(p)pc_type fieldsplit " *
                  "-$(p)pc_fieldsplit_type schur -$(p)pc_fieldsplit_schur_fact_type upper " *
                  "-$(p)pc_fieldsplit_schur_precondition selfp " *
                  "-$(p)fieldsplit_u_ksp_type preonly -$(p)fieldsplit_u_pc_type asm -$(p)fieldsplit_u_pc_asm_overlap 1 " *
                  "-$(p)fieldsplit_u_sub_pc_type lu " *
                  "-$(p)fieldsplit_p_ksp_type preonly -$(p)fieldsplit_p_pc_type gamg",
    # the Schur complement preconditioned by the stabilized pressure block alone (PSPG: τ∫∇p⋅∇q)
    "fsua11" => p -> common(p) * "-$(p)ksp_type fgmres -$(p)ksp_gmres_restart 200 -$(p)pc_type fieldsplit " *
                     "-$(p)pc_fieldsplit_type schur -$(p)pc_fieldsplit_schur_fact_type upper " *
                     "-$(p)pc_fieldsplit_schur_precondition a11 " *
                     "-$(p)fieldsplit_u_ksp_type preonly -$(p)fieldsplit_u_pc_type asm -$(p)fieldsplit_u_pc_asm_overlap 1 " *
                     "-$(p)fieldsplit_u_sub_pc_type lu " *
                     "-$(p)fieldsplit_p_ksp_type preonly -$(p)fieldsplit_p_pc_type gamg",
    "fsf" => p -> common(p) * "-$(p)ksp_type fgmres -$(p)ksp_gmres_restart 200 -$(p)pc_type fieldsplit " *
                  "-$(p)pc_fieldsplit_type schur -$(p)pc_fieldsplit_schur_fact_type full " *
                  "-$(p)pc_fieldsplit_schur_precondition selfp " *
                  "-$(p)fieldsplit_u_ksp_type preonly -$(p)fieldsplit_u_pc_type asm -$(p)fieldsplit_u_pc_asm_overlap 1 " *
                  "-$(p)fieldsplit_u_sub_pc_type lu " *
                  "-$(p)fieldsplit_p_ksp_type preonly -$(p)fieldsplit_p_pc_type gamg",
    "fsuasm" => p -> common(p) * "-$(p)ksp_type fgmres -$(p)ksp_gmres_restart 200 -$(p)pc_type fieldsplit " *
                     "-$(p)pc_fieldsplit_type schur -$(p)pc_fieldsplit_schur_fact_type upper " *
                     "-$(p)pc_fieldsplit_schur_precondition selfp " *
                     "-$(p)fieldsplit_u_ksp_type preonly -$(p)fieldsplit_u_pc_type asm -$(p)fieldsplit_u_pc_asm_overlap 1 " *
                     "-$(p)fieldsplit_u_sub_pc_type lu " *
                     "-$(p)fieldsplit_p_ksp_type preonly -$(p)fieldsplit_p_pc_type asm -$(p)fieldsplit_p_pc_asm_overlap 1 " *
                     "-$(p)fieldsplit_p_sub_pc_type lu",
    # nested (Liu et al. 2020): the Schur complement applied matrix-free, with inner
    # Krylov solves of the velocity block, its Krylov solve preconditioned by GAMG on
    # SIMPLE's approximation; inner tolerances 1e-2
    "nest" => p -> common(p) * "-$(p)ksp_type fgmres -$(p)ksp_gmres_restart 200 -$(p)pc_type fieldsplit " *
                   "-$(p)pc_fieldsplit_type schur -$(p)pc_fieldsplit_schur_fact_type full " *
                   "-$(p)pc_fieldsplit_schur_precondition selfp " *
                   "-$(p)fieldsplit_u_ksp_type gmres -$(p)fieldsplit_u_ksp_rtol 1e-2 -$(p)fieldsplit_u_pc_type asm " *
                   "-$(p)fieldsplit_u_pc_asm_overlap 1 -$(p)fieldsplit_u_sub_pc_type lu " *
                   "-$(p)fieldsplit_p_ksp_type gmres -$(p)fieldsplit_p_ksp_rtol 1e-2 -$(p)fieldsplit_p_pc_type gamg",
    # phase 5's default with two layers of overlap
    "asm2" => p -> "-$(p)ksp_type gmres -$(p)ksp_gmres_restart 200 -$(p)ksp_gmres_modifiedgramschmidt " *
                   "-$(p)ksp_rtol 1e-12 -$(p)ksp_atol 0.0 -$(p)ksp_max_it 2000 " *
                   "-$(p)pc_type asm -$(p)pc_asm_overlap 2 -$(p)sub_pc_type lu",
    # wider overlaps (one layer of PETSc's overlap is one ring of matrix neighbours,
    # about one P2 element), alone and with refined classical Gram–Schmidt
    "asm3" => p -> asm_options(p; overlap=3),
    "asm4" => p -> asm_options(p; overlap=4),
    "asm6" => p -> asm_options(p; overlap=6),
    "asm8" => p -> asm_options(p; overlap=8),
    "asm2cgs" => p -> asm_options(p; overlap=2, cgs=true),
    "asm3cgs" => p -> asm_options(p; overlap=3, cgs=true),
    "asm4cgs" => p -> asm_options(p; overlap=4, cgs=true),
    # phase 5's default with classical Gram–Schmidt refined at every step: two
    # reductions per iteration instead of one per Krylov vector
    "asmcgs" => p -> "-$(p)ksp_type gmres -$(p)ksp_gmres_restart 200 -$(p)ksp_gmres_cgs_refinement_type refine_always " *
                     "-$(p)ksp_rtol 1e-12 -$(p)ksp_atol 0.0 -$(p)ksp_max_it 2000 " *
                     "-$(p)pc_type asm -$(p)pc_asm_overlap 1 -$(p)sub_pc_type lu",
    # the PSPG block for the Schur complement, multigrid for both blocks: no block's
    # solve depends on the number of ranks
    "fsgamg" => p -> common(p) * "-$(p)ksp_type fgmres -$(p)ksp_gmres_restart 200 -$(p)pc_type fieldsplit " *
                     "-$(p)pc_fieldsplit_type schur -$(p)pc_fieldsplit_schur_fact_type upper " *
                     "-$(p)pc_fieldsplit_schur_precondition a11 " *
                     "-$(p)fieldsplit_u_ksp_type preonly -$(p)fieldsplit_u_pc_type gamg " *
                     "-$(p)fieldsplit_p_ksp_type preonly -$(p)fieldsplit_p_pc_type gamg",
    # the velocity block solved by an inner Krylov method (ASM + LU) to 1e-2, so the
    # outer iterations do not see the ranks' blocks
    "fsinner" => p -> common(p) * "-$(p)ksp_type fgmres -$(p)ksp_gmres_restart 200 -$(p)pc_type fieldsplit " *
                      "-$(p)pc_fieldsplit_type schur -$(p)pc_fieldsplit_schur_fact_type upper " *
                      "-$(p)pc_fieldsplit_schur_precondition a11 " *
                      "-$(p)fieldsplit_u_ksp_type gmres -$(p)fieldsplit_u_ksp_rtol 1e-2 -$(p)fieldsplit_u_ksp_max_it 100 " *
                      "-$(p)fieldsplit_u_pc_type asm -$(p)fieldsplit_u_pc_asm_overlap 1 -$(p)fieldsplit_u_sub_pc_type lu " *
                      "-$(p)fieldsplit_p_ksp_type preonly -$(p)fieldsplit_p_pc_type gamg",
    # least-squares commutator for the Schur complement
    "lsc" => p -> common(p) * "-$(p)ksp_type fgmres -$(p)ksp_gmres_restart 200 -$(p)pc_type fieldsplit " *
                  "-$(p)pc_fieldsplit_type schur -$(p)pc_fieldsplit_schur_fact_type upper " *
                  "-$(p)pc_fieldsplit_schur_precondition self " *
                  "-$(p)fieldsplit_u_ksp_type preonly -$(p)fieldsplit_u_pc_type asm -$(p)fieldsplit_u_pc_asm_overlap 1 " *
                  "-$(p)fieldsplit_u_sub_pc_type lu " *
                  "-$(p)fieldsplit_p_ksp_type gmres -$(p)fieldsplit_p_ksp_rtol 1e-2 -$(p)fieldsplit_p_pc_type lsc " *
                  "-$(p)fieldsplit_p_lsc_pc_type gamg",
]

function bench_case(T)
    (; rbfd, case) = figure_case(:steady)
    sp = case.simulationp
    timep = TimeParameters(dt=time_params(case).dt, tF=T)
    solverp = SolverParameters(sp.solverp; petsc_options=replace(svms_petsc_options(),
        r"_pc_asm_overlap \d+" => "_pc_asm_overlap $SVMS_OVERLAP"))
    return (; rbfd, case=Airfoil(case.meshp, SimulationParameters(timep, sp.physicalp, solverp, sp.exportp, sp.intialp), case.sprob))
end

"Collective. `f()` timed between barriers: the slowest rank's time."
function timed(f)
    MPI.Barrier(MPI.COMM_WORLD)
    t = time()
    out = f()
    MPI.Barrier(MPI.COMM_WORLD)
    return out, time() - t
end

# The largest difference over the owned values, relative to the largest value. Not
# norm(x, Inf): PartitionedArrays 0.3.5 computes it as (Σ ‖·‖^p)^(1/p), which for p = Inf
# gives 1.0 for any vector (seen 2026-12-20)
own_max(f, a, b) = global_max(getany(map((u, v) -> maximum(f.(u, v); init=0.0), own_values(a), own_values(b))))
relerr(x, x_ref) = own_max((u, v) -> abs(u - v), x, x_ref) / own_max((u, _) -> abs(u), x_ref, x_ref)

# PETSc's default error handler returns the error on rank 0 only: the other ranks
# sleep 10 s and abort, which ends the job. Returned on every rank instead, a failing
# candidate (GMRES's breakdown check, error 82) is recorded and the next one runs.
return_petsc_errors() = ccall(VIS.petsc_function(:PetscPushErrorHandler), Cint, (Ptr{Cvoid}, Ptr{Cvoid}),
                              VIS.petsc_function(:PetscReturnErrorHandler), C_NULL)

# Progress on MAIN, flushed at once: a redirected stdout or stderr is otherwise written
# only when the process ends (Git Bash on Windows)
const T_START = time()
report(msg) = i_am_main_rank() && (println(stdout, "[$(round(time() - T_START, digits=1)) s] ", msg); flush(stdout))

"Collective. UMFPACK (VA's former `:cpu` backend, removed 2026-12-20: the matrix gathered on MAIN) on `A x = b` for each `b` of `bs`; the exact solution."
function run_umfpack(A, bs)
    ns, t_setup = timed(() -> numerical_setup(symbolic_setup(LUSolver(), A), A))
    x = allocate_in_domain(A)
    t_solve = Float64[]
    for b in bs
        _, t = timed(() -> solve!(x, ns, b))
        push!(t_solve, t)
    end
    return x, (; t_setup, t_solve, its=fill(1, length(bs)), reasons=fill(1, length(bs)), err=0.0)
end

"""
Collective. One candidate on the system `A x = b` (each right-hand side of `bs`), set up and solved as VA's
`CoupledPETScSolver` does: SVMS's `create_PETSc_setup` and its `solve!`, with no garbage collection per solve
(GridapPETSc's own `solve!` runs one, which the measurements before 2026-12-20 include).
"""
function run_candidate(name, A, bs, x_ref, rows)
    ns, t_setup = timed(() -> SO.create_PETSc_setup(A, VIS.petsc_ksp_setup("$(name)_", rows)))
    x = allocate_in_domain(A)
    t_solve, its, reasons, err = Float64[], Int[], Int[], NaN
    for b in bs
        fill!(x, 0.0)
        _, t = timed(() -> solve!(x, ns, b))
        push!(t_solve, t)
        push!(its, SO.krylov_iterations(ns))
        push!(reasons, SO.ksp_converged_reason(ns))
    end
    err = relerr(x, x_ref)   # of the last right-hand side
    GridapPETSc.Finalize(ns.ns)
    return (; t_setup, t_solve, its, reasons, err)
end

function main()
    rundir = joinpath(OUT, "run_n$NP")
    on_main(() -> mkpath(rundir))
    (; rbfd, case) = bench_case(TF)
    D = space_dim(case)
    (; dt) = time_params(case)
    am = AirfoilModel(rbfd, FIGURE_MESH[:ag], case)
    prob = am.problem

    # 1. the primal
    svms_steps = nothing
    if FLOW === :svms
        SegregatedVMSSolver.Profiling.reset_profiling!()
        SegregatedVMSSolver.Profiling.enable_profiling!()
        primal, t_svms = timed(() -> solve_svms_primal(am, case, :steady; dir=joinpath(rundir, "svms")))
        SegregatedVMSSolver.Profiling.disable_profiling!()
        svms_steps = copy(SegregatedVMSSolver.Profiling.STEP_LOG)
        uh, ph = primal.uh, primal.ph
        report("SVMS primal to t = $TF in $(round(t_svms, digits=1)) s")
    else
        uh = interpolate(VectorValue(1.0, zeros(D - 1)...), prob.V)
        ph = interpolate(0.0, prob.Q)
    end

    # 2. the adjoint systems
    u_zero = VectorValue(zeros(D)...)
    U = TrialFESpace(prob.V, [VectorValue(-1.0, zeros(D - 1)...), u_zero, u_zero])
    P = TrialFESpace(prob.Q, 0.0)
    X, Y = MultiFieldFESpace([U, P]), MultiFieldFESpace([prob.V, prob.Q])
    rows = field_split_rows(Y, D)
    nu, np_ = global_sum(length(rows.velocity)), global_sum(length(rows.pressure))
    report("adjoint system: $nu velocity and $np_ pressure DOFs on $NP processes")

    (op_s, t_asm_s) = timed(() -> AffineFEOperator(equations_adjoint(case, prob, uh, :steady; ph)..., X, Y))
    A_s, b_s = get_matrix(op_s), get_vector(op_s)
    report("steady system assembled")
    x_ref_s, lu_s = run_umfpack(A_s, [b_s])
    t_lu_s = lu_s.t_setup + lu_s.t_solve[1]
    wait(consistent!(x_ref_s))   # the ghost values, for the FE function
    ϕ = FEFunction(X, x_ref_s)
    m, res_u, rhs_u = equations_adjoint(case, prob, uh, :unsteady; ph, uh_prev=uh)
    (op_u, t_asm_u) = timed(() -> AffineFEOperator((x, y) -> res_u(0.0, x, y) + (1 / dt) * m(0.0, x, y),
        y -> rhs_u(0.0, y) + (1 / dt) * m(0.0, ϕ, y), X, Y))
    A_u, b_u = get_matrix(op_u), get_vector(op_u)
    x_ref_u, lu_u = run_umfpack(A_u, fill(b_u, USOLVES))
    t_lu_u = lu_u.t_setup + lu_u.t_solve[1]
    report("assembly: steady $(round(t_asm_s, digits=2)) s, unsteady $(round(t_asm_u, digits=2)) s; " *
               "UMFPACK on MAIN: steady $(round(t_lu_s, digits=2)) s, unsteady $(round(t_lu_u, digits=2)) s")

    # 3. the candidates
    cands = isnothing(ONLY) ? CANDIDATES : filter(c -> first(c) in ONLY, CANDIDATES)
    opts = join([last(c)("$(first(c))_") for c in cands], " ")
    results = Any[(; name="umfpack", system="steady", lu_s...), (; name="umfpack", system="unsteady", lu_u...)]
    for r in results
        report("umfpack $(r.system): setup $(round(r.t_setup, digits=3)) s, solve $(round.(r.t_solve, digits=3)) s")
    end
    GridapPETSc.with(args=split(opts)) do
        VIS.register_schur_complement()   # SVMS's session came first (PETSc 3.15.2)
        return_petsc_errors()
        for (name, _) in cands
            for (system, A, bs, x_ref) in (("steady", A_s, [b_s], x_ref_s), ("unsteady", A_u, fill(b_u, USOLVES), x_ref_u))
                report("$name $system ...")
                r = try
                    run_candidate(name, A, bs, x_ref, rows)
                catch e
                    report("$name, $system FAILED: $(sprint(showerror, e))")
                    (; t_setup=NaN, t_solve=[NaN], its=[-1], reasons=[0], err=NaN)
                end
                push!(results, (; name, system, r...))
                report("$name $system: setup $(round(r.t_setup, digits=3)) s, solve $(round.(r.t_solve, digits=3)) s, " *
                           "iterations $(r.its), reason $(r.reasons), error $(r.err)")
            end
        end
        VIS.check_petsc_objects("the candidates")
    end

    on_main() do
        open(joinpath(OUT, "solvers_n$NP.csv"), "w") do io
            println(io, "# np = $NP, flow = $FLOW, tF = $TF; $nu velocity and $np_ pressure DOFs; " *
                        "assembly steady $t_asm_s s unsteady $t_asm_u s; UMFPACK steady $t_lu_s s unsteady $t_lu_u s")
            println(io, "name,system,setup_s,solve_s_mean,solve_s_first,iterations,reason,error")
            for r in results
                println(io, join((r.name, r.system, r.t_setup, sum(r.t_solve) / length(r.t_solve), r.t_solve[1],
                    r.its[end], r.reasons[end], r.err), ","))
            end
        end
        if !isnothing(svms_steps)
            open(joinpath(OUT, "svms_steps_n$NP.csv"), "w") do io
                println(io, "step,t,wall_time,matrix_update,inner_iterations,velocity_krylov,pressure_krylov")
                for s in svms_steps
                    println(io, join((s.step, s.t, s.wall_time, s.matrix_update, s.inner_iterations,
                        s.velocity_krylov, s.pressure_krylov), ","))
                end
            end
        end
    end
    return nothing
end

main()
