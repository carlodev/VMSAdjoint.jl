# =============================================================================
# The unsteady adjoint's march with each linear solver (phase 6), on the figure
# case's mesh, against SVMS's primal on the same processes:
#
#   mpiexec -n N julia +1.12.6 --startup-file=no --project=. test/perf/adjoint_march.jl [--out=DIR] [--tF=1.0] [--only=a,b]
#       [--svms_overlap=1]
#
# 1. SVMS's unsteady primal from the free stream to tF (dt 0.05, a snapshot at
#    every step), with SVMS's profiling on: its time per step;
# 2. for each candidate (CANDIDATES: PETSc options, each in a PETSc session of
#    its own, as a design would have it) the CD adjoint's backward march over the
#    same steps, `solve_inc_adj(:unsteady)` as the optimization runs it (chunks
#    of SolverParameters.matrix_freq_update steps, the gradient of the figure's
#    parameter summed at every step of the window t ∈ [tF/2, tF]), timed between
#    barriers;
# 3. the gradient of each candidate against the default's (`asm`). Until
#    2026-12-20 the reference was UMFPACK's exact solve, the backend `:cpu`,
#    since removed.
#
# Writes DIR/march_n<N>.csv and DIR/svms_steps_n<N>.csv on MAIN.
# =============================================================================

using VMSAdjoint
using AirfoilTools
using Gridap
using MPI
using SegregatedVMSSolver.ParametersDef
import SegregatedVMSSolver

include(joinpath(@__DIR__, "..", "reference", "figure_case.jl"))

cli_option(name, default) = (a = filter(startswith("--$name="), ARGS); isempty(a) ? default : split(last(a), "="; limit=2)[2])

const NP = num_ranks()
const OUT = bcast_main(abspath(cli_option("out", joinpath(pwd(), "adjoint_march"))))
const TF = parse(Float64, cli_option("tF", "1.0"))
const ONLY = let o = cli_option("only", "")
    isempty(o) ? nothing : split(o, ",")
end
# SVMS's ASM overlap for both fields (svms_petsc_options() has 1)
const SVMS_OVERLAP = parse(Int, cli_option("svms_overlap", "1"))
const T_START = time()
report(msg) = i_am_main_rank() && (println(stdout, "[$(round(time() - T_START, digits=1)) s] ", msg); flush(stdout))

asm_u = "-adj_fieldsplit_u_ksp_type preonly -adj_fieldsplit_u_pc_type asm -adj_fieldsplit_u_pc_asm_overlap 1 " *
        "-adj_fieldsplit_u_sub_pc_type lu "
schur(fact, pre) = "-adj_pc_type fieldsplit -adj_pc_fieldsplit_type schur -adj_pc_fieldsplit_schur_fact_type $fact " *
                   "-adj_pc_fieldsplit_schur_precondition $pre "
fgmres(rtol) = "-adj_ksp_type fgmres -adj_ksp_gmres_restart 200 -adj_ksp_rtol $rtol -adj_ksp_atol 0.0 " *
               "-adj_ksp_max_it 1000 -adj_ksp_error_if_not_converged "

asm_overlap(n) = replace(default_adjoint_petsc_options(), r"-adj_pc_asm_overlap \d+" => "-adj_pc_asm_overlap $n")

# name => PETSc options
const CANDIDATES = [
    "asm" => (default_adjoint_petsc_options()),
    # the default's Krylov method, the rank blocks without overlap, or with n layers
    "bj" => (replace(default_adjoint_petsc_options(), r"-adj_pc_type asm -adj_pc_asm_overlap \d+" => "-adj_pc_type bjacobi")),
    "asm1" => (asm_overlap(1)),
    "asm2" => (asm_overlap(2)),
    "asm3" => (asm_overlap(3)),
    "asm4" => (asm_overlap(4)),
    "a11u" => (fgmres(1e-10) * schur("upper", "a11") * asm_u * "-adj_fieldsplit_p_ksp_type preonly -adj_fieldsplit_p_pc_type gamg"),
    "a11u8" => (fgmres(1e-8) * schur("upper", "a11") * asm_u * "-adj_fieldsplit_p_ksp_type preonly -adj_fieldsplit_p_pc_type gamg"),
    "a11f" => (fgmres(1e-10) * schur("full", "a11") * asm_u * "-adj_fieldsplit_p_ksp_type preonly -adj_fieldsplit_p_pc_type gamg"),
    "a11uasm" => (fgmres(1e-10) * schur("upper", "a11") * asm_u *
                          "-adj_fieldsplit_p_ksp_type preonly -adj_fieldsplit_p_pc_type asm -adj_fieldsplit_p_pc_asm_overlap 1 " *
                          "-adj_fieldsplit_p_sub_pc_type lu"),
    # again, compiled: the first march of a process includes its compilation
    "asm_again" => default_adjoint_petsc_options(),
]

# PETSc's default error handler returns the error on rank 0 only: the other ranks
# sleep 10 s and abort, which ends the job. Returned on every rank instead, a failing
# candidate (GMRES's breakdown check, error 82) is recorded and the next one runs.
return_petsc_errors() = ccall(VMSAdjoint.IncompressibleSolvers.petsc_function(:PetscPushErrorHandler), Cint,
                              (Ptr{Cvoid}, Ptr{Cvoid}),
                              VMSAdjoint.IncompressibleSolvers.petsc_function(:PetscReturnErrorHandler), C_NULL)

function march_case(T)
    (; rbfd, case) = figure_case(:unsteady)
    sp = case.simulationp
    timep = TimeParameters(dt=time_params(case).dt, tF=T, time_window=(T / 2, T))
    solverp = SolverParameters(sp.solverp; petsc_options=replace(svms_petsc_options(),
        r"_pc_asm_overlap \d+" => "_pc_asm_overlap $SVMS_OVERLAP"))
    return (; rbfd, case=Airfoil(case.meshp, SimulationParameters(timep, sp.physicalp, solverp, sp.exportp, sp.intialp), case.sprob))
end

function timed(f)
    MPI.Barrier(MPI.COMM_WORLD)
    t = time()
    out = f()
    MPI.Barrier(MPI.COMM_WORLD)
    return out, time() - t
end

function main()
    rundir = joinpath(OUT, "march_n$NP")
    on_main(() -> mkpath(rundir))
    (; rbfd, case) = march_case(TF)
    results = []
    svms_steps = nothing
    cd(rundir) do
        am = AirfoilModel(rbfd, FIGURE_MESH[:ag], case)
        SegregatedVMSSolver.Profiling.reset_profiling!()
        SegregatedVMSSolver.Profiling.enable_profiling!()
        primal, t_svms = timed(() -> solve_svms_primal(am, case, :unsteady; dir=joinpath(rundir, "svms")))
        SegregatedVMSSolver.Profiling.disable_profiling!()
        svms_steps = copy(SegregatedVMSSolver.Profiling.STEP_LOG)
        report("SVMS unsteady primal to t = $TF in $(round(t_svms, digits=1)) s")
        sensitivity = shape_sensitivity(am, SingleBumpRBF(rbfd), case)
        g_ref = nothing
        cands = isnothing(ONLY) ? CANDIDATES : filter(c -> first(c) in ONLY || first(c) in ("asm", "asm_again"), CANDIDATES)
        for (name, opts) in cands
            # PETSc prints each solve's iterations (MAIN's stdout)
            solverp = AdjointSolverParameters(petsc_options=opts * " -adj_ksp_converged_reason", transient_steps=2)
            report("$name ...")
            g, t = try
                timed(() -> with_petsc(solverp) do
                    return_petsc_errors()
                    solve_inc_adj(am, case, [-1.0, 0.0], "adj_$name", :unsteady, primal.uh, primal.ph;
                                  solverp, history=primal.history, sensitivity).gradient
                end)
            catch e
                report("$name FAILED: $(sprint(showerror, e))")
                (fill(NaN, 40), NaN)
            end
            name == "asm" && (g_ref = g)
            err = maximum(abs, g .- g_ref) / maximum(abs, g_ref)
            push!(results, (; name, t, err))
            report("$name: adjoint march $(round(t, digits=1)) s, gradient against asm $err")
        end
    end
    on_main() do
        open(joinpath(OUT, "march_n$NP.csv"), "w") do io
            println(io, "# np = $NP, tF = $TF, dt = $(time_params(case).dt), matrix_freq_update = $(solver_params(case).matrix_freq_update), svms_overlap = $SVMS_OVERLAP")
            println(io, "name,adjoint_s,gradient_error")
            foreach(r -> println(io, join((r.name, r.t, r.err), ",")), results)
        end
        open(joinpath(OUT, "svms_steps_n$NP.csv"), "w") do io
            println(io, "step,t,wall_time,matrix_update,inner_iterations,velocity_krylov,pressure_krylov")
            for s in svms_steps
                println(io, join((s.step, s.t, s.wall_time, s.matrix_update, s.inner_iterations,
                    s.velocity_krylov, s.pressure_krylov), ","))
            end
        end
    end
    return nothing
end

main()
