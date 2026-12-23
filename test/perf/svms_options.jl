# =============================================================================
# SVMS's primal with other PETSc options (phase 6): the figure case's mesh, the
# steady mode's time march from the free stream to tF (dt 0.05), on N processes:
#
#   mpiexec -n N julia +1.12.6 --startup-file=no --project=. test/perf/svms_options.jl [--out=DIR] [--tF=1.0] [--only=a,b]
#
# Each option set (OPTION_SETS) runs SVMS in a PETSc session of its own, with
# SVMS's profiling on: the time per step (from step 5: compiled, past the start),
# the inner iterations and the Krylov iterations of the velocity and pressure
# solves, and the final velocity against the first set's. VA chooses these options
# (`svms_petsc_options()`), so changing them needs no change in SVMS.
#
# Writes DIR/svms_options_n<N>.csv on MAIN.
# =============================================================================

using VMSAdjoint
using AirfoilTools
using Gridap
using MPI
using PartitionedArrays: getany, own_values
using SegregatedVMSSolver.ParametersDef
import SegregatedVMSSolver

include(joinpath(@__DIR__, "..", "reference", "figure_case.jl"))

cli_option(name, default) = (a = filter(startswith("--$name="), ARGS); isempty(a) ? default : split(last(a), "="; limit=2)[2])

const NP = num_ranks()
const OUT = bcast_main(abspath(cli_option("out", joinpath(pwd(), "svms_options"))))
const TF = parse(Float64, cli_option("tF", "1.0"))
const ONLY = let o = cli_option("only", "")
    isempty(o) ? nothing : split(o, ",")
end
const T_START = time()
report(msg) = i_am_main_rank() && (println(stdout, "[$(round(time() - T_START, digits=1)) s] ", msg); flush(stdout))

# GMRES to rtol 1e-10 for both fields, as svms_petsc_options(); the preconditioners vary
gmres(f) = "-$(f)_ksp_type gmres -$(f)_ksp_rtol 1e-10 -$(f)_ksp_atol 0.0 "
asm(f, overlap) = gmres(f) * "-$(f)_pc_type asm -$(f)_pc_asm_overlap $overlap -$(f)_sub_pc_type lu "
gamg(f) = gmres(f) * "-$(f)_pc_type gamg "

const OPTION_SETS = [
    "base" => svms_petsc_options(),            # ASM(1) + LU for both: phase 5's choice
    "v1pg" => asm("vel", 1) * gamg("pres"),
    "v2pg" => asm("vel", 2) * gamg("pres"),
    "v3pg" => asm("vel", 3) * gamg("pres"),
    "v2p2" => asm("vel", 2) * asm("pres", 2),
    "v3p3" => asm("vel", 3) * asm("pres", 3),
    "v4p4" => asm("vel", 4) * asm("pres", 4),
    "v4p6" => asm("vel", 4) * asm("pres", 6),
    "v6p6" => asm("vel", 6) * asm("pres", 6),
    "v8p8" => asm("vel", 8) * asm("pres", 8),
]

function steady_case(T)
    (; rbfd, case) = figure_case(:steady)
    sp = case.simulationp
    timep = TimeParameters(dt=time_params(case).dt, tF=T)
    return (; rbfd, case=Airfoil(case.meshp, SimulationParameters(timep, sp.physicalp, sp.solverp, sp.exportp, sp.intialp), case.sprob))
end

with_options(case, opts) = Airfoil(case.meshp, SimulationParameters(case.simulationp.timep, case.simulationp.physicalp,
    SolverParameters(case.simulationp.solverp; petsc_options=opts), case.simulationp.exportp,
    case.simulationp.intialp), case.sprob)

function timed(f)
    MPI.Barrier(MPI.COMM_WORLD)
    t = time()
    out = f()
    MPI.Barrier(MPI.COMM_WORLD)
    return out, time() - t
end

own_max(f, a, b) = global_max(getany(map((u, v) -> maximum(f.(u, v); init=0.0), own_values(a), own_values(b))))
relerr(x, x_ref) = own_max((u, v) -> abs(u - v), x, x_ref) / own_max((u, _) -> abs(u), x_ref, x_ref)

function main()
    rundir = joinpath(OUT, "svms_options_n$NP")
    on_main(() -> mkpath(rundir))
    (; rbfd, case) = steady_case(TF)
    am = AirfoilModel(rbfd, FIGURE_MESH[:ag], case)
    sets = isnothing(ONLY) ? OPTION_SETS : filter(s -> first(s) in ONLY, OPTION_SETS)
    rows = []
    u_first = nothing
    for (name, opts) in sets
        report("$name: $opts")
        SegregatedVMSSolver.Profiling.reset_profiling!()
        SegregatedVMSSolver.Profiling.enable_profiling!()
        primal, t = try
            timed(() -> solve_svms_primal(am, with_options(case, opts), :steady; dir=joinpath(rundir, name)))
        catch e
            report("$name FAILED: $(sprint(showerror, e))")
            (nothing, NaN)
        end
        SegregatedVMSSolver.Profiling.disable_profiling!()
        steps = filter(s -> s.step >= 5, copy(SegregatedVMSSolver.Profiling.STEP_LOG))
        isnothing(primal) && continue
        u = get_free_dof_values(primal.uh)
        isnothing(u_first) && (u_first = copy(u))
        err = relerr(u, u_first)
        mean(f, v) = sum(f, v) / max(length(v), 1)
        upd = filter(s -> s.matrix_update, steps)
        rest = filter(s -> !s.matrix_update, steps)
        row = (; name, total=t, per_step=mean(s -> s.wall_time, steps), update_step=mean(s -> s.wall_time, upd),
               other_step=mean(s -> s.wall_time, rest), inner=mean(s -> s.inner_iterations, steps),
               vel_krylov=mean(s -> s.velocity_krylov / s.inner_iterations, steps),
               pres_krylov=mean(s -> s.pressure_krylov / s.inner_iterations, steps), u_error=err)
        push!(rows, row)
        report("$name: $(round(t, digits=1)) s; from step 5: $(round(row.per_step, digits=2)) s/step " *
               "(matrix update $(round(row.update_step, digits=2)) s, others $(round(row.other_step, digits=2)) s), " *
               "$(round(row.inner, digits=1)) inner iterations, Krylov per solve: velocity " *
               "$(round(row.vel_krylov, digits=1)), pressure $(round(row.pres_krylov, digits=1)); " *
               "velocity against $(first(first(sets))): $err")
    end
    on_main() do
        open(joinpath(OUT, "svms_options_n$NP.csv"), "w") do io
            println(io, "# np = $NP, tF = $TF; times per step from step 5")
            println(io, "name,total_s,step_s,update_step_s,other_step_s,inner_iterations,velocity_krylov_per_solve," *
                        "pressure_krylov_per_solve,velocity_error")
            foreach(r -> println(io, join(values(r), ",")), rows)
        end
    end
    return nothing
end

main()
