# =============================================================================
# VMSAdjoint on several MPI processes (phase 5): the checks of INTEGRATION.md,
# "Verification" 2, 3 and 5, and the unsteady adjoint, on the coarse case of
# the tests. Run it on one process, then on several, with the same --out:
#
#   julia +1.12.6 --startup-file=no --project=. test/mpi/run_mpi_checks.jl [--np=2] [--out=DIR]
#
# which launches, with MPI.jl's mpiexec,
#
#   mpiexec -n 1 julia +1.12.6 --startup-file=no --project=. test/mpi/mpi_checks.jl --out=DIR
#   mpiexec -n 2 julia +1.12.6 --startup-file=no --project=. test/mpi/mpi_checks.jl --out=DIR
#
# Each run writes DIR/results_n<N>.h5 (on MAIN, plain arrays); a run on N > 1
# compares itself with DIR/results_n1.h5. The first run meshes the baseline
# once, into DIR/baseline.msh, and every run reuses it: Gmsh's meshes are not
# deterministic.
#
# What a run computes, on the baseline mesh:
# - the mesh motion to a design (Verification 3): the coordinates of every
#   cell's nodes, in the order of the global cell ids;
# - the steady gradient with VA's Picard primal (Verification 2): the adjoint
#   solved by `:cpu` (UMFPACK on the matrix gathered on MAIN: exact) and by
#   `:petsc` (GMRES, additive Schwarz with LU blocks: iterative);
# - SVMS's steady primal, and the unsteady adjoint on SVMS's unsteady primal
#   warm-started from it, with its gradient accumulated over the window;
# - the separate jobs against one design in this process (Verification 5),
#   checked within the run: the same number of processes, the same result.
# =============================================================================

using VMSAdjoint
using AirfoilTools
using Gridap
using SegregatedVMSSolver.ParametersDef
using GridapDistributed: local_views, get_cell_gids
using PartitionedArrays: getany, partition, own_to_local, own_to_global
using HDF5: h5open
using MPI
using Test
import VMSAdjoint.IteratorTools as IT

cli_option(name, default) = (a = filter(startswith("--$name="), ARGS); isempty(a) ? default : split(last(a), "="; limit=2)[2])

const NP = num_ranks()
const OUT = bcast_main(abspath(cli_option("out", joinpath(pwd(), "mpi_checks"))))

ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "..", "examples", "n0012.csv"))...; closing_tol=0)
control_px = collect(LinRange(0.1, 0.9, 4))
rbfd = RBFDesign(RBFGeometry(ControlPoints(control_px, control_px), RBFFunctionLocalSupport(RBF_CP4, 0.25)), ap0)
meshinfo = AirfoilMesh(DomainInfo(dimension=2, AoA=2.5, C=8.0, L=8.0, elements=:tri),
    DomainMeshDivisions(inlet=DomainDivision(12, 1.0), vertical=DomainDivision(20, 1.15),
        shear=DomainDivision(12, 1.1), airfoil_top=DomainDivision(30, 1.0),
        airfoil_bottom=DomainDivision(18, 1.0)),
    BoundaryLayer(H_levels=0.35, N_levels=25, G=1.15))

coarse_case(timep) = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(timep, PhysicalParameters(Re=1000, u_in=[1.0, 0.0]),
        SolverParameters(θ=1.0, matrix_freq_update=4, petsc_options=svms_petsc_options()),
        ExportParameters(printinitial=false, printmodel=false, vtu_interval=0, name_tags=["airfoil"],
            fieldexport=[["uh", "ph"]])),
    StabilizedProblem(VMS(1)))

J(CDCL) = 8 * CDCL[1]^2 + (CDCL[2] - 1.0)^2
w = design_parameters(rbfd) .+ 0.003 .* perturbation_steps(rbfd, 1.0)   # a design 0.003 thicker on each side
relerr(a, b) = maximum(abs, a .- b) / maximum(abs, b)

"Collective. The coordinates of the nodes of every cell of the distributed `model`, cell by cell in the order of the global cell ids (2 × 3·cells, on MAIN; `nothing` elsewhere)."
function cell_coordinates(model)
    own = getany(map(local_views(model), partition(get_cell_gids(model))) do m, ids
        X = Gridap.Geometry.get_cell_coordinates(Gridap.Geometry.get_grid(m))
        (collect(own_to_global(ids)), [collect(X[c]) for c in own_to_local(ids)])
    end)
    gathered = MPI.gather(own, MPI.COMM_WORLD; root=0)
    i_am_main_rank() || return nothing
    gids, coords = reduce(vcat, first.(gathered)), reduce(vcat, last.(gathered))
    x = reduce(vcat, coords[sortperm(gids)])
    return [x[k][i] for i in 1:2, k in eachindex(x)]
end

function run_checks()
    rundir = joinpath(OUT, "run_n$NP")
    on_main(() -> mkpath(rundir))
    msh = joinpath(OUT, "baseline.msh")
    results = Dict{String,Any}()
    # A collective call in a log message: every rank evaluates it, so the collectives after it
    # stay matched (until 2026-12-19 only MAIN did, and the next collective failed or hung)
    @info_main "mpi_checks on $(global_sum(1)) processes"
    cd(rundir) do
        on_main() do
            isfile(msh) || cp(mesh_airfoil(rbfd, meshinfo; name="baseline"), msh)
        end
        steady = coarse_case(TimeParameters(dt=0.05, tF=0.5))
        am = AirfoilModel(rbfd, msh, steady)
        solverp_cpu = AdjointSolverParameters()
        solverp_petsc = AdjointSolverParameters(linear_backend=:petsc)

        # Verification 3: the mesh motion
        t = @elapsed model1 = with_petsc(solverp_cpu; stage="the mesh motion") do
            first(deform_airfoil_mesh(am, airfoil_points(with_design_parameters(rbfd, w)), steady))
        end
        @info_main "mesh motion on $NP processes: $(round(t, digits=1)) s"
        results["mesh_coordinates"] = cell_coordinates(model1)
        results["mesh_fingerprint"] = IT.mesh_fingerprint(am.problem.model, model1)

        # Verification 2: the steady gradient, Picard primal
        t = @elapsed begin
            primal = solve_inc_primal(am, steady, :steady; solverp=solverp_cpu)
            _, CDCL = obj_fun(am, steady, primal.uh, primal.ph, ThickPenalty(active=false), J)
            adj_bc = -dJobj_fun(J, CDCL)
            ϕ_cpu = solve_inc_adj(am, steady, adj_bc, :steady, primal.uh, primal.ph; solverp=solverp_cpu).ϕu
            grad_cpu = compute_gradient(am, rbfd, steady, primal.uh, ϕ_cpu)
            grad_petsc = with_petsc(solverp_petsc; stage="the PETSc adjoint") do
                ϕ = solve_inc_adj(am, steady, adj_bc, :steady, primal.uh, primal.ph; solverp=solverp_petsc).ϕu
                compute_gradient(am, rbfd, steady, primal.uh, ϕ)
            end
        end
        @info_main "steady Picard gradient on $NP processes: $(round(t, digits=1)) s; :petsc against :cpu " *
                   "$(relerr(grad_petsc, grad_cpu)) (relative)"
        results["picard_CDCL"], results["picard_grad_cpu"], results["picard_grad_petsc"] = CDCL, grad_cpu, grad_petsc

        # SVMS's steady primal, then the unsteady adjoint on SVMS's unsteady primal
        t = @elapsed begin
            svms = with_petsc(solverp_cpu; stage="the steady SVMS primal") do
                solve_svms_primal(am, steady, :steady; dir=joinpath(rundir, "svms_steady"))
            end
            _, CDCL_svms = obj_fun(am, steady, svms.uh, svms.ph, ThickPenalty(active=false), J)
        end
        @info_main "steady SVMS primal on $NP processes: $(round(t, digits=1)) s"
        results["svms_CDCL"] = CDCL_svms

        unsteady = coarse_case(TimeParameters(dt=0.05, tF=0.4, time_window=(0.1, 0.4)))
        solverp_u = AdjointSolverParameters(transient_steps=2)
        t = @elapsed begin
            p = with_petsc(solverp_u; stage="the unsteady SVMS primal") do
                solve_svms_primal(am, unsteady, :unsteady; dir=joinpath(rundir, "svms_unsteady"),
                                  warm_start=svms.fields_dir)
            end
            _, CDCL_u = obj_fun(am, unsteady, p.uh, p.ph, ThickPenalty(active=false), J)
            adj = solve_inc_adj(am, unsteady, -dJobj_fun(J, CDCL_u), :unsteady, p.uh, p.ph; solverp=solverp_u,
                                history=p.history, sensitivity=shape_sensitivity(am, rbfd, unsteady))
        end
        @info_main "unsteady primal and adjoint on $NP processes: $(round(t, digits=1)) s"
        results["unsteady_CDCL"], results["unsteady_grad"] = CDCL_u, adj.gradient

        # Verification 5: the separate jobs give the gradient of one design in this process
        adjp = AdjointProblem(rbfd, steady, AdjSolver(), (:steady, :steady), J)
        cache = IT.SharedCache(0, nothing, adjp, AirfoilModel(rbfd, msh, steady))
        grad = zeros(length(w))
        fval = IT.f_and_∇f(copy(w), grad, cache)
        primal_job(adjp, w, msh; dir=joinpath(rundir, "job"))
        sol = adjoint_job(adjp, joinpath(rundir, "job"))
        @testset "separate jobs on $NP processes" begin
            @test sol.fitnessval ≈ fval rtol = 1e-10
            @test relerr(sol.fgrad, grad) < 1e-10
        end
        results["design_J"], results["design_grad"] = fval, grad
    end
    on_main() do
        h5open(joinpath(OUT, "results_n$NP.h5"), "w") do f
            for (k, v) in results
                f[k] = v
            end
        end
    end
    return results
end

results = run_checks()

# A run on several processes against the run on one
reference = joinpath(OUT, "results_n1.h5")
if NP > 1
    ref = on_main(() -> isfile(reference) ? h5open(f -> Dict(k => read(f[k]) for k in keys(f)), reference) : nothing)
    if ref === nothing
        @warn_main "no $reference: run on one process first, with the same --out"
    else
        compare(k) = relerr(results[k], ref[k])
        report = join(("  $k: $(compare(k))" for k in sort(collect(keys(ref)))
                       if k ∉ ("mesh_coordinates", "mesh_fingerprint")), "\n")
        dx = on_main(() -> maximum(abs, results["mesh_coordinates"] .- ref["mesh_coordinates"]))
        fp, fp1 = results["mesh_fingerprint"], ref["mesh_fingerprint"]
        dfp = maximum(abs, fp .- fp1) / max(fp[1], fp1[1])
        @info_main "$NP processes against one (relative, largest component):\n" * report *
                   "\n  mesh_coordinates: $dx (absolute, largest)" *
                   "\n  mesh_fingerprint: $dfp (relative to its scale; tolerance $(IT.MESH_FINGERPRINT_RTOL))"
        @testset "$NP processes against one" begin
            @test dx < 1e-12                                                   # Verification 3
            @test IT.fingerprints_match(fp, fp1)   # what the separate jobs check, here across process counts
            # Verification 2. Exact solves (UMFPACK on the gathered matrix), but another
            # DOF numbering on another number of parts: other pivots, a round-off of the
            # order of the conditioning, carried through the Picard sweeps (CL 1.3e-9, 2026-12-19)
            @test compare("picard_CDCL") < 1e-7
            @test compare("picard_grad_cpu") < 1e-7
            # The iterative adjoint solve (rtol 1e-12; on one process ASM + LU is direct):
            # 3.0e-8 on two processes, 2.6e-8 on four (2026-12-19)
            @test compare("picard_grad_petsc") < 1e-6
            # Everything on SVMS's primal: its solves are iterative on several processes
            # (rtol 1e-10, svms_petsc_options), up to 1.4e-6 on four (2026-12-19). The
            # bound is the acceptance test's reproduction tolerance (rtol 1e-5)
            @test compare("svms_CDCL") < 1e-5
            @test compare("unsteady_CDCL") < 1e-5
            @test compare("unsteady_grad") < 1e-5
            @test compare("design_J") < 1e-5 && compare("design_grad") < 1e-5  # Verification 5 across processes
        end
    end
end
