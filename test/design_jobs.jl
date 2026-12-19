# =============================================================================
# The separate-job mode (phase 4, Verification 5): SVMS's primal and VA's
# adjoint as two jobs that share only files give the gradient of one design of
# the optimization, run in one process (f_and_∇f). On the coarse case of
# svms_primal.jl, for a design that deforms the baseline mesh:
# - steady: primal_job, then adjoint_job, against f_and_∇f;
# - the per-design summaries of both, with Cp and Cf from SVMS's surface
#   export, and two iterations of the loop against results/history.csv;
# - unsteady, warm-started from the steady job: the snapshot history read back
#   (only with VMSADJOINT_FULL_TESTS=1: about 3 more minutes locally; owner, 2026-12-19);
# - the adjoint job refuses another problem, case, primal or baseline mesh.
#
# The two jobs run here in one process, each in its own PETSc session, with
# nothing in common but the problem and the folder. Run by Pkg.test(), or on
# its own:
#   julia +1.12.6 --startup-file=no --project=. test/design_jobs.jl
#   VMSADJOINT_FULL_TESTS=1 julia +1.12.6 --startup-file=no --project=. test/design_jobs.jl
# =============================================================================

using VMSAdjoint
using AirfoilTools
using Gridap
using SegregatedVMSSolver.ParametersDef
using Test
import VMSAdjoint.IteratorTools as IT

ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "examples", "n0012.csv"))...; closing_tol=0)
control_px = collect(LinRange(0.1, 0.9, 4))
rbf_geometry(radius) = RBFGeometry(ControlPoints(control_px, control_px), RBFFunctionLocalSupport(RBF_CP4, radius))
rbfd = RBFDesign(rbf_geometry(0.25), ap0)
meshinfo = AirfoilMesh(DomainInfo(dimension=2, AoA=2.5, C=8.0, L=8.0, elements=:tri),
    DomainMeshDivisions(inlet=DomainDivision(12, 1.0), vertical=DomainDivision(20, 1.15),
        shear=DomainDivision(12, 1.1), airfoil_top=DomainDivision(30, 1.0),
        airfoil_bottom=DomainDivision(18, 1.0)),
    BoundaryLayer(H_levels=0.35, N_levels=25, G=1.15))

coarse_case(timep; Re=1000) = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(timep, PhysicalParameters(Re=Re, u_in=[1.0, 0.0]),
        SolverParameters(θ=1.0, matrix_freq_update=4, petsc_options=svms_petsc_options()),
        ExportParameters(printinitial=false, printmodel=false, vtu_interval=0, name_tags=["airfoil"],
            fieldexport=[["uh", "ph"]])),
    StabilizedProblem(VMS(1)))

J(CDCL) = 8 * CDCL[1]^2 + (CDCL[2] - 1.0)^2
# a design 0.003 thicker on each side: the baseline mesh deforms to it
w = design_parameters(rbfd) .+ 0.003 .* perturbation_steps(rbfd, 1.0)
relerr(a, b) = maximum(abs, a .- b) / maximum(abs, b)

const FULL_TESTS = get(ENV, "VMSADJOINT_FULL_TESTS", "0") == "1"

# One design of the optimization, in this process: its J and gradient, and the
# loop's cache, for the next iteration
function in_process(adjp, msh; warm=nothing)
    cache = IT.SharedCache(0, warm, adjp, AirfoilModel(rbfd, msh, adjp.vbcase))
    grad = zeros(length(w))
    fval = IT.f_and_∇f(copy(w), grad, cache)
    return fval, grad, cache
end

cd(mktempdir()) do
    msh = mesh_airfoil(rbfd, meshinfo; name="baseline")   # meshed once: every run deforms this file
    steady = coarse_case(TimeParameters(dt=0.05, tF=0.5))
    adjp = AdjointProblem(rbfd, steady, AdjSolver(), (:steady, :steady), J)

    fval, grad, cache = in_process(adjp, msh)
    job = primal_job(adjp, w, msh; dir="job")

    @testset "design.h5" begin
        rec = read_design_file(job.design_file)
        @test rec.w == w && rec.iter == 1 && rec.primal_mode === :steady
        @test rec.baseline_mesh == abspath(msh) && rec.warm_start == ""
        @test rec.baseline_airfoil == airfoil_points(rbfd)
        @test rec.airfoil == airfoil_points(with_design_parameters(rbfd, w)) != rec.baseline_airfoil
        @test haskey(rec.versions, "version_SegregatedVMSSolver")
        @test rec.nparts == num_ranks()
        # format 3: the fingerprint of the mesh motion, not a hash of the mesh
        @test length(rec.mesh_fingerprint) == IT.MESH_FINGERPRINT_SUMS + 1 && rec.mesh_fingerprint[1] > 0
        @test isfile(joinpath(job.fields_dir, "info.h5"))
    end

    @testset "mesh fingerprint" begin
        fp = read_design_file(job.design_file).mesh_fingerprint
        # recomputed: within round-off; another design, 1e-6 away in one weight: far outside
        fp_again, fp_other = with_petsc(adjp.solver.solverp) do
            w_other = copy(w)
            w_other[1] += 1e-6
            (IT.job_design_model(adjp, w, 1, msh, airfoil_points(rbfd))[3],
             IT.job_design_model(adjp, w_other, 1, msh, airfoil_points(rbfd))[3])
        end
        scale(a, b) = maximum(abs, a .- b) / max(a[1], b[1])
        @info "mesh fingerprint, relative to its scale: recomputed $(scale(fp_again, fp)), another design " *
              "$(scale(fp_other, fp)) (tolerance $(IT.MESH_FINGERPRINT_RTOL))"
        @test IT.fingerprints_match(fp_again, fp)
        @test !IT.fingerprints_match(fp_other, fp)
        @test IT.fingerprints_match(zeros(3), zeros(3)) && !IT.fingerprints_match(zeros(length(fp)), fp)
        @test IT.fingerprint_weight(7, 2, 1, 3) == IT.fingerprint_weight(7, 2, 1, 3) != IT.fingerprint_weight(7, 2, 1, 4)
        @test all(k -> -1 <= IT.fingerprint_weight(k, 1, 1, 1) < 1, 1:1000)
    end

    @testset "steady: the two jobs give the in-process gradient" begin
        sol = adjoint_job(adjp, "job")
        @info "separate jobs against one process, steady: J $(abs(sol.fitnessval - fval) / abs(fval)), " *
              "gradient $(relerr(sol.fgrad, grad)) (relative)"
        @test sol.iter == 1 && sol.βv == w
        @test sol.fitnessval ≈ fval rtol = 1e-10
        @test relerr(sol.fgrad, grad) < 1e-10
        @test all(isfinite, sol.fgrad) && maximum(abs, sol.fgrad) > 0
    end

    @testset "the summaries of the loop and of the adjoint job" begin
        r = load_design("results", 1)
        @test r.iter == 1 && r.design.w == w && r.case.primal_solver == "svms"
        @test r.objective.J == fval && r.gradient.total == grad
        @test r.gradient.total == r.gradient.adjoint .+ r.gradient.penalty
        @test summary_airfoil(r) == airfoil_points(with_design_parameters(rbfd, w))
        # Cp and Cf from SVMS's surface export, sides from the mesh tags, at the
        # last step (the steady case has no averaging window)
        s = r.surface
        @test s.nsteps == 1 && s.window == [0.5, 0.5]
        @test length(s.cp_top) > 20 && length(s.cp_bottom) > 10
        @test abs(s.xc_top[1]) < 1e-12 && abs(s.xc_bottom[1]) < 1e-12   # the leading edge, on both sides
        @test s.cp_top[1] == s.cp_bottom[1]
        @test 0.99 < s.xc_top[end] ≤ 1.0 + 1e-9 && 0.99 < s.xc_bottom[end] ≤ 1.0 + 1e-9
        @test issorted(round.(s.xc_top; digits=9)) && issorted(round.(s.xc_bottom; digits=9))
        @test all(isfinite, s.cf_top) && all(isfinite, s.cf_bottom)
        # SVMS's force integral on its export against VA's objective on the same fields
        @info "summary, surface against objective: CD $(abs(s.CD / r.objective.CD - 1)), CL $(abs(s.CL / r.objective.CL - 1)) (relative)"
        @test s.CD ≈ r.objective.CD rtol = 1e-6
        @test s.CL ≈ r.objective.CL rtol = 1e-6
        # the adjoint job's summary is the loop's: the same design, primal and gradient
        rj = load_design(joinpath("job", "summary.jld2"))
        @test rj.objective.J == r.objective.J && rj.gradient.total == r.gradient.total
        @test rj.surface.cp_top == s.cp_top && rj.surface.cf_bottom == s.cf_bottom
    end

    @testset "two iterations of the loop: summaries and history.csv" begin
        w2 = w .+ 0.002 .* perturbation_steps(rbfd, 1.0)
        grad2 = zeros(length(w))
        fval2 = IT.f_and_∇f(copy(w2), grad2, cache)   # iteration 2, warm-started from iteration 1's fields
        rs = load_designs("results")
        @test [r.iter for r in rs] == [1, 2] && rs[2].design.w == w2
        rows = split.(readlines(joinpath("results", "history.csv"))[2:end], ",")
        N = length(w)
        @test parse.(Float64, getindex.(rows, 2)) == [r.objective.J for r in rs] == [fval, fval2]
        @test [parse.(Float64, row[5+N:4+2N]) for row in rows] == [r.gradient.total for r in rs] == [grad, grad2]
    end

    FULL_TESTS || @info "design_jobs.jl: the unsteady separate jobs are skipped (VMSADJOINT_FULL_TESTS=1 runs them)"
    FULL_TESTS && @testset "unsteady, warm-started: the history read back" begin
        unsteady = coarse_case(TimeParameters(dt=0.05, tF=0.4, time_window=(0.1, 0.4)))
        adjpu = AdjointProblem(rbfd, unsteady, AdjSolver(solverp=AdjointSolverParameters(transient_steps=2)),
            (:unsteady, :unsteady), J)
        fvalu, gradu = in_process(adjpu, msh; warm=job.fields_dir)
        jobu = primal_job(adjpu, w, msh; dir="job_u", warm_start=job.fields_dir)
        @test read_design_file(jobu.design_file).warm_start == abspath(job.fields_dir)
        solu = adjoint_job(adjpu, "job_u")
        @info "separate jobs against one process, unsteady: J $(abs(solu.fitnessval - fvalu) / abs(fvalu)), " *
              "gradient $(relerr(solu.fgrad, gradu)) (relative)"
        @test solu.fitnessval ≈ fvalu rtol = 1e-10
        @test relerr(solu.fgrad, gradu) < 1e-10
        @test solu.fgrad != grad   # another adjoint than the steady one
        @test_throws ErrorException adjoint_job(adjp, "job_u")    # a steady problem on an unsteady primal
        # the summary averages Cp, Cf and the forces over the window, t = 0.1, 0.15, ..., 0.4:
        # the average of the forces is the force of the averaged fields (it is linear in them)
        su = load_design(joinpath("job_u", "summary.jld2"))
        @test su.surface.nsteps == 7 && su.surface.window ≈ [0.1, 0.4]
        @test su.case.time_window == [0.1, 0.4] && su.case.adjoint_mode == "unsteady"
        @test su.surface.CD ≈ su.objective.CD rtol = 1e-6
        @test su.surface.CL ≈ su.objective.CL rtol = 1e-6
    end

    @testset "the adjoint job refuses what does not match" begin
        # another design: the same w gives another airfoil
        other = AdjointProblem(RBFDesign(rbf_geometry(0.3), ap0), steady, AdjSolver(), (:steady, :steady), J)
        @test_throws ErrorException adjoint_job(other, "job")
        # another case: SVMS's fields are of Re = 1000
        @test_throws ErrorException adjoint_job(AdjointProblem(rbfd, coarse_case(steady.simulationp.timep; Re=2000),
            AdjSolver(), (:steady, :steady), J), "job")
        # VA's Picard primal writes no field files
        picard = AdjointProblem(rbfd, steady, AdjSolver(primal=:picard), (:steady, :steady), J)
        @test_throws ArgumentError primal_job(picard, w, msh; dir="job_picard")
        @test_throws ArgumentError adjoint_job(picard, "job")
        # no primal job in the folder
        @test_throws ErrorException adjoint_job(adjp, "nothing_here")
        # the baseline mesh changed since the primal job (last: msh is not used after this)
        open(msh, "a") do io
            println(io, "// edited")
        end
        @test_throws ErrorException adjoint_job(adjp, "job")
    end
end
