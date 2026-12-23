# =============================================================================
# SVMS as the primal (phase 4; distributed since phase 5), on the coarse case of
# steady_workflow.jl:
# - SVMS runs on VA's distributed model itself (GivenModel), and its fields are
#   on that model;
# - a steady run: finite fields, SVMS's boundary values are VA's, no PETSc
#   object outlives the run;
# - an unsteady run warm-started from it: the snapshot history the unsteady
#   adjoint reads from SVMS's files (PrimalHistory), from the warm start to tF,
#   and SVMS's time average is the average of that history;
# - the unsteady adjoint on that history: its own θ, the fields and interval of
#   its .vtu files, and their place in its folder.
#
# Run by Pkg.test(), or on its own:
#   julia +1.12.6 --startup-file=no --project=. test/svms_primal.jl
# =============================================================================

using VMSAdjoint
using AirfoilTools
using Gridap
using SegregatedVMSSolver.ParametersDef
using PartitionedArrays: getany, own_values
using Test
import VMSAdjoint.IncompressibleSolvers as IS

ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "examples", "n0012.csv"))...; closing_tol=0)
control_px = collect(LinRange(0.1, 0.9, 4))
rbfd = RBFDesign(RBFGeometry(ControlPoints(control_px, control_px), RBFFunctionLocalSupport(RBF_CP4, 0.25)), ap0)
@isdefined(coarse_mesh) || include("coarse_mesh.jl")   # shared by the test files
meshinfo = coarse_mesh()

coarse_case(timep) = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(timep, PhysicalParameters(Re=1000, u_in=[1.0, 0.0]),
        SolverParameters(θ=1.0, matrix_freq_update=4, petsc_options=svms_petsc_options()),
        ExportParameters(printinitial=false, printmodel=false, vtu_interval=0, name_tags=["airfoil"],
            fieldexport=[["uh", "ph"]]),
        InitialParameters(u0=[1.0, 0.0, 0.0])),   # the free stream, not at rest
    StabilizedProblem(VMS(1)))

"This rank's own free values of the FE function `f` (all of them on one process)."
own(f) = getany(own_values(get_free_dof_values(f)))

"The squared L2 distance between `uh` and `u` on the boundary faces `tag` of `model`: zero where `uh` is `u`."
boundary_error(model, uh, u, tag) = (Γ = BoundaryTriangulation(model; tags=tag); sum(∫((uh - u) ⋅ (uh - u))Measure(Γ, 4)))

cd(mktempdir()) do
    steady = coarse_case(TimeParameters(dt=0.05, tF=0.5))
    am = AirfoilModel(rbfd, steady)
    model = am.problem.model

    solverp = AdjointSolverParameters()
    primal = with_petsc(solverp; stage="the steady SVMS run") do
        p = solve_svms_primal(am, steady, :steady; dir=joinpath(pwd(), "steady"))
        @test petsc_objects_left() == 0   # SVMS destroys what it made
        p
    end

    @testset "steady run" begin
        @test isfile(joinpath(primal.fields_dir, "info.h5"))
        @test isnothing(primal.history)
        # SVMS ran on VA's model: its fields are on it, for the adjoint as they are
        @test get_background_model(get_triangulation(primal.uh)) === model
        @test all(isfinite, own(primal.uh)) && all(isfinite, own(primal.ph))
        # SVMS's boundary values are VA's: u_in on inlet and limits, 0 on the airfoil
        u_in, zero_u = VectorValue(1.0, 0.0), VectorValue(0.0, 0.0)
        @test boundary_error(model, primal.uh, u_in, "inlet") < 1e-24
        @test boundary_error(model, primal.uh, u_in, "limits") < 1e-24
        @test boundary_error(model, primal.uh, zero_u, "airfoil") < 1e-24
        _, CDCL = obj_fun(am, steady, primal.uh, primal.ph, ThickPenalty(active=false), first)
        @test CDCL[1] > 0
    end

    @testset "the case's InitialParameters, as in SVMS: at rest by default" begin
        base = coarse_case(TimeParameters(dt=0.05, tF=0.1, time_window=(0.05, 0.1)))
        sp = base.simulationp
        rest = Airfoil(base.meshp, SimulationParameters(sp.timep, sp.physicalp, sp.solverp, sp.exportp), base.sprob)
        run = with_petsc(solverp; stage="the SVMS run from rest") do
            solve_svms_primal(am, rest, :unsteady; dir=joinpath(pwd(), "rest"))
        end
        u0, p0 = run.history[1]   # the state the unsteady adjoint takes at t0
        @test all(iszero, own(u0)) && all(iszero, own(p0))
    end

    @testset "warm-started unsteady run and its snapshots" begin
        dt = 0.05
        unsteady = coarse_case(TimeParameters(dt=dt, tF=0.3, time_window=(0.1, 0.3)))
        run = with_petsc(solverp; stage="the unsteady SVMS run") do
            solve_svms_primal(am, unsteady, :unsteady; dir=joinpath(pwd(), "unsteady"), warm_start=primal.fields_dir)
        end
        h = run.history
        @test h isa PrimalHistory
        @test length(h) == 7                                   # t = 0, 0.05, ..., 0.3
        u1, p1 = h[1]
        @test own(u1) ≈ own(primal.uh) rtol = 1e-14            # it starts from the steady run's final fields
        @test own(p1) ≈ own(primal.ph) rtol = 1e-14            # and its pressure
        @test own(first(h[end])) != own(u1)
        @test_throws BoundsError h[8]
        # SVMS's average over the window is the average of the history (both ends included: t = 0.1 ... 0.3)
        avg = sum(own(first(h[j])) for j in 3:7) ./ 5
        @test own(run.uh) ≈ avg rtol = 1e-10
        # VA's Picard primal is steady only: solve_primal, which the optimization and FD call, says so
        @test_throws ArgumentError solve_primal(am, unsteady, :unsteady; primal=:picard, dir=pwd())

        @testset "the adjoint's own θ and export" begin
            adjoint(θ, dir; kw...) = own(solve_inc_adj(am, unsteady, [-1.0, 0.0], dir, :unsteady, run.uh, run.ph; history=h,
                solverp=AdjointSolverParameters(; θ, transient_steps=1), exportp=AdjointExportParameters(; kw...)).ϕu)
            vtu_times(dir) = sort([m.captures[1] for m in match.(r"^adjoint_([\d.]+)\.p?vtu$", readdir(joinpath(dir, "vtu"))) if m !== nothing])
            header(file) = String(read(file))
            vtu_text(dir) = join(header(joinpath(root, f)) for (root, _, files) in walkdir(dir) for f in files if endswith(f, "vtu"))

            ψ = adjoint(nothing, "adj_all"; vtu_interval=3)
            @test vtu_times("adj_all") == ["0.0", "0.15", "0.3"]        # tF, then every 3 steps
            @test all(f -> occursin("Name=\"$f\"", vtu_text("adj_all")), ["uh", "ph", "uhadj", "phadj"])
            # the .pvd lists the files relative to itself: the folder can be moved
            pvd = read(joinpath("adj_all", "adjoint.pvd"), String)
            files = [m.captures[1] for m in eachmatch(r"file=\"([^\"]+)\"", pvd)]
            @test length(files) == 3 && all(f -> !isabspath(f) && isfile(joinpath("adj_all", f)), files)

            # the primal's θ is 1: the same adjoint, whatever is written
            @test adjoint(1.0, "adj_none"; vtu_export=String[]) == ψ
            @test !isdir("adj_none")

            # another θ is another adjoint; the interval is the primal's (0: only tF)
            ψ_cn = adjoint(0.5, "adj_only"; vtu_export=["uhadj"])
            @test all(isfinite, ψ_cn) && ψ_cn != ψ
            @test vtu_times("adj_only") == ["0.3"]
            text = vtu_text("adj_only")
            @test occursin("Name=\"uhadj\"", text) && !occursin("Name=\"uh\"", text) && !occursin("Name=\"phadj\"", text)
        end
    end
end
