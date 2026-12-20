using VMSAdjoint
using AirfoilTools
using Gridap
using Gridap.Algebra
using Test

using GridapSolvers
import GridapPETSc
using VMSAdjoint.IncompressibleSolvers: ConstantInTime,
    boundary_vector, set_free_values!,
    linear_solver, SolverContext, schur_biform
using VMSAdjoint.IncompressibleSolvers: picard_stalled, picard_status

@testset "VMSAdjoint.jl" begin

    @testset "ConstantInTime" begin
        f = ConstantInTime(VectorValue(1.0, 2.0))
        @test f(VectorValue(0.3, 0.4), 12.5) == VectorValue(1.0, 2.0)
        @test f(12.5)(VectorValue(0.3, 0.4)) == VectorValue(1.0, 2.0)
    end

    @testset "logging on MAIN" begin
        # every rank evaluates the message and the values (a collective call in them stays
        # matched across the ranks: test/mpi/mpi_checks.jl); MAIN logs them
        n = Ref(0)
        count!() = (n[] += 1; n[])
        @test_logs (:info, "evaluated 1") @info_main "evaluated $(count!())"
        @test n[] == 1
        lb, ub = [0.0], [1.0]
        logger = Test.TestLogger()
        Base.with_logger(logger) do
            @warn_main "bounds" lb x = 2 * ub[1]
        end
        r = only(logger.logs)
        @test r.level == Base.CoreLogging.Warn && r.message == "bounds"
        @test r.kwargs[:lb] == [0.0] && r.kwargs[:x] == 2.0   # the keys of the plain macro
        @test_throws Exception macroexpand(@__MODULE__, :(@info_main "message" f(1)))   # neither key = value nor a variable
    end

    @testset "Dirichlet helpers" begin
        # 2-component adjoint BC zero-padded to the spanwise direction
        @test boundary_vector([1.5, -2.0], 2) == VectorValue(1.5, -2.0)
        @test boundary_vector([1.5, -2.0], 3) == VectorValue(1.5, -2.0, 0.0)
    end

    @testset "set_free_values!" begin
        model = CartesianDiscreteModel((0, 1, 0, 1), (2, 2))
        V = FESpace(model, ReferenceFE(lagrangian, Float64, 1))
        g = interpolate(x -> x[1], V)
        f = interpolate(0.0, V)
        @test set_free_values!(f, g, "f") && get_free_dof_values(f) == get_free_dof_values(g)
        f = interpolate(0.0, V)   # from the free values alone, as the optimization cache keeps them
        @test set_free_values!(f, copy(get_free_dof_values(g)), "f") && get_free_dof_values(f) == get_free_dof_values(g)
        @test !set_free_values!(f, nothing, "f")
        @test !(@test_logs (:warn,) set_free_values!(f, zeros(3), "f"))   # DOF count changed
    end

    @testset "linear solver backends" begin
        @test linear_solver(:cpu) isa LUSolver
        @test_throws ArgumentError linear_solver(:gpu)   # the cuDSS backend was removed
        @test AdjointSolverParameters().linear_backend === :cpu
        @test AdjointSolverParameters(linear_backend=:petsc).linear_backend === :petsc
        @test AdjointSolverParameters(linear_backend=:block).linear_backend === :block
        @test_throws ArgumentError AdjointSolverParameters(linear_backend=:apu)
        @test AdjSolver(solverp=AdjointSolverParameters(linear_backend=:block)).solverp.linear_backend === :block

        # :block needs the pressure spaces; asking for it without them must say so
        @test_throws ErrorException linear_solver(:block)

        model = CartesianDiscreteModel((0, 1, 0, 1), (2, 2))
        Q = TestFESpace(model, ReferenceFE(lagrangian, Float64, 1);
            conformity=:H1, dirichlet_tags="boundary")
        P = TrialFESpace(Q, 0.0)
        dΩ = Measure(Triangulation(model), 2)
        ctx = SolverContext(P=P, Q=Q, dΩ=dΩ, ν=0.01, τ=0.05)
        @test linear_solver(:block, ctx) isa GridapSolvers.LinearSolvers.FGMRESSolver

        # the Schur approximation interpolates between the two limits:
        # τ = θ·dt weights the pressure Laplacian, 1/ν the pressure mass
        s_transient = schur_biform(ctx)
        s_steady = schur_biform(SolverContext(P=P, Q=Q, dΩ=dΩ, ν=0.01, τ=Inf))
        p = interpolate(x -> x[1], P)
        # steady drops the Laplacian term entirely (no mass matrix in the operator)
        @test sum(s_steady(p, p)) < sum(s_transient(p, p))
        @test isfinite(sum(s_steady(p, p)))
    end

    @testset "PETSc backend reads the adj_ options" begin
        # GMRES with additive Schwarz and LU blocks, to rtol 1e-12, only if the
        # adj_ prefix is applied; PETSc's default (GMRES, ILU, rtol 1e-5) would
        # not match the LU solution to ≈
        model = CartesianDiscreteModel((0, 1, 0, 1), (4, 4))
        V = TestFESpace(model, ReferenceFE(lagrangian, Float64, 1); dirichlet_tags="boundary")
        U = TrialFESpace(V, 0.0)
        dΩ = Measure(Triangulation(model), 2)
        op = AffineFEOperator((u, v) -> ∫(∇(u) ⋅ ∇(v))dΩ, v -> ∫(v)dΩ, U, V)
        x_lu = copy(get_free_dof_values(solve(LinearFESolver(LUSolver()), op)))
        with_petsc(AdjointSolverParameters(linear_backend=:petsc)) do
            x = get_free_dof_values(solve(LinearFESolver(linear_solver(:petsc)), op))
            @test x ≈ x_lu
        end
    end

    @testset "adjoint solver settings" begin
        sp = AdjointSolverParameters()
        @test sp.matrix_freq_update == 4 && sp.transient_steps == 10
        @test all(startswith("-adj_"), filter(startswith("-"), split(sp.petsc_options)))
        @test all(startswith("-mesh_"), filter(startswith("-"), split(sp.mesh_petsc_options)))
        # no parallel direct solver (owner, 2026-12-19): Krylov methods with local LU blocks or multigrid
        @test !occursin("mumps", sp.petsc_options * sp.mesh_petsc_options)
        @test_throws ArgumentError AdjointSolverParameters(petsc_options="-ksp_type cg")         # VA's prefix only
        @test_throws ArgumentError AdjointSolverParameters(mesh_petsc_options="-adj_ksp_type cg")
        @test_throws ArgumentError AdjointSolverParameters(matrix_freq_update=0)
        @test_throws ArgumentError AdjointSolverParameters(transient_steps=-1)
        @test sp.picard.maxiter == 200 && sp.picard.tol == 1e-6
        @test_throws ArgumentError PicardParameters(maxiter=0)
        @test_throws ArgumentError PicardParameters(stall_ratio=1.0)
    end

    @testset "Picard stopping rule" begin
        p = PicardParameters(stall_window=5, stall_ratio=0.5)
        converging = [0.46^i for i in 0:9]           # the 4 + 4 case's rate
        @test !any(picard_stalled(converging[1:n], p) for n in eachindex(converging))
        @test !picard_stalled(fill(1.0, 5), p)       # not before more sweeps than the window
        @test picard_stalled([1.0, 0.1, 0.09, 0.11, 0.08, 0.1, 0.095], p)   # best 0.08 ≥ 0.5 · 0.1
        @test !picard_stalled([1.0, 0.1, 0.09, 0.11, 0.08, 0.1, 0.04], p)   # best 0.04 < 0.5 · 0.1

        # how the loop ends: at the tolerance, or at a stall, which below 1e-8 is round-off
        p = PicardParameters(tol=1e-10, stall_window=3, stall_ratio=0.5)
        @test picard_status([1.0, 1e-3, 1e-11], p) === :converged
        @test picard_status([1.0, 1e-3, 1e-5], p) === :running
        @test picard_status([1.0, 1e-2, 2e-2, 1.5e-2, 1.2e-2], p) === :stalled
        @test picard_status([1.0, 1e-9, 2e-9, 1.5e-9, 1.2e-9], p) === :converged
    end

    @testset "AdjSolver options" begin
        @test AdjSolver().bounds == (;)          # AirfoilTools' default_bounds
        @test AdjSolver(mesh_stiffening=2.0).mesh_stiffening == 2.0
        @test_throws Exception AdjSolver(mesh_stiffening=-1.0)
        @test AdjSolver().primal === :svms       # the production primal (phase 4)
        @test AdjSolver(primal=:picard).primal === :picard
        @test_throws Exception AdjSolver(primal=:other)
        s = AdjSolver(xtol_rel=1e-3, ftol_rel=1e-5, maxeval=7)   # NLopt's stopping criteria
        @test (s.xtol_rel, s.ftol_rel, s.maxeval) == (1e-3, 1e-5, 7)
        @test_throws Exception AdjSolver(maxeval=0)
    end

    @testset "PETSc session per design" begin
        model = CartesianDiscreteModel((0, 1, 0, 1), (4, 4))
        V = TestFESpace(model, ReferenceFE(lagrangian, Float64, 1); dirichlet_tags="boundary")
        dΩ = Measure(Triangulation(model), 2)
        A = assemble_matrix((u, v) -> ∫(∇(u) ⋅ ∇(v))dΩ, V, V)
        setup() = numerical_setup(symbolic_setup(linear_solver(:petsc), A), A)   # a KSP and its matrix
        left = with_petsc(AdjointSolverParameters(linear_backend=:petsc); stage="a test session") do
            ns = setup()
            # still referenced: reported, and the run goes on
            @test_logs (:warn, r"2 PETSc objects are still alive after a stage") check_petsc_objects("a stage")
            GridapPETSc.Finalize(ns)
            GridapPETSc.Finalize(ns.B)
            n_destroyed = petsc_objects_left()
            setup()   # not kept: the garbage collection destroys it
            n_destroyed, petsc_objects_left()
        end
        @test left == (0, 0)
        @test !GridapPETSc.Initialized()   # finalized at the end of the session
    end

    @testset "design parameters" begin
        ap = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "examples", "n0012.csv"))...; closing_tol=0)
        # an odd count: 3 control points on the upper surface, 2 on the lower
        rbfd = RBFDesign(RBFGeometry(ControlPoints([0.2, 0.5, 0.8], [0.3, 0.7]),
            RBFFunctionLocalSupport(RBF_CP4, 0.25)), ap)
        @test perturbation_steps(rbfd, 1e-3) == [1e-3, 1e-3, 1e-3, -1e-3, -1e-3]   # outward on both sides
        w = design_parameters(rbfd)
        @test design_parameters(perturbed_design(rbfd, 2, 0.01)) ≈ w + [0, 0.01, 0, 0, 0]
        @test design_parameters(rbfd) == w                                  # the design is not mutated

        @test design_bounds(rbfd, (;)) == default_bounds(rbfd)
        @test design_bounds(rbfd, (upper=0.2,)) == default_bounds(rbfd; upper=0.2)
        @test design_bounds(rbfd, (zeros(5), ones(5))) == (zeros(5), ones(5))
        @test_throws DimensionMismatch design_bounds(rbfd, (zeros(4), ones(4)))

        cst = CSTDesign(ap, 4, 3)
        @test perturbation_steps(cst, 0.1) == [fill(0.1, 4); fill(-0.1, 3)]
        lb, ub = design_bounds(cst, (Δnose=0.05,))
        @test length(lb) == length(ub) == 7 && all(lb .< ub)
    end

    @testset "thickness penalty" begin
        ap = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "examples", "n0012.csv"))...; closing_tol=0)
        @test thickness_penalty(ap, ThickPenalty(active=false)) == 0.0
        @test thickness_penalty(ap, ThickPenalty()) == 0.0                  # 12 % thick: far above 0.005
        # a sheet thinner than min_thickness is penalized, by a weight that the options set
        x = collect(LinRange(0.0, 1.0, 41))
        thin = AirfoilPoints(x, 0.001 .* sin.(π .* x), x, -0.001 .* sin.(π .* x))
        p1 = thickness_penalty(thin, ThickPenalty())
        @test p1 > 0
        @test thickness_penalty(thin, ThickPenalty(weight=2000.0)) ≈ 2p1
        # the penalty is measured in the design frame: rotating the airfoil changes nothing
        @test thickness_penalty(rotate(thin, deg2rad(10)), ThickPenalty()) ≈ p1 rtol = 1e-8

        # its gradient, by ForwardDiff through the design, against central differences
        for d in (HicksHenneDesign(thin, 3), CSTDesign(thin, 3),
                  RBFDesign(RBFGeometry(ControlPoints([0.3, 0.7], [0.3, 0.7]), RBFFunctionLocalSupport(RBF_CP4, 0.25)), thin))
            g = penalty_gradient(d, ThickPenalty())
            w, h = design_parameters(d), 1e-7
            P(v) = thickness_penalty(airfoil_points(with_design_parameters(d, v)), ThickPenalty())
            gfd = [(P(w .+ h .* (eachindex(w) .== i)) - P(w .- h .* (eachindex(w) .== i))) / 2h for i in eachindex(w)]
            @test all(!iszero, g)
            @test g ≈ gfd rtol = 1e-6
        end
        @test penalty_gradient(HicksHenneDesign(thin, 3), ThickPenalty(active=false)) == zeros(6)
    end

    @testset "mesh pipeline" begin
        include("meshes.jl")
    end

    @testset "mesh motion" begin
        include("mesh_motion.jl")
    end

    @testset "transient solve" begin
        include("transient_solve.jl")
    end

    # SVMS as the primal, on VA's distributed model: a steady and an unsteady run, and the snapshot history
    @testset "SVMS primal" begin
        include("svms_primal.jl")
    end

    # The per-design summary: written and read back for every design type
    @testset "design summary" begin
        include("design_summary.jl")
    end

    # The separate-job mode: SVMS's primal and VA's adjoint as two jobs, through
    # the files, give the gradient of one design of the optimization, and the
    # summaries of the loop. The unsteady part with VMSADJOINT_FULL_TESTS=1.
    @testset "separate jobs" begin
        include("design_jobs.jl")
    end

    # The steady workflow runs end to end: mesh, primal, adjoint, gradient.
    @testset "steady workflow" begin
        include("steady_workflow.jl")
    end

    # On several MPI processes (phase 5): one and two processes against each other, with
    # VMSADJOINT_MPI_TESTS=1 (it launches mpiexec; test/mpi/mpi_checks.jl says what it checks)
    if get(ENV, "VMSADJOINT_MPI_TESTS", "0") == "1"
        @testset "one and two MPI processes" begin
            @test success(`$(Base.julia_cmd()) --startup-file=no --project=$(dirname(@__DIR__)) $(joinpath(@__DIR__, "mpi", "run_mpi_checks.jl"))`)
        end
    end

    # The acceptance test: the gradient of the reference figure (test/reference/README.md)
    @testset "reference figure" begin
        include("figure_test.jl")
    end

end
