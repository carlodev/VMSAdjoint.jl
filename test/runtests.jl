using VMSAdjoint
using AirfoilTools
using Gridap
using Gridap.Algebra
using Test
using LinearAlgebra: norm

import GridapPETSc
using VMSAdjoint.IncompressibleSolvers: ConstantInTime,
    boundary_vector, set_free_values!, release!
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

    @testset "coupled PETSc solver" begin
        # GMRES with additive Schwarz and LU blocks, to rtol 1e-12, only if the adj_ prefix is
        # applied: PETSc's default (GMRES, ILU, rtol 1e-5) would not match the exact solution.
        # Two systems of the same pattern share one PETSc matrix: the second copies its values in
        # place (SVMS's numerical_setup!), and PETSc refactorizes on its symbolic setup
        model = CartesianDiscreteModel(va_parts(), (1, 1), (0, 1, 0, 1), (4, 4))
        V = TestFESpace(model, ReferenceFE(lagrangian, Float64, 1); dirichlet_tags="boundary")
        U = TrialFESpace(V, 0.0)
        dΩ = Measure(Triangulation(model), 2)
        op(k) = AffineFEOperator((u, v) -> ∫(k * (∇(u) ⋅ ∇(v)) + u * v)dΩ, v -> ∫(v)dΩ, U, V)
        exact(k) = get_free_dof_values(solve(LinearFESolver(LUSolver()), op(k)))   # the test's reference
        relerr(x, y) = norm(x - y) / norm(y)
        with_petsc(AdjointSolverParameters()) do
            s = CoupledPETScSolver()
            x1 = get_free_dof_values(solve(LinearFESolver(s), op(1.0)))
            mat = s.setup.ns.B.mat[]
            x3 = get_free_dof_values(solve(LinearFESolver(s), op(3.0)))
            @test s.setups == 2 && s.setup.ns.B.mat[] == mat
            @test relerr(x1, exact(1.0)) < 1e-10 && relerr(x3, exact(3.0)) < 1e-10
            release!(s)
            @test isnothing(s.setup) && petsc_objects_left() == 0
        end
    end

    @testset "PETSc field split" begin
        # Stokes on Taylor–Hood elements, with an outflow on the right edge (tag 8), on VA's parts:
        # the rows of each field, and a Schur complement field split against LU
        model = CartesianDiscreteModel(va_parts(), (1, 1), (0, 1, 0, 1), (4, 4))
        V = TestFESpace(model, ReferenceFE(lagrangian, VectorValue{2,Float64}, 2); dirichlet_tags=collect(1:7))
        Q = TestFESpace(model, ReferenceFE(lagrangian, Float64, 1))
        U = TrialFESpace(V, x -> VectorValue(x[2] * (1 - x[2]), 0.0))
        Y, X = MultiFieldFESpace([V, Q]), MultiFieldFESpace([U, Q])
        rows = field_split_rows(Y, 2)
        nV, nQ = num_free_dofs(V), num_free_dofs(Q)
        # one part: the velocity rows first, then the pressure rows (GridapDistributed's numbering)
        @test rows.velocity == 0:nV-1 && rows.pressure == nV:nV+nQ-1
        dΩ = Measure(Triangulation(model), 4)
        a((u, p), (v, q)) = ∫(∇(v) ⊙ ∇(u) - (∇ ⋅ v) * p - q * (∇ ⋅ u))dΩ
        op = AffineFEOperator(a, ((v, q),) -> ∫(0.0 * q)dΩ, X, Y)
        x_lu = solve(LinearFESolver(LUSolver()), op)
        fieldsplit = "-adj_ksp_type fgmres -adj_ksp_rtol 1e-12 -adj_ksp_atol 0.0 -adj_ksp_error_if_not_converged " *
                     "-adj_pc_type fieldsplit -adj_pc_fieldsplit_type schur -adj_pc_fieldsplit_schur_fact_type full " *
                     "-adj_pc_fieldsplit_schur_precondition selfp -adj_fieldsplit_u_ksp_type preonly " *
                     "-adj_fieldsplit_u_pc_type asm -adj_fieldsplit_u_sub_pc_type lu " *   # PETSc has no LU of an MPIAIJ matrix
                     "-adj_fieldsplit_p_ksp_type gmres -adj_fieldsplit_p_ksp_rtol 1e-12 -adj_fieldsplit_p_pc_type jacobi"
        # two sessions: PETSc 3.15.2 forgets the Schur complement's matrix type after the
        # first one of a process, which with_petsc registers again (register_schur_complement)
        for session in 1:2
            with_petsc(AdjointSolverParameters(petsc_options=fieldsplit)) do
                s = CoupledPETScSolver(rows)
                x = solve(LinearFESolver(s), op)
                # the 2-norm: PartitionedArrays 0.3.5 gives 1.0 for norm(v, Inf) of any distributed vector
                @test norm(get_free_dof_values(x) - get_free_dof_values(x_lu)) < 1e-8 * norm(get_free_dof_values(x_lu))
                release!(s)
                # a field split without the rows is refused, not solved as one block
                @test_throws ArgumentError solve(LinearFESolver(CoupledPETScSolver()), op)
            end
        end
    end

    @testset "adjoint solver settings" begin
        sp = AdjointSolverParameters()
        @test sp.transient_steps == 10
        @test all(startswith("-adj_"), filter(startswith("-"), split(sp.petsc_options)))
        @test all(startswith("-mesh_"), filter(startswith("-"), split(sp.mesh_petsc_options)))
        # no parallel direct solver (owner, 2026-12-19): Krylov methods with local LU blocks or multigrid
        @test !occursin("mumps", sp.petsc_options * sp.mesh_petsc_options)
        @test_throws ArgumentError AdjointSolverParameters(petsc_options="-ksp_type cg")         # VA's prefix only
        @test_throws ArgumentError AdjointSolverParameters(mesh_petsc_options="-adj_ksp_type cg")
        @test_throws ArgumentError AdjointSolverParameters(transient_steps=-1)
        @test isnothing(sp.θ)                    # the primal's
        @test AdjointSolverParameters(θ=1).θ === 1.0
        @test_throws ArgumentError AdjointSolverParameters(θ=0.0)
        @test_throws ArgumentError AdjointSolverParameters(θ=1.5)
        @test sp.picard.maxiter == 200 && sp.picard.tol == 1e-6
        @test_throws ArgumentError PicardParameters(maxiter=0)
        @test_throws ArgumentError PicardParameters(stall_ratio=1.0)
    end

    @testset "adjoint export settings" begin
        e = AdjSolver().exportp
        @test e.vtu_export == ["uh", "ph", "uhadj", "phadj"]
        @test isnothing(e.vtu_interval)          # the primal's
        @test isempty(AdjointExportParameters(vtu_export=String[]).vtu_export)
        @test_throws ArgumentError AdjointExportParameters(vtu_export=["uh", "uh_avg"])
        @test_throws ArgumentError AdjointExportParameters(vtu_interval=-1)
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
        setup!(s) = numerical_setup(symbolic_setup(s, A), A)   # a KSP and its matrix
        # a solver made and dropped in a function of its own: no frame of the session keeps it
        @noinline unreferenced_setup() = (setup!(CoupledPETScSolver()); nothing)
        left = with_petsc(AdjointSolverParameters(); stage="a test session") do
            s = CoupledPETScSolver()
            setup!(s)
            # still referenced: reported, and the run goes on
            @test_logs (:warn, r"2 PETSc objects are still alive after a stage") check_petsc_objects("a stage")
            release!(s)
            n_destroyed = petsc_objects_left()
            unreferenced_setup()   # not kept: the garbage collection destroys it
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

    # 3D: 3 iterations of the optimization on a very small extruded mesh, steady and unsteady (phase 7)
    @testset "extruded 3D airfoil" begin
        include("extruded_3d.jl")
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
