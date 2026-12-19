# =============================================================================
# SVMS as the primal (phase 4), on the coarse case of steady_workflow.jl:
# - its fields come back on VA's serial spaces exactly (one part, same cells);
# - a steady run: finite fields, SVMS's boundary values are VA's, no PETSc
#   object outlives the run;
# - an unsteady run warm-started from it: the snapshot history the unsteady
#   adjoint reads, from the warm start to tF, and SVMS's time average is VA's
#   average of that history.
#
# Run by Pkg.test(), or on its own:
#   julia +1.12.6 --startup-file=no --project=. test/svms_primal.jl
# =============================================================================

using VMSAdjoint
using AirfoilTools
using Gridap
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver: distribute_serial_model
using PartitionedArrays: with_mpi
using Test
import VMSAdjoint.IncompressibleSolvers as IS

ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "examples", "n0012.csv"))...; closing_tol=0)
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

free(f) = get_free_dof_values(f)

cd(mktempdir()) do
    steady = coarse_case(TimeParameters(dt=0.05, tF=0.5))
    am = AirfoilModel(rbfd, steady)
    smodel = am.problem.model
    U, _ = IS.primal_trial_spaces(smodel, steady)

    @testset "one-part transfer is exact" begin
        f(x) = VectorValue(x[1]^2 - x[2], x[1] * x[2])
        with_mpi() do distribute
            dmodel = distribute_serial_model(distribute(LinearIndices((1,))), smodel)
            @test isnothing(IS.check_serial_cells(dmodel, smodel))
            fd = interpolate_everywhere(f, FESpace(dmodel, ReferenceFE(lagrangian, VectorValue{2,Float64}, 1)))
            fh, ref = IS.serial_fe_function(fd, U), interpolate_everywhere(f, U)
            @test free(fh) ≈ free(ref) rtol = 1e-14
            @test fh.dirichlet_values ≈ ref.dirichlet_values rtol = 1e-14
        end
    end

    solverp = AdjointSolverParameters()
    primal = with_petsc(solverp; stage="the steady SVMS run") do
        p = solve_svms_primal(am, steady, :steady; dir=joinpath(pwd(), "steady"))
        @test petsc_objects_left() == 0   # SVMS destroys what it made
        p
    end

    @testset "steady run" begin
        @test isfile(joinpath(primal.fields_dir, "info.h5"))
        @test isnothing(primal.history)
        @test all(isfinite, free(primal.uh)) && all(isfinite, free(primal.ph))
        # SVMS's boundary values are VA's: u_in on inlet and limits, 0 on the airfoil
        @test primal.uh.dirichlet_values ≈ get_dirichlet_dof_values(U)
        _, CDCL = obj_fun(am, steady, primal.uh, primal.ph, ThickPenalty(active=false), first)
        @test CDCL[1] > 0
    end

    @testset "warm-started unsteady run and its snapshots" begin
        dt = 0.05
        unsteady = coarse_case(TimeParameters(dt=dt, tF=0.3, time_window=(0.1, 0.3)))
        run = with_petsc(solverp; stage="the unsteady SVMS run") do
            solve_svms_primal(am, unsteady, :unsteady; dir=joinpath(pwd(), "unsteady"), warm_start=primal.fields_dir)
        end
        UH = run.history.UH
        @test length(UH) == 7                              # t = 0, 0.05, ..., 0.3
        @test UH[1] ≈ free(primal.uh) rtol = 1e-14         # it starts from the steady run's final fields
        @test length(run.history.PH) == 7
        @test run.history.PH[1] ≈ free(primal.ph) rtol = 1e-14   # and its pressure
        @test UH[end] != UH[1]
        # SVMS's average over the window is VA's average of the history (both ends included)
        avg, _ = IS.time_average_fields(UH, UH, (0.1, 0.3), dt, 0.0)
        @test free(run.uh) ≈ avg rtol = 1e-10
        # VA's Picard primal is steady only: solve_primal, which the optimization and FD call, says so
        @test_throws ArgumentError solve_primal(am, unsteady, :unsteady; primal=:picard, dir=pwd())
    end
end
