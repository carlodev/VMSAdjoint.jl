# =============================================================================
# 3D (phase 7): the airfoil section extruded over a small span, periodic in z.
#
# One design of the optimization (f_and_∇f), steady and then unsteady, as in
# 2D: mesh, mesh motion, SVMS's primal, adjoint, gradient, summary. It checks
# that the workflow runs and that its results are finite, not that they are
# accurate (owner, 2026-12-22), and what is particular to 3D: the mesh motion
# keeps the mesh periodic, the coefficients are per unit span, the snapshots
# are stored in single precision.
#
# Run by Pkg.test(), or on its own:
#   julia +1.12.6 --startup-file=no --project=. test/extruded_3d.jl
# On several MPI processes: test/mpi/run_mpi_checks.jl --dim=3
# =============================================================================

using VMSAdjoint
using AirfoilTools
using Gridap
using Gridap.Geometry: get_grid, get_node_coordinates, num_nodes, num_vertices
using SegregatedVMSSolver.ParametersDef
using GridapDistributed: local_views
using HDF5: h5open
using LinearAlgebra: norm
using PartitionedArrays: getany
using Test
import VMSAdjoint.IteratorTools as IT

ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "examples", "n0012.csv"))...; closing_tol=0)
control_px = collect(LinRange(0.1, 0.9, 4))
rbfd = RBFDesign(RBFGeometry(ControlPoints(control_px, control_px), RBFFunctionLocalSupport(RBF_CP4, 0.25)), ap0)
@isdefined(coarse_mesh) || include("coarse_mesh.jl")   # shared by the test files
mesh3d = coarse_mesh(3)

extruded_case(timep) = Airfoil(MeshParameters((1, 1, 1), 3, mesh3d),
    SimulationParameters(timep, PhysicalParameters(Re=1000, u_in=[1.0, 0.0, 0.0]),
        SolverParameters(θ=1.0, matrix_freq_update=4, petsc_options=svms_petsc_options()),
        ExportParameters(printinitial=false, printmodel=false, vtu_interval=0, name_tags=["airfoil"],
            fieldexport=[["uh", "ph"]])),
    StabilizedProblem(VMS(1)))

J(CDCL) = 8 * CDCL[1]^2 + (CDCL[2] - 1.0)^2
w = design_parameters(rbfd) .+ 0.003 .* perturbation_steps(rbfd, 1.0)   # a design 0.003 thicker on each side

# One design in this process: its J, its gradient and its summary
function one_design(adjp, am, iter; warm=nothing)
    cache = IT.SharedCache(iter - 1, warm, adjp, am)
    grad = fill(NaN, length(w))
    fval = IT.f_and_∇f(copy(w), grad, cache)
    return fval, grad, load_design("results", iter), cache.warm
end

function check_finite(fval, grad, r)
    s = r.surface
    @test all(isfinite, [fval; grad; r.objective.CD; r.objective.CL])
    @test all(v -> all(isfinite, v), (s.cp_top, s.cp_bottom, s.cf_top, s.cf_bottom))
    @test 0 < r.objective.CD < 10 && 0 < maximum(abs, grad) < 100
    # per unit span: SVMS's coefficients divide by the span, VA's objective does too
    @test s.CD ≈ r.objective.CD rtol = 1e-5
    @test s.CL ≈ r.objective.CL rtol = 1e-5
end

cd(mktempdir()) do
    steady = extruded_case(TimeParameters(dt=0.05, tF=0.2))
    am = AirfoilModel(rbfd, steady)

    @testset "extruded mesh and its motion" begin
        @test am.problem.span ≈ 0.2
        @test sort(collect(keys(am.problem.sides))) == ["airfoil_base", "airfoil_bottom", "airfoil_top"]
        model1 = with_petsc(AdjointSolverParameters(); stage="the 3D mesh motion") do
            first(deform_airfoil_mesh(am, airfoil_points(with_design_parameters(rbfd, w)), steady))
        end
        m0, m1 = getany(local_views(am.problem.model)), getany(local_views(model1))
        X = get_node_coordinates(get_grid(m0))
        d = get_node_coordinates(get_grid(m1)) .- X
        @test 1e-3 < maximum(norm, d) < 1e-2
        @test maximum(v -> abs(v[3]), d) < 1e-14        # in the plane of the section
        # both copies of a periodic node move together, and are still one vertex
        section(z) = Dict(round.((x[1], x[2]); digits=9) => v for (x, v) in zip(X, d) if abs(x[3] - z) < 1e-9)
        front, back = section(0.0), section(0.2)
        @test !isempty(front) && keys(front) == keys(back) && all(k -> front[k] == back[k], keys(front))
        @test num_vertices(m1) == num_vertices(m0) < num_nodes(get_grid(m0))
    end

    fields = Ref("")
    @testset "one design, steady" begin
        fval, grad, r, warm = one_design(AdjointProblem(rbfd, steady, AdjSolver(), (:steady, :steady), J), am, 1)
        check_finite(fval, grad, r)
        @test r.case.D == 3
        fields[] = abspath(warm)
    end

    @testset "one design, unsteady" begin
        unsteady = extruded_case(TimeParameters(dt=0.05, tF=0.2, time_window=(0.1, 0.2)))
        solver = AdjSolver(solverp=AdjointSolverParameters(transient_steps=1))
        fval, grad, r, warm = one_design(AdjointProblem(rbfd, unsteady, solver, (:unsteady, :unsteady), J), am, 2;
            warm=fields[])
        check_finite(fval, grad, r)
        # the snapshots are Float32, the final fields Float64
        file = only(filter(f -> occursin(r"\.h5$", f) && basename(f) != "info.h5", readdir(warm; join=true)))
        h5open(file, "r") do f
            @test eltype(f["series/uh"]) == Float32 && eltype(f["series/ph"]) == Float32
            @test eltype(f["final/uh"]) == Float64
        end
    end
end
