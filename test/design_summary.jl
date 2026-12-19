# =============================================================================
# The per-design summary (phase 4, per-design output): written and read back
# through JLD2 for CST, Hicks-Henne and RBF designs, and for an RBF design after
# a regularization, whose design parameters differ from the optimizer's. Plain
# values only: JLD2.load gives them without VMSAdjoint. No flow solve: the
# surface group comes from a solver run in design_jobs.jl.
#
# Run by Pkg.test(), or on its own:
#   julia +1.12.6 --startup-file=no --project=. test/design_summary.jl
# =============================================================================

using VMSAdjoint
using AirfoilTools
using SegregatedVMSSolver.ParametersDef
using JLD2
using Test
import VMSAdjoint.IteratorTools as IT

ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "examples", "n0012.csv"))...; closing_tol=0)
cp4 = collect(LinRange(0.1, 0.9, 4))
rbfd = RBFDesign(RBFGeometry(ControlPoints(cp4, cp4), RBFFunctionLocalSupport(RBF_CP4, 0.25)), ap0)
meshinfo = AirfoilMesh(DomainInfo(dimension=2, AoA=2.5, C=8.0, L=8.0, elements=:tri),
    DomainMeshDivisions(inlet=DomainDivision(12, 1.0), vertical=DomainDivision(20, 1.15),
        shear=DomainDivision(12, 1.1), airfoil_top=DomainDivision(30, 1.0),
        airfoil_bottom=DomainDivision(18, 1.0)),
    BoundaryLayer(H_levels=0.35, N_levels=25, G=1.15))
case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(TimeParameters(dt=0.05, tF=2.0, time_window=(1.0, 2.0)),
        PhysicalParameters(Re=1000, u_in=[1.0, 0.0]), SolverParameters(θ=1.0), ExportParameters()),
    StabilizedProblem(VMS(1)))
J(CDCL) = CDCL[1]

designs = ["CSTDesign" => CSTDesign(ap0, 6, 4), "HicksHenneDesign" => HicksHenneDesign(ap0, 5, 4), "RBFDesign" => rbfd]
plain(v) = v isa Union{Integer,Float64,String} || (v isa Vector && eltype(v) in (Int, Float64, String))

cd(mktempdir()) do
    @testset "summary of a $name" for (name, d0) in designs
        adjp = AdjointProblem(d0, case, AdjSolver(), (:unsteady, :unsteady), J)
        n = length(design_parameters(d0))
        w = design_parameters(d0) .+ 0.001
        d = with_design_parameters(d0, w)
        Ju, Jt = collect(1.0:n), fill(0.5, n)
        file = joinpath(mkpath("results/design_3"), "summary.jld2")
        IT.write_design_summary(file, IT.design_summary(adjp, d; iter=3, w, fval=0.25, CDCL=[0.12, 0.3], Ju, Jt))
        r = load_design("results", 3)
        @test r.format_version == 1 && r.iter == 3
        @test r.design.type == name && r.design.w == w && r.design.w_design == design_parameters(d)
        @test summary_airfoil(r) == airfoil_points(d)
        @test (r.objective.J, r.objective.CD, r.objective.CL) == (0.25, 0.12, 0.3)
        @test r.objective.penalty == thickness_penalty(airfoil_points(d), ThickPenalty())
        @test r.gradient.total == Ju .+ Jt && r.gradient.adjoint == Ju && r.gradient.penalty == Jt
        @test r.case.AoA == 2.5 && r.case.Re == 1000.0 && r.case.u_in == [1.0, 0.0] && r.case.D == 2
        @test r.case.primal_mode == "unsteady" && r.case.primal_solver == "svms" && r.case.time_window == [1.0, 2.0]
        @test haskey(r.case.packages, :SegregatedVMSSolver) && haskey(r.case.packages, :julia)
        @test !haskey(r, :surface)
        # plain values, readable without VMSAdjoint: "group/key" => value
        raw = JLD2.load(file)
        @test raw["design/type"] == name && raw["objective/J"] == 0.25
        @test all(plain, values(raw))
    end

    @testset "after a regularization, w_design is not w" begin
        reg = Regularization(active=true, iter_reg=1, fun=(x, y) -> y .* 1.01)
        adjp = AdjointProblem(rbfd, case, AdjSolver(regularization=reg), (:unsteady, :unsteady), J)
        w = design_parameters(rbfd) .+ 0.001
        d = IT.design_at(adjp, w, 1)    # a new RBF baseline: the smoothed points
        n = length(w)
        file = IT.write_design_summary("reg.jld2",
            IT.design_summary(adjp, d; iter=1, w, fval=1.0, CDCL=[0.1, 0.2], Ju=zeros(n), Jt=zeros(n)))
        r = load_design(file)
        @test r.design.w == w && r.design.w_design == design_parameters(d) != w
        @test summary_airfoil(r) == airfoil_points(d)
    end

    @testset "load_designs orders by iteration; a failed summary only warns" begin
        adjp = AdjointProblem(rbfd, case, AdjSolver(), (:unsteady, :unsteady), J)
        n, w = length(design_parameters(rbfd)), design_parameters(rbfd)
        for k in (10, 2)
            IT.write_design_summary(joinpath(mkpath("results/design_$k"), "summary.jld2"),
                IT.design_summary(adjp, rbfd; iter=k, w, fval=1.0k, CDCL=[0.1, 0.2], Ju=zeros(n), Jt=zeros(n)))
        end
        mkpath("results/design_7")   # a design whose summary was not written
        @test [r.iter for r in load_designs("results")] == [2, 3, 10]
        saved = @test_logs (:warn, r"was not written") match_mode = :any IT.save_design_summary(
            joinpath("no_such_folder", "summary.jld2"), adjp, rbfd; iter=1, w, fval=1.0, CDCL=[0.1, 0.2],
            Ju=zeros(n), Jt=zeros(n))
        @test saved === nothing
        @test_throws ErrorException load_design("results", 7)
    end
end
