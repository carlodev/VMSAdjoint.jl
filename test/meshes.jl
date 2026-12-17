# The mesh pipeline: the AirfoilMesh options, and every input of AirfoilModel
# (design, points, .geo, .msh, model) through the one reader, read_mesh.

using VMSAdjoint
using VMSAdjoint.Interfaces: check_airfoil_model
using AirfoilTools
using Gridap
using Gridap.Geometry
using SegregatedVMSSolver.ParametersDef
using Test

@testset "AirfoilMesh options" begin
    m = AirfoilMesh()
    @test m.domain.dimension == 2            # AirfoilGmsh's own default is 3D
    @test m.sizes === nothing && m.folder == "MeshFiles"
    @test angle_of_attack(AirfoilMesh(DomainInfo(dimension=2, AoA=4.0))) == 4.0

    # the options go in any order, each at most once
    bl = BoundaryLayer(N_levels=10)
    m = AirfoilMesh(bl, DomainInfo(dimension=2, AoA=1.0); folder="here")
    @test m.boundary_layer == bl && m.domain.AoA == 1.0 && m.folder == "here"
    @test_throws ArgumentError AirfoilMesh(DomainInfo(dimension=2), DomainInfo(dimension=2))

    # hybrid meshes: sizes default, one element type
    @test_throws ArgumentError AirfoilMesh(HybridSizes())    # sizes of a hybrid mesh, structured mesh
    @test AirfoilMesh(DomainInfo(dimension=2, hybrid=true, elements=:tri)).sizes isa HybridSizes
    # a :field boundary layer recombined into quadrilaterals leaves triangles
    @test_throws ArgumentError AirfoilMesh(DomainInfo(dimension=2, hybrid=true, elements=:quad))
    @test AirfoilMesh(DomainInfo(dimension=2, hybrid=true, elements=:quad, bl_mesh=:structured)).domain.hybrid
end

# A coarse structured C-mesh of triangles: a few seconds to mesh
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "examples", "n0012.csv"))...; closing_tol=0)
coarse = AirfoilMesh(DomainInfo(dimension=2, AoA=2.5, C=4.0, L=4.0, elements=:tri),
    DomainMeshDivisions(inlet=DomainDivision(8, 1.0), vertical=DomainDivision(8, 1.2),
        shear=DomainDivision(8, 1.2), airfoil_top=DomainDivision(20, 1.0),
        airfoil_bottom=DomainDivision(12, 1.0), edge=DomainDivision(3, 1.0)),
    BoundaryLayer(H_levels=0.2, N_levels=8, G=1.2))
flow_case(meshinfo) = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(TimeParameters(dt=0.05, tF=1.0), PhysicalParameters(Re=1000, u_in=[1.0, 0.0]),
        SolverParameters(θ=1.0), ExportParameters(printinitial=false, printmodel=false)),
    StabilizedProblem(VMS(1)))
mesh_case = flow_case(coarse)

@testset "check_airfoil_model" begin
    @test angle_of_attack(mesh_case) == 2.5

    square = simplexify(CartesianDiscreteModel((0, 1, 0, 1), (2, 2)))
    @test_throws ArgumentError check_airfoil_model(square, mesh_case)   # no airfoil groups
    cube = CartesianDiscreteModel((0, 1, 0, 1, 0, 1), (1, 1, 1))
    @test_throws ArgumentError check_airfoil_model(cube, mesh_case)     # 3D mesh, 2D case

    # a mesh made before AirfoilGmsh has the one side `airfoil`
    labels = get_face_labeling(square)
    for (tag, edge) in ("inlet" => "tag_5", "airfoil" => "tag_6", "outlet" => "tag_7", "limits" => "tag_8")
        add_tag_from_tags!(labels, tag, [edge])
    end
    @test side_tags(square) == ["airfoil"]
    @test check_airfoil_model(square, mesh_case) === nothing

    # sides that do not make up the airfoil
    add_tag_from_tags!(labels, "airfoil_top", ["tag_6"])
    add_tag_from_tags!(labels, "airfoil_bottom", ["tag_8"])
    @test side_tags(square) == ["airfoil_top", "airfoil_bottom"]
    @test_throws ArgumentError check_airfoil_model(square, mesh_case)
end

@testset "AirfoilModel inputs" begin
    cd(mktempdir()) do
        # points, meshed with AirfoilGmsh
        am = AirfoilModel(ap0, mesh_case)
        model = am.problem.model
        msh, geo = joinpath("MeshFiles", "airfoil_2D.msh"), joinpath("MeshFiles", "airfoil_2D.geo")
        @test isfile(msh) && isfile(geo)
        @test am.airfoil == ap0                 # the points come from the input, not from the mesh
        @test side_tags(model) == ["airfoil_top", "airfoil_bottom", "airfoil_base"]   # blunt trailing edge
        @test sort!(collect(keys(am.problem.sides))) == sort(side_tags(model))
        @test isnothing(am.mesh_motion[])

        # the same mesh from the .msh, the .geo (remeshed, structured: the same cells) and the model
        for mesh in (msh, geo, model)
            @test num_cells(AirfoilModel(ap0, mesh, mesh_case).problem.model) == num_cells(model)
        end

        # a design is taken through its points
        rbfd = RBFDesign(RBFGeometry(ControlPoints([0.3, 0.6], [0.3, 0.6]),
            RBFFunctionLocalSupport(RBF_CP4, 0.25)), ap0)
        @test AirfoilModel(rbfd, model, mesh_case).airfoil == airfoil_points(rbfd)
        am_d = AirfoilModel(rbfd, mesh_case; name="design")
        @test isfile(joinpath("MeshFiles", "design_2D.msh"))
        @test num_cells(am_d.problem.model) == num_cells(model)

        # read_mesh refuses what it cannot read
        @test_throws ArgumentError read_mesh("nofile.msh", mesh_case)
        touch("mesh.vtu")
        @test_throws ArgumentError read_mesh("mesh.vtu", mesh_case)
        @test_throws ErrorException read_mesh(msh, mesh_case; max_cells=10)

        # VA meshes only from an AirfoilMesh
        @test airfoil_mesh(mesh_case) === coarse
        @test_throws ArgumentError AirfoilModel(ap0, flow_case(GmshMeshParams(msh)))
    end
end
