# Unit tests for the surface motion per side tag and the mesh motion.
#
# The mesh-motion tests run on a synthetic square domain whose boundary edges are
# relabelled with the airfoil-case tag names, so the mesh-motion operator can be
# exercised without generating an airfoil mesh (test/meshes.jl deforms one).

using Gridap
using Gridap.Geometry
using Gridap.FESpaces
using AirfoilTools
using Gridap.Geometry: get_node_coordinates, num_nodes, get_cell_node_ids, get_grid
using LinearAlgebra: norm
using VMSAdjoint.Interfaces: MeshQualityError, side_displacement, design_velocity, mesh_motion_cache,
    solve_mesh_displacement, deform_model, cell_signed_areas,
    node_ordered_dofs_check, stiffening_field

"Square model with the airfoil-case boundary tags mapped onto its four edges."
function tagged_square(n::Int=6)
    model = simplexify(CartesianDiscreteModel((0, 1, 0, 1), (n, n)))
    labels = get_face_labeling(model)
    # 2D Cartesian boundary entities: tags 1-4 are corners, 5-8 the edges
    # (x-min, x-max, y-min, y-max)
    add_tag_from_tags!(labels, "airfoil", ["tag_6"])
    add_tag_from_tags!(labels, "inlet", ["tag_5"])
    add_tag_from_tags!(labels, "outlet", ["tag_7"])
    add_tag_from_tags!(labels, "limits", ["tag_8"])
    return model
end

@testset "side_displacement" begin
    # AirfoilPoints(xu, yu, xl, yl): both sides start at the same LE point (0, 0);
    # the blunt trailing edge runs from (1, 0.1) to (1, -0.1), so the design frame
    # is the physical frame (unit chord, TE midpoint at (1, 0))
    x = collect(LinRange(0.0, 1.0, 11))
    away = x .> 0
    ap0 = AirfoilPoints(x, 0.1 .* x, x, -0.1 .* x)
    # upper surface raised by 0.02 (its TE point too), lower surface untouched
    ap1 = AirfoilPoints(x, 0.1 .* x .+ 0.02 .* away, x, -0.1 .* x)

    top = side_displacement(ap0, ap1, "airfoil_top", 0.0, 2)
    bottom = side_displacement(ap0, ap1, "airfoil_bottom", 0.0, 2)
    @test top(VectorValue(0.5, 0.05)) ≈ VectorValue(0.0, 0.02)
    @test bottom(VectorValue(0.5, -0.05)) ≈ VectorValue(0.0, 0.0)
    # the side is the tag, not the location: the tag airfoil_top moves with the
    # upper surface wherever the point is (sides never come from coordinates)
    @test top(VectorValue(0.5, -0.05)) ≈ VectorValue(0.0, 0.02)
    @test_throws ArgumentError side_displacement(ap0, ap1, "airfoil", 0.0, 2)

    # the base follows its two end points: the upper one moved by 0.02
    base = side_displacement(ap0, ap1, "airfoil_base", 0.0, 2)
    @test base(VectorValue(1.0, 0.1)) ≈ VectorValue(0.0, 0.02)
    @test base(VectorValue(1.0, 0.0)) ≈ VectorValue(0.0, 0.01)
    @test norm(base(VectorValue(1.0, -0.1))) < 1e-15

    # the move, vertical in the design frame, is rotated into the mesh frame: the
    # mesh holds the airfoil rotated nose up (clockwise) by the angle of attack
    frot = side_displacement(ap0, ap1, "airfoil_top", 90.0, 2)
    d = frot(VectorValue(rotate((0.5, 0.05), -π / 2)))
    @test d[1] ≈ 0.02 atol = 1e-12
    @test d[2] ≈ 0.0 atol = 1e-12

    # the perturbed geometry may carry its own chordwise distribution (CST
    # regenerates one from the weights): Δy is resampled onto the baseline
    # stations, so a denser point set describing the SAME shape gives no motion
    xd = collect(LinRange(0.0, 1.0, 37))
    ap1_dense = AirfoilPoints(xd, 0.1 .* xd .+ 0.02 .* (xd .> 0), xd, -0.1 .* xd)
    @test side_displacement(ap0, ap1_dense, "airfoil_top", 0.0, 2)(VectorValue(0.5, 0.05))[2] ≈ 0.02
    ap_same_dense = AirfoilPoints(xd, 0.1 .* xd, xd, -0.1 .* xd)
    @test abs(side_displacement(ap0, ap_same_dense, "airfoil_top", 0.0, 2)(VectorValue(0.5, 0.05))[2]) < 1e-12
    @test abs(side_displacement(ap0, ap_same_dense, "airfoil_bottom", 0.0, 2)(VectorValue(0.3, -0.03))[2]) < 1e-12

    # a 3D point of an extruded mesh: placed by its section, moved in-plane
    @test side_displacement(ap0, ap1, "airfoil_top", 0.0, 3)(VectorValue(0.5, 0.05, 0.3)) ≈ VectorValue(0.0, 0.02, 0.0)

    # the vertical of the design frame, not of the physical frame: the same
    # airfoil at twice the size, pitched and moved, moves perpendicular to its
    # chord, by twice the design-frame Δy
    β = deg2rad(10)
    place(ap) = (r = rotate(ap, β); AirfoilPoints(2 .* r.xu .+ 1, 2 .* r.yu, 2 .* r.xl .+ 1, 2 .* r.yl))
    fp = side_displacement(place(ap0), place(ap1), "airfoil_top", 0.0, 2)
    p = rotate((0.5, 0.05), β)
    @test fp(VectorValue(2p[1] + 1, 2p[2])) ≈ VectorValue(rotate((0.0, 0.04), β)...)
end

@testset "design_velocity" begin
    x = collect(LinRange(0.0, 1.0, 41))
    ap0 = AirfoilPoints(x, 0.1 .* sin.(π .* x) .+ 0.01 .* x, x, -0.1 .* sin.(π .* x) .- 0.01 .* x)
    hh = HicksHenneDesign(ap0, [0.3, 0.6], [0.5]; t=3)
    xte = first(to_design(design_frame(hh), (ap0.xu[end], ap0.yu[end])))

    # AirfoilTools' surface velocity, vertical, on the parameter's own side
    v1 = design_velocity(hh, 1, "airfoil_top", 0.0, 2)
    @test v1(VectorValue(0.3xte, 0.1)) ≈ VectorValue(0.0, 1.0)   # the bump peaks at 1
    @test v1(VectorValue(0.45, 0.1)) ≈ VectorValue(0.0, surface_velocity(hh, 1, :top)(0.45))
    @test design_velocity(hh, 1, "airfoil_bottom", 0.0, 2)(VectorValue(0.3, -0.1)) == VectorValue(0.0, 0.0)
    @test design_velocity(hh, 3, "airfoil_bottom", 0.0, 2)(VectorValue(0.5xte, -0.1)) ≈ VectorValue(0.0, 1.0)
    @test design_velocity(hh, 1, "airfoil_base", 0.0, 2)(VectorValue(1.0, 0.0)) == VectorValue(0.0, 0.0)
    @test_throws ArgumentError design_velocity(hh, 1, "airfoil", 0.0, 2)

    # at an angle of attack, perpendicular to the chord in the mesh frame
    α = 2.5
    vα = design_velocity(hh, 1, "airfoil_top", α, 2)(VectorValue(rotate((0.3xte, 0.1), -deg2rad(α))...))
    @test vα ≈ VectorValue(sind(α), cosd(α))

    # exact at the stations of an RBF design: column i of its morph
    rbfd = RBFDesign(RBFGeometry(ControlPoints([0.3, 0.6], [0.3, 0.6]), RBFFunctionLocalSupport(RBF_CP4, 0.25)), ap0)
    k = 15   # a station of the upper surface
    @test design_velocity(rbfd, 2, "airfoil_top", 0.0, 2)(VectorValue(ap0.xu[k], ap0.yu[k]))[2] ≈
          surface_velocity(rbfd, 2, :top)(first(to_design(design_frame(rbfd), (ap0.xu[k], ap0.yu[k]))))

    # 3D: in-plane, zero z component, independent of z
    v3 = design_velocity(hh, 1, "airfoil_top", α, 3)
    p3 = rotate((0.3xte, 0.1), -deg2rad(α))
    @test v3(VectorValue(p3[1], p3[2], 0.7)) ≈ VectorValue(sind(α), cosd(α), 0.0)
    @test v3(VectorValue(p3[1], p3[2], 0.0)) == v3(VectorValue(p3[1], p3[2], 0.7))
end

@testset "node/DOF layout" begin
    model = tagged_square()
    VV1 = FESpace(model, ReferenceFE(lagrangian, VectorValue{2,Float64}, 1); conformity=:H1)
    # the check returns the node count when the layout is node-major
    @test node_ordered_dofs_check(model, VV1, 2) == num_nodes(model)
end

@testset "stiffening_field" begin
    model = tagged_square()
    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)
    # uniform mesh -> uniform stiffness = 1 everywhere
    μ = stiffening_field(Ω, 1.0)
    @test sum(∫(μ)dΩ) ≈ 1.0 rtol = 1e-10
    # χ = 0 disables stiffening
    @test sum(∫(stiffening_field(Ω, 0.0))dΩ) ≈ 1.0 rtol = 1e-10
end

"Square model with two side tags (y = 1: airfoil_top, x = 1: airfoil_bottom) and the far field."
function sided_square(n::Int=8)
    model = simplexify(CartesianDiscreteModel((0, 1, 0, 1), (n, n)))
    labels = get_face_labeling(model)
    # 2D Cartesian entities: 1-4 the corners, 5-8 the edges y = 0, y = 1, x = 0, x = 1
    add_tag_from_tags!(labels, "airfoil_top", ["tag_6"])
    add_tag_from_tags!(labels, "airfoil_bottom", ["tag_8"])
    add_tag_from_tags!(labels, "inlet", ["tag_7"])
    add_tag_from_tags!(labels, "outlet", ["tag_5"])
    add_tag_from_tags!(labels, "limits", ["tag_5"])
    return model
end

"The displacement of the mesh nodes on the tag `tag` (its vertices), with their coordinates: `(x, d)` pairs."
function tag_node_displacements(model, dh, tag)
    disp = reshape(get_free_dof_values(dh), 2, :)
    X, node = get_node_coordinates(model), Gridap.Geometry.get_vertex_node(model)
    vs = findall(Gridap.Geometry.get_face_mask(get_face_labeling(model), tag, 0))
    return [(X[node[v]], VectorValue(disp[1, node[v]], disp[2, node[v]])) for v in vs]
end

# nonzero inside every edge of the unit square, zero at its corners
edge_bump(x) = x[1] * (1 - x[1]) + x[2] * (1 - x[2])

@testset "mesh motion solve" begin
    # one callable for every moving tag (here the one side `airfoil`)
    model = tagged_square(8)
    cache = mesh_motion_cache(model, 2)
    @test cache.moving_tags == ["airfoil"]
    disp(x) = VectorValue(0.03 * edge_bump(x), 0.0)
    dh = solve_mesh_displacement(cache, disp, 2)
    on_airfoil = tag_node_displacements(model, dh, "airfoil")
    @test !isempty(on_airfoil) && all(d ≈ disp(x) for (x, d) in on_airfoil)     # the Dirichlet data
    @test all(iszero(d) for (_, d) in tag_node_displacements(model, dh, "inlet"))  # the far field stays
    # a harmonic extension cannot exceed its boundary data (maximum principle)
    @test maximum(abs, get_free_dof_values(dh)) <= 0.03 * 0.25 + 1e-10
end

@testset "mesh motion solve, data per side tag" begin
    model = sided_square(8)
    cache = mesh_motion_cache(model, 2)
    @test cache.moving_tags == ["airfoil_top", "airfoil_bottom"]   # the side tags of the model
    data = Dict("airfoil_top" => x -> VectorValue(0.03 * edge_bump(x), 0.0),
                "airfoil_bottom" => x -> VectorValue(0.0, -0.02 * edge_bump(x)))
    dh = solve_mesh_displacement(cache, data, 2)
    for (tag, f) in data
        nodes = tag_node_displacements(model, dh, tag)
        @test !isempty(nodes) && all(d ≈ f(x) for (x, d) in nodes)   # each side moves with its own data
    end
    for tag in ("inlet", "outlet")
        @test all(iszero(d) for (_, d) in tag_node_displacements(model, dh, tag))
    end
    @test_throws KeyError solve_mesh_displacement(cache, Dict("airfoil_top" => data["airfoil_top"]), 2)
end

@testset "deform_model" begin
    model = tagged_square(6)
    grid = get_grid(model)
    coords0 = copy(get_node_coordinates(grid))

    VV1 = FESpace(model, ReferenceFE(lagrangian, VectorValue{2,Float64}, 1); conformity=:H1)

    # a prescribed nodal field must land on exactly the nodes it names: this is
    # the end-to-end check of the node-major DOF assumption
    shift = [VectorValue(0.001 * n, -0.002 * n) for n in 1:length(coords0)]
    free = zeros(2 * length(coords0))
    for n in eachindex(shift)
        free[2*(n-1)+1] = shift[n][1]
        free[2*(n-1)+2] = shift[n][2]
    end
    dh = FEFunction(VV1, free)

    model1 = deform_model(model, dh, 2)
    coords1 = get_node_coordinates(get_grid(model1))
    @test all(coords1[n] ≈ coords0[n] + shift[n] for n in eachindex(coords0))

    # topology, cell types and labels are shared with the baseline
    @test get_cell_node_ids(get_grid(model1)) == get_cell_node_ids(grid)
    @test num_cells(model1) == num_cells(model)
    @test num_nodes(model1) == num_nodes(model)

    # a rigid translation leaves every cell area unchanged
    dh_rigid = FEFunction(VV1, repeat([0.01, 0.02], length(coords0)))
    a0 = cell_signed_areas(model)
    a1 = cell_signed_areas(deform_model(model, dh_rigid, 2))
    @test a0 ≈ a1
end

@testset "deform_model rejects invalid meshes" begin
    model = tagged_square(4)
    VV1 = FESpace(model, ReferenceFE(lagrangian, VectorValue{2,Float64}, 1); conformity=:H1)
    coords0 = get_node_coordinates(get_grid(model))

    # collapse everything onto a point: cells are destroyed, must not pass
    free = zeros(2 * length(coords0))
    for n in eachindex(coords0)
        free[2*(n-1)+1] = -coords0[n][1]
        free[2*(n-1)+2] = -coords0[n][2]
    end
    @test_throws MeshQualityError deform_model(model, FEFunction(VV1, free), 2)

    # mirror the mesh through x -> -x: every cell inverts, tangling detection
    # must catch it even though the areas keep their magnitude
    free_flip = zeros(2 * length(coords0))
    for n in eachindex(coords0)
        free_flip[2*(n-1)+1] = -2 * coords0[n][1]
    end
    @test_throws MeshQualityError deform_model(model, FEFunction(VV1, free_flip), 2)
end
