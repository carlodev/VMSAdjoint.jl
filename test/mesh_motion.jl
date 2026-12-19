# Unit tests for the surface motion per side tag and the mesh motion.
#
# The mesh-motion tests run on a synthetic square domain whose boundary edges are
# relabelled with the airfoil-case tag names, so the mesh-motion operator can be
# exercised without generating an airfoil mesh (test/meshes.jl deforms one). The
# models are distributed (VA's parts, one per MPI process), as every model of VA
# is; the solves run in a PETSc session, as in a design. On several processes,
# test/mpi/mpi_checks.jl compares them with one process.

using Gridap
using Gridap.Geometry
using Gridap.FESpaces
using AirfoilTools
using Gridap.Geometry: get_node_coordinates, num_nodes, get_cell_node_ids, get_grid
using LinearAlgebra: norm
using GridapDistributed: local_views, get_cell_gids
using PartitionedArrays: getany, own_values
using VMSAdjoint: with_petsc, AdjointSolverParameters, global_max, global_sum
using VMSAdjoint.Interfaces: MeshQualityError, side_displacement, design_velocity, mesh_motion_cache,
    solve_mesh_displacement, deform_model, stiffening_field, distribute_model, node_displacements,
    corner_jacobians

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

@testset "stiffening_field" begin
    model = distribute_model(tagged_square())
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

"""
The displacement of the nodes on the tag `tag` (its vertices) of every part of the distributed `model`, with
their coordinates: `(x, d)` pairs, from the cell values of `dh` (`node_displacements`).
"""
function tag_node_displacements(model, dh, tag)
    pairs = map(local_views(model), local_views(dh)) do m, dhl
        disp = node_displacements(m, dhl, 2)
        X, node = get_node_coordinates(m), Gridap.Geometry.get_vertex_node(m)
        vs = findall(Gridap.Geometry.get_face_mask(get_face_labeling(m), tag, 0))
        [(X[node[v]], VectorValue(disp[1, node[v]], disp[2, node[v]])) for v in vs]
    end
    return getany(pairs)
end

"The largest absolute free value of `fh` over every rank."
max_abs_free(fh) = global_max(maximum(abs, getany(own_values(get_free_dof_values(fh))); init=0.0))

# nonzero inside every edge of the unit square, zero at its corners
edge_bump(x) = x[1] * (1 - x[1]) + x[2] * (1 - x[2])

const MESH_SOLVERP = AdjointSolverParameters()

@testset "mesh motion solve" begin
    # one callable for every moving tag (here the one side `airfoil`)
    model = distribute_model(tagged_square(8))
    cache = mesh_motion_cache(model, 2)
    @test cache.moving_tags == ["airfoil"]
    disp(x) = VectorValue(0.03 * edge_bump(x), 0.0)
    dh = with_petsc(() -> solve_mesh_displacement(cache, disp, 2), MESH_SOLVERP; stage="the mesh motion test")
    on_airfoil = tag_node_displacements(model, dh, "airfoil")
    @test !isempty(on_airfoil) && all(d ≈ disp(x) for (x, d) in on_airfoil)     # the Dirichlet data
    @test all(iszero(d) for (_, d) in tag_node_displacements(model, dh, "inlet"))  # the far field stays
    # a harmonic extension cannot exceed its boundary data (maximum principle)
    @test max_abs_free(dh) <= 0.03 * 0.25 + 1e-10
    # the solve needs the design's PETSc session
    @test_throws ErrorException solve_mesh_displacement(cache, disp, 2)
end

@testset "mesh motion solve, data per side tag" begin
    model = distribute_model(sided_square(8))
    cache = mesh_motion_cache(model, 2)
    @test cache.moving_tags == ["airfoil_top", "airfoil_bottom"]   # the side tags of the model
    data = Dict("airfoil_top" => x -> VectorValue(0.03 * edge_bump(x), 0.0),
                "airfoil_bottom" => x -> VectorValue(0.0, -0.02 * edge_bump(x)))
    dh = with_petsc(() -> solve_mesh_displacement(cache, data, 2), MESH_SOLVERP; stage="the mesh motion test")
    for (tag, f) in data
        nodes = tag_node_displacements(model, dh, tag)
        @test !isempty(nodes) && all(d ≈ f(x) for (x, d) in nodes)   # each side moves with its own data
    end
    for tag in ("inlet", "outlet")
        @test all(iszero(d) for (_, d) in tag_node_displacements(model, dh, tag))
    end
    @test_throws KeyError with_petsc(MESH_SOLVERP) do
        solve_mesh_displacement(cache, Dict("airfoil_top" => data["airfoil_top"]), 2)
    end
end

"The order-1 vector field `f` on the distributed `model`: exact for an affine `f`."
p1_field(model, f) = interpolate(f, FESpace(model, ReferenceFE(lagrangian, VectorValue{2,Float64}, 1); conformity=:H1))

@testset "deform_model" begin
    model = distribute_model(tagged_square(6))

    # an affine field lands on every node of every part (ghost cells included),
    # from the cell values: no assumption on the DOF numbering
    shift(x) = VectorValue(0.01 * x[1] + 0.002 * x[2], -0.02 * x[2] + 0.001)
    model1 = deform_model(model, p1_field(model, shift), 2)
    moved = map(local_views(model), local_views(model1)) do m0, m1
        X0, X1 = get_node_coordinates(get_grid(m0)), get_node_coordinates(get_grid(m1))
        all(X1[n] ≈ X0[n] + shift(X0[n]) for n in eachindex(X0)) &&
            get_node_coordinates(m1) == X1[Gridap.Geometry.get_vertex_node(m1)]   # the topology's vertices too
    end
    @test getany(moved)

    # topology, cell types, labels and cell partition are the baseline's
    same = map(local_views(model), local_views(model1)) do m0, m1
        get_cell_node_ids(get_grid(m1)) == get_cell_node_ids(get_grid(m0)) && num_cells(m1) == num_cells(m0) &&
            num_nodes(m1) == num_nodes(m0) && get_face_labeling(m1) === get_face_labeling(m0) &&
            Gridap.Geometry.get_faces(get_grid_topology(m1), 1, 0) === Gridap.Geometry.get_faces(get_grid_topology(m0), 1, 0)
    end
    @test getany(same)
    @test get_cell_gids(model1) === get_cell_gids(model)

    # a rigid translation leaves every cell volume and corner Jacobian unchanged
    model_r = deform_model(model, p1_field(model, x -> VectorValue(0.01, 0.02)), 2)
    vols(m) = getany(map(mm -> get_cell_measure(Triangulation(mm)), local_views(m)))
    @test vols(model_r) ≈ vols(model)
    @test getany(map(corner_jacobians, local_views(model_r))) ≈ getany(map(corner_jacobians, local_views(model)))

    # the deformed model carries FE spaces and integrals: its area is the image of the square's
    Ω1 = Triangulation(model1)
    @test sum(∫(1.0)Measure(Ω1, 2)) ≈ (1 + 0.01) * (1 - 0.02) rtol = 1e-12
end

@testset "deform_model rejects invalid meshes" begin
    model = distribute_model(tagged_square(4))
    # collapse everything onto a point: cells are destroyed, must not pass
    @test_throws MeshQualityError deform_model(model, p1_field(model, x -> -x), 2)
    # mirror the mesh through x -> -x: every cell inverts, tangling detection
    # must catch it even though the areas keep their magnitude
    @test_throws MeshQualityError deform_model(model, p1_field(model, x -> VectorValue(-2x[1], 0.0)), 2)
end
