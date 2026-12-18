#############################################################################
# Mesh deformation (remeshing-free design updates)
#############################################################################
#
# The optimization needs a mesh for every design update, and the finite
# differences one for every perturbed design. Regenerating them with Gmsh costs
# a full mesh generation each, is serial, and, for unstructured meshes, does
# not preserve the mesh topology: Gmsh's unstructured meshes are not even
# deterministic.
#
# Deforming the baseline mesh instead removes all three problems:
#
#   1. no Gmsh call in the loop;
#   2. identical topology by construction, so two meshes differ only by the
#      displacement of the airfoil, not by two independent meshings;
#   3. the operator of the mesh-motion problem does not depend on the design,
#      only its Dirichlet data does, so it is assembled and factorized ONCE
#      per baseline and reused for every design.
#
# The extension is a stiffened harmonic (Laplace) problem
#
#     ∇·(μ ∇d) = 0  in Ω,   d = d_s on each side s of the airfoil,   d = 0 on the farfield
#
# with cell-wise stiffening μ = (V_max/V_cell)^χ, which makes the small
# boundary-layer cells nearly rigid so the near-wall mesh translates with the
# surface instead of absorbing all the strain. This is the standard
# Jacobian-stiffened pseudo-elastic mesh motion, in its cheapest (scalar
# Laplacian) form. The Dirichlet data d_s is given per side tag
# (`side_displacement`, SurfaceMotion.jl): airfoil_top, airfoil_bottom and
# airfoil_base move with their own surface, the far field stays.
#
# The gradient needs no mesh motion: it reads only the velocity of the surface,
# which AirfoilTools gives in closed form (`compute_gradient`). The mesh moves
# once per design update, for the next primal.
#############################################################################

"""
    MeshQualityError(msg)

A deformed mesh failed the quality check of [`deform_model`](@ref): a cell
tangled, or its volume changed too much. A design update then remeshes the
design instead (`design_model`); a perturbation for a gradient or a finite
difference is too large and must be reduced.
"""
struct MeshQualityError <: Exception
    msg::String
end
Base.showerror(io::IO, e::MeshQualityError) = print(io, "MeshQualityError: ", e.msg)

#############################################################################
# Mesh-motion operator (assembled and factorized once per baseline mesh)
#############################################################################

"The far-field groups of an airfoil mesh: the mesh does not move there."
const FARFIELD_TAGS = ("inlet", "outlet", "limits")

"""
    MeshMotionCache

Factorized stiffened-Laplacian mesh-motion operator for one baseline mesh, plus
the spaces needed to apply it. Built by [`mesh_motion_cache`](@ref) and reused
for every design of that mesh: the matrix is independent of the design, only
the Dirichlet data changes.

- `Vd`          — test space, Dirichlet on the moving tags and the far field
- `VV1`         — unconstrained order-1 vector space; its free DOFs are the mesh
                  nodes, in node order (see [`node_ordered_dofs_check`](@ref))
- `a`           — the stiffened bilinear form
- `ns`          — numerical setup (factorization) of the free-free block
- `n_nodes`     — number of mesh nodes
- `moving_tags` — the tags whose displacement is given (the sides of the
                  airfoil), in the order of the Dirichlet data
"""
struct MeshMotionCache{TV,TW,TA,TN}
    Vd::TV
    VV1::TW
    a::TA
    ns::TN
    n_nodes::Int
    moving_tags::Vector{String}
end

"""
    node_ordered_dofs_check(model, VV1, D)

Assert that the free DOFs of the unconstrained order-1 vector Lagrangian space
`VV1` are laid out as `dof = (node-1)*D + component`, i.e. that
`reshape(get_free_dof_values(...), D, :)` is exactly the mesh node-coordinate
array.

This layout is what lets the mesh-motion solution be written straight onto the
mesh nodes with no permutation. It holds for Gridap's Lagrangian spaces, but it
is an internal convention, so it is verified rather than assumed — the check is
one pass over the nodes and runs once per baseline mesh.
"""
function node_ordered_dofs_check(model, VV1, D::Int)
    node_coords = Gridap.Geometry.get_node_coordinates(Gridap.Geometry.get_grid(model))
    m0 = get_free_dof_values(interpolate_everywhere(x -> x, VV1))
    length(m0) == D * length(node_coords) || error(
        "Mesh-motion space has $(length(m0)) DOFs for $(length(node_coords)) nodes in $D dimensions; " *
        "expected a node-major order-1 Lagrangian layout.")
    M = reshape(m0, D, :)
    for (n, xc) in enumerate(node_coords)
        for c in 1:D
            isapprox(M[c, n], xc[c]; atol=1e-10) || error(
                "Gridap DOF ordering is not node-major for this mesh (node $n, component $c): " *
                "the mesh-motion node update would scatter displacements to the wrong nodes.")
        end
    end
    return length(node_coords)
end

"""
    stiffening_field(Ω, χ)

Cell-wise mesh stiffness `μ = (V_max / V_cell)^χ`: small cells (the boundary
layer) are stiff and move rigidly with the surface, large far-field cells absorb
the strain. `χ = 0` gives an unstiffened harmonic extension.
"""
function stiffening_field(Ω, χ::Float64)
    vols = get_cell_measure(Ω)
    vmax = maximum(vols)
    return CellField([(vmax / v)^χ for v in vols], Ω)
end

"""
    mesh_motion_cache(model, D, χ=1.0; moving_tags=side_tags(model), solver=LUSolver())

Assemble and factorize the mesh-motion operator of `model`: the displacement is
given on `moving_tags` (by default the sides of the airfoil, [`side_tags`](@ref))
and zero on the far field (`inlet`, `outlet`, `limits`). The result is
independent of any particular design and is meant to be built once per baseline
mesh and cached in `am.mesh_motion` (see [`mesh_motion_cache!`](@ref)).
"""
function mesh_motion_cache(model, D::Int, χ::Float64=1.0; moving_tags=side_tags(model), solver=LUSolver())
    moving_tags = String.(collect(moving_tags))
    tags = [moving_tags; collect(FARFIELD_TAGS)]
    reffe1 = ReferenceFE(lagrangian, VectorValue{D,Float64}, 1)

    Vd = TestFESpace(model, reffe1, conformity=:H1, dirichlet_tags=tags)
    VV1 = FESpace(model, reffe1; conformity=:H1)
    n_nodes = node_ordered_dofs_check(model, VV1, D)

    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)
    μ = stiffening_field(Ω, χ)
    a(d, w) = ∫(μ * (∇(d) ⊙ ∇(w)))dΩ

    # homogeneous trial space: the Dirichlet lifting is applied per design in
    # `solve_mesh_displacement`, so this matrix (and its factorization) is shared
    # by every design
    zero_disp = VectorValue(ntuple(_ -> 0.0, D))
    U0 = TrialFESpace(Vd, fill(zero_disp, length(tags)))
    A = assemble_matrix(a, U0, Vd)
    ns = numerical_setup(symbolic_setup(solver, A), A)

    return MeshMotionCache(Vd, VV1, a, ns, n_nodes, moving_tags)
end

"""
    mesh_motion_cache!(am::AirfoilModel, D, χ=1.0)

Return the [`MeshMotionCache`](@ref) of `am`, building it and storing it in
`am.mesh_motion` on first use.
"""
function mesh_motion_cache!(am::AirfoilModel, D::Int, χ::Float64=1.0)
    if isnothing(am.mesh_motion[])
        am.mesh_motion[] = mesh_motion_cache(am.problem.model, D, χ)
    end
    return am.mesh_motion[]::MeshMotionCache
end

"The Dirichlet data of the moving tags of `cache`, in their order: a function per tag (a dictionary), or one for all."
moving_data(cache::MeshMotionCache, data::AbstractDict) = [data[t] for t in cache.moving_tags]
moving_data(cache::MeshMotionCache, data) = fill(data, length(cache.moving_tags))

"""
    solve_mesh_displacement(cache::MeshMotionCache, data, D)

Extend the surface displacement into the volume by solving the cached
stiffened-Laplacian problem. `data` is the displacement of each moving tag of
`cache` (`cache.moving_tags`), a callable `x -> VectorValue` in the mesh frame:
a dictionary `tag => f` (one per side of the airfoil, as
[`deform_airfoil_mesh`](@ref) gives them), or one callable for every moving
tag. The far field stays.

Returns the displacement as an `FEFunction` on the unconstrained space
`cache.VV1`, so it carries the Dirichlet values too and can be evaluated
anywhere in Ω, the airfoil included. Only the right-hand side is assembled
here; the factorization is reused.
"""
function solve_mesh_displacement(cache::MeshMotionCache, data, D::Int)
    @unpack Vd, VV1, a, ns = cache

    zero_disp = VectorValue(ntuple(_ -> 0.0, D))
    Ug = TrialFESpace(Vd, [moving_data(cache, data); fill(zero_disp, length(FARFIELD_TAGS))])

    # dg carries the Dirichlet data with zero free values: A·d_free = -a(dg, ·).
    # Gridap has no unary minus on a DomainContribution, so the lifting is
    # assembled first and negated on the vector.
    dg = FEFunction(Ug, zeros(num_free_dofs(Ug)))
    b = assemble_vector(w -> a(dg, w), Vd)
    rmul!(b, -1)

    d_free = similar(b)
    fill!(d_free, zero(eltype(d_free)))
    solve!(d_free, ns, b)

    dh = FEFunction(Ug, d_free)
    return interpolate_everywhere(dh, VV1)
end

#############################################################################
# Applying the displacement to the mesh
#############################################################################

"""
    cell_signed_areas(model)

Signed area of every cell of a 2D first-order mesh, from the shoelace formula on
its vertices. `nothing` for meshes this cannot handle (non-2D, or cell types
other than TRI/QUAD), in which case [`deform_model`](@ref) falls back to the
volume-ratio heuristic alone.

Used to detect mesh tangling exactly: a valid deformed mesh has all signed areas
of the same sign as the baseline.
"""
function cell_signed_areas(model)
    grid = Gridap.Geometry.get_grid(model)
    num_cell_dims(grid) == 2 && num_point_dims(grid) == 2 || return nothing

    coords = Gridap.Geometry.get_node_coordinates(grid)
    cell_nodes = Gridap.Geometry.get_cell_node_ids(grid)

    areas = Vector{Float64}(undef, length(cell_nodes))
    for (c, nodes) in enumerate(cell_nodes)
        # Gridap orders QUAD nodes tensor-product-wise (00,10,01,11); the
        # shoelace formula needs them cyclic
        ring = length(nodes) == 3 ? nodes :
               length(nodes) == 4 ? nodes[[1, 2, 4, 3]] : return nothing
        s = 0.0
        for k in eachindex(ring)
            p = coords[ring[k]]
            q = coords[ring[mod1(k + 1, length(ring))]]
            s += p[1] * q[2] - q[1] * p[2]
        end
        areas[c] = 0.5 * s
    end
    return areas
end

"""
    deform_model(model, dh, D; min_volume_ratio=0.1, check_tangling=true)

Displace the nodes of `model` by the order-1 displacement field `dh` (as
returned by [`solve_mesh_displacement`](@ref)) and return the deformed
`DiscreteModel`. Topology, cell types and the face labeling are shared with the
baseline, so the deformed model has exactly the same DOF layout — which is what
makes the DOF-wise mesh velocity `(m1 - m0)/δ` meaningful.

Mesh validity is checked before the deformed model is returned:

- 2D TRI/QUAD meshes: every cell must keep the sign of its signed area
  (exact tangling detection);
- always: no cell may shrink below `min_volume_ratio` of its baseline volume,
  nor grow beyond `1/min_volume_ratio`.

An invalid deformation throws a [`MeshQualityError`](@ref) rather than silently
producing a garbage sensitivity. If a legitimate design step trips it, the
displacement is too large for a single extension: reduce the step, or remesh
(a design update does, `design_model`).
"""
function deform_model(model, dh, D::Int; min_volume_ratio::Float64=0.1, check_tangling::Bool=true)
    grid = Gridap.Geometry.get_grid(model)
    node_coords = Gridap.Geometry.get_node_coordinates(grid)

    disp = reshape(get_free_dof_values(dh), D, :)
    size(disp, 2) == length(node_coords) || error(
        "Displacement field has $(size(disp,2)) nodes, mesh has $(length(node_coords))")

    new_coords = [node_coords[n] + VectorValue(ntuple(c -> disp[c, n], D))
                  for n in eachindex(node_coords)]

    new_grid = Gridap.Geometry.UnstructuredGrid(
        new_coords,
        Gridap.Geometry.get_cell_node_ids(grid),
        Gridap.Geometry.get_reffes(grid),
        Gridap.Geometry.get_cell_type(grid),
        Gridap.Geometry.OrientationStyle(grid))

    topo = Gridap.Geometry.get_grid_topology(model)
    new_topo = Gridap.Geometry.UnstructuredGridTopology(
        new_grid,
        Gridap.Geometry.get_faces(topo, num_cell_dims(topo), 0),
        Gridap.Geometry.get_vertex_node(model))

    new_model = Gridap.Geometry.UnstructuredDiscreteModel(
        new_grid, new_topo, get_face_labeling(model))

    validate_deformed_model(model, new_model, min_volume_ratio, check_tangling)

    return new_model
end

"Raise if the deformed mesh is tangled or severely distorted relative to the baseline."
function validate_deformed_model(model0, model1, min_volume_ratio::Float64, check_tangling::Bool)
    if check_tangling
        a0 = cell_signed_areas(model0)
        a1 = cell_signed_areas(model1)
        if !isnothing(a0) && !isnothing(a1)
            tangled = findall(i -> sign(a1[i]) != sign(a0[i]), eachindex(a0))
            isempty(tangled) || throw(MeshQualityError(
                "Mesh deformation tangled $(length(tangled)) cell(s) (first: cell $(first(tangled))): " *
                "the surface displacement is too large for a single harmonic extension."))
        end
    end

    v0 = get_cell_measure(Triangulation(model0))
    v1 = get_cell_measure(Triangulation(model1))
    ratios = v1 ./ v0
    lo, hi = extrema(ratios)
    (lo >= min_volume_ratio && hi <= 1 / min_volume_ratio) || throw(MeshQualityError(
        "Mesh deformation distorted cell volumes by a factor in [$(round(lo, digits=4)), " *
        "$(round(hi, digits=4))], outside the accepted " *
        "[$min_volume_ratio, $(1/min_volume_ratio)]: reduce the design step or remesh."))

    return nothing
end

#############################################################################
# Entry point
#############################################################################

"""
    mesh_displacement(am0, ap1, simcase; from=am0.airfoil, χ=1.0) -> dh

The displacement of the mesh of `am0` that takes its airfoil from `from` to `ap1`
(`AirfoilPoints`, physical coordinates before the rotation by the angle of attack,
as `airfoil_points(design)`): each side of the airfoil (its mesh tag) moves with its
own surface ([`side_displacement`](@ref)), the far field stays, and the
stiffened-Laplacian extension fills the volume. An `FEFunction` on the order-1
vector space of the mesh, valid over all of Ω, the airfoil included.

`from` is the airfoil the mesh is of, unless the displacement is wanted between two
other airfoils on this mesh (the velocity of a design parameter at another design,
[`IteratorTools.mesh_motion_gradient`](@ref)). The mesh needs the side tags of
AirfoilGmsh: a mesh with only `airfoil` throws, since sides never come from
coordinates.

The mesh-motion operator is cached on `am0` after the first call: every
displacement of this mesh shares one assembly and one factorization.
"""
function mesh_displacement(am0::AirfoilModel, ap1::AirfoilPoints, simcase::Airfoil;
    from::AirfoilPoints=am0.airfoil, χ::Float64=1.0)
    D = space_dim(simcase)
    D == 2 || throw(ArgumentError(
        "the mesh motion is 2D only until phase 7: on a 3D extruded mesh, the periodic copies of a node " *
        "must move together and the tangling check needs signed volumes. The surface displacement itself " *
        "(side_displacement) is dimension-generic."))

    cache = mesh_motion_cache!(am0, D, χ)
    AoA = angle_of_attack(simcase)
    data = Dict(tag => side_displacement(from, ap1, tag, AoA, D) for tag in cache.moving_tags)
    return solve_mesh_displacement(cache, data, D)
end

"""
    deform_airfoil_mesh(am0, ap1, simcase; χ=1.0, min_volume_ratio=0.1) -> (model1, dh)

Deform the mesh of `am0` so that its airfoil follows the change from `am0.airfoil`
to the airfoil `ap1` (`AirfoilPoints`, physical coordinates before the rotation by
the angle of attack, as `airfoil_points(design)`), with the displacement of each
side given on its mesh tag ([`mesh_displacement`](@ref)). Returns:

- `model1`: the deformed `DiscreteModel`, topologically identical to the mesh of
  `am0`, with the same tags; `AirfoilModel(ap1, model1, simcase)` is the model of `ap1`;
- `dh`: the displacement, an `FEFunction` valid over all of Ω.

A deformed mesh that fails the quality check throws a [`MeshQualityError`](@ref).
"""
function deform_airfoil_mesh(am0::AirfoilModel, ap1::AirfoilPoints, simcase::Airfoil;
    χ::Float64=1.0, min_volume_ratio::Float64=0.1)
    dh = mesh_displacement(am0, ap1, simcase; χ)
    model1 = deform_model(am0.problem.model, dh, space_dim(simcase); min_volume_ratio=min_volume_ratio)
    return model1, dh
end
