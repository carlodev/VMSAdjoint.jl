#############################################################################
# Mesh deformation (remeshing-free design updates), on the distributed model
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
#      displacement of the airfoil, not by two independent meshings; and the
#      same cells on every part, so the previous design's per-rank field files
#      warm-start the next primal;
#   3. the operator of the mesh-motion problem does not depend on the design,
#      only its Dirichlet data does, so it is assembled ONCE per baseline and
#      reused for every design.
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
# Phase 5: the model is distributed. The matrix is assembled on the distributed
# model and solved with PETSc (CG and GAMG, prefix `mesh_`), inside the
# design's PETSc session; no PETSc object is kept between solves (one PETSc
# session per design). Each part moves the nodes of its local model, ghost
# cells included, from the cell values of the displacement, and keeps its
# topology and face labeling.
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
difference is too large and must be reduced. Raised on every rank (the check
reduces over the ranks first).
"""
struct MeshQualityError <: Exception
    msg::String
end
Base.showerror(io::IO, e::MeshQualityError) = print(io, "MeshQualityError: ", e.msg)

#############################################################################
# Mesh-motion operator (assembled once per baseline mesh)
#############################################################################

"The far-field groups of an airfoil mesh: the mesh does not move there."
const FARFIELD_TAGS = ("inlet", "outlet", "limits")

"Options prefix of the PETSc solver of the mesh motion: its options start with `-mesh_` (`AdjointSolverParameters.mesh_petsc_options`)."
const MESH_PETSC_PREFIX = "mesh_"

function mesh_kspsetup(ksp)
    GridapPETSc.@check_error_code GridapPETSc.PETSC.KSPSetOptionsPrefix(ksp[], MESH_PETSC_PREFIX)
    GridapPETSc.@check_error_code GridapPETSc.PETSC.KSPSetFromOptions(ksp[])
end

"""
    MeshMotionCache

The stiffened-Laplacian mesh-motion operator of one baseline mesh, assembled on
its distributed model, plus the spaces needed to apply it. Built by
[`mesh_motion_cache`](@ref) and reused for every design of that mesh: the
matrix is independent of the design, only the Dirichlet data changes. It holds
no PETSc object: the solver is set up per solve, in the design's PETSc session.

- `Vd`          — order-1 vector test space, Dirichlet on the moving tags and
                  the far field
- `a`           — the stiffened bilinear form
- `A`           — its matrix on the homogeneous trial space (a `PSparseMatrix`)
- `moving_tags` — the tags whose displacement is given (the sides of the
                  airfoil), in the order of the Dirichlet data
"""
struct MeshMotionCache{TV,TA,TM}
    Vd::TV
    a::TA
    A::TM
    moving_tags::Vector{String}
end

"""
    stiffening_field(Ω, χ)

Collective. Cell-wise mesh stiffness `μ = (V_max / V_cell)^χ` on the distributed
triangulation `Ω`, `V_max` the largest cell over all parts: small cells (the
boundary layer) are stiff and move rigidly with the surface, large far-field
cells absorb the strain. `χ = 0` gives an unstiffened harmonic extension.
"""
function stiffening_field(Ω, χ::Float64)
    vols = map(get_cell_measure, local_views(Ω))
    vmax = global_max(getany(map(v -> maximum(v; init=0.0), vols)))
    return CellField(map(v -> [(vmax / x)^χ for x in v], vols), Ω)
end

"""
    mesh_motion_cache(model, D, χ=1.0; moving_tags=side_tags(model))

Collective. Assemble the mesh-motion operator of the distributed `model`: the
displacement is given on `moving_tags` (by default the sides of the airfoil,
[`side_tags`](@ref)) and zero on the far field (`inlet`, `outlet`, `limits`).
The result is independent of any particular design and is meant to be built
once per baseline mesh and cached in `am.mesh_motion` (see
[`mesh_motion_cache!`](@ref)). No PETSc object: it can outlive the session.
"""
function mesh_motion_cache(model, D::Int, χ::Float64=1.0; moving_tags=side_tags(model))
    moving_tags = String.(collect(moving_tags))
    tags = [moving_tags; collect(FARFIELD_TAGS)]
    reffe1 = ReferenceFE(lagrangian, VectorValue{D,Float64}, 1)
    Vd = TestFESpace(model, reffe1, conformity=:H1, dirichlet_tags=tags)

    Ω = Triangulation(model)
    dΩ = Measure(Ω, 2)
    μ = stiffening_field(Ω, χ)
    a(d, w) = ∫(μ * (∇(d) ⊙ ∇(w)))dΩ

    # homogeneous trial space: the Dirichlet lifting is applied per design in
    # `solve_mesh_displacements`, so this matrix is shared by every design
    U0 = TrialFESpace(Vd, fill(zero(VectorValue{D,Float64}), length(tags)))
    A = assemble_matrix(a, U0, Vd)
    return MeshMotionCache(Vd, a, A, moving_tags)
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
    solve_mesh_displacements(cache::MeshMotionCache, datas, D) -> Vector of FEFunctions
    solve_mesh_displacement(cache::MeshMotionCache, data, D) -> FEFunction

Collective; in a PETSc session (`with_petsc`). Extend surface displacements into
the volume by solving the cached stiffened-Laplacian problem with PETSc (CG and
GAMG by default, the options of the prefix `mesh_`), one setup for all of
`datas`. Each `data` is the displacement of each moving tag of `cache`
(`cache.moving_tags`), a callable `x -> VectorValue` in the mesh frame: a
dictionary `tag => f` (one per side of the airfoil, as
[`deform_airfoil_mesh`](@ref) gives them), or one callable for every moving tag.
The far field stays.

Each displacement is an `FEFunction` of the order-1 space with the Dirichlet
data, so it can be evaluated anywhere in Ω, the airfoil included. The PETSc
solver and matrix are destroyed before returning.
"""
function solve_mesh_displacements(cache::MeshMotionCache, datas::AbstractVector, D::Int)
    GridapPETSc.Initialized() || error(
        "the mesh motion solves with PETSc: run it inside a PETSc session, `with_petsc(solverp) do ... end` " *
        "(one per design), whose options include AdjointSolverParameters.mesh_petsc_options")
    (; Vd, a, A) = cache
    zero_disp = zero(VectorValue{D,Float64})
    solver = GridapPETSc.PETScLinearSolver(mesh_kspsetup)
    ns = numerical_setup(symbolic_setup(solver, A), A)
    dhs = map(datas) do data
        Ug = TrialFESpace(Vd, [moving_data(cache, data); fill(zero_disp, length(FARFIELD_TAGS))])
        # dg carries the Dirichlet data with zero free values: A·d_free = -a(dg, ·).
        # Gridap has no unary minus on a DomainContribution, so the lifting is
        # assembled first and negated on the vector.
        dg = FEFunction(Ug, zero_free_values(Ug))
        b = negate!(assemble_vector(w -> a(dg, w), Vd))
        x = allocate_in_domain(A)
        fill!(x, zero(eltype(x)))
        solve!(x, ns, b)
        FEFunction(Ug, x)
    end
    GridapPETSc.Finalize(ns)
    GridapPETSc.Finalize(ns.B)
    GridapPETSc.@check_error_code GridapPETSc.PETSC.PetscObjectRegisterDestroyAll()
    return dhs
end

solve_mesh_displacement(cache::MeshMotionCache, data, D::Int) = only(solve_mesh_displacements(cache, [data], D))

"`-b`, in place: the local values of every part (a distributed vector has no scalar indexing)."
negate!(b::PVector) = (map(v -> rmul!(v, -1), partition(b)); b)
negate!(b::AbstractVector) = rmul!(b, -1)

#############################################################################
# Applying the displacement to the mesh
#############################################################################

"""
    node_displacements(model, dh, D) -> Matrix (D × nodes)

The displacement of every node of the serial (local) model `model`, from the cell
values of the order-1 vector field `dh` on it: each cell writes the values of its
degrees of freedom to its nodes, through the Lagrangian element's DOF-to-node and
DOF-to-component maps, so no global DOF numbering is assumed. Dimension-generic;
the grid must be of order 1 (its nodes are the vertices).
"""
function node_displacements(model, dh, D::Int)
    grid = get_grid(model)
    cell_nodes = get_cell_node_ids(grid)
    reffes = get_reffes(grid)
    maps = map(reffes) do r
        Gridap.ReferenceFEs.get_order(r) == 1 ||
            error("the mesh motion needs a mesh of order 1 (nodes at the vertices), got order $(Gridap.ReferenceFEs.get_order(r))")
        fe = Gridap.ReferenceFEs.LagrangianRefFE(VectorValue{D,Float64}, Gridap.ReferenceFEs.get_polytope(r), 1)
        (Gridap.ReferenceFEs.get_dof_to_node(fe), Gridap.ReferenceFEs.get_dof_to_comp(fe))
    end
    ctypes = get_cell_type(grid)
    cell_vals = get_cell_dof_values(dh)
    d = zeros(D, num_nodes(grid))
    cn, cv = Gridap.Arrays.array_cache(cell_nodes), Gridap.Arrays.array_cache(cell_vals)
    for c in 1:length(cell_nodes)
        nodes = Gridap.Arrays.getindex!(cn, cell_nodes, c)
        vals = Gridap.Arrays.getindex!(cv, cell_vals, c)
        dof_node, dof_comp = maps[ctypes[c]]
        for j in eachindex(vals)
            d[dof_comp[j], nodes[dof_node[j]]] = vals[j]
        end
    end
    return d
end

"""
    displaced_model(model, d) -> UnstructuredDiscreteModel

The serial (local) model `model` with every node moved by the column of `d` (D ×
nodes, [`node_displacements`](@ref)): the same cells, reference elements,
topology (its connectivity tables, so the face numbering and the face labeling
stay valid) and labels; only the coordinates of the nodes and vertices change.
"""
function displaced_model(model, d::AbstractMatrix)
    D = size(d, 1)
    grid = get_grid(model)
    X = get_node_coordinates(grid)
    size(d, 2) == length(X) || error("displacement of $(size(d, 2)) nodes for a mesh of $(length(X))")
    new_X = [X[n] + VectorValue(ntuple(k -> d[k, n], D)) for n in eachindex(X)]
    new_grid = UnstructuredGrid(new_X, get_cell_node_ids(grid), get_reffes(grid), get_cell_type(grid),
                                OrientationStyle(grid))
    topo = UnstructuredGridTopology(get_grid_topology(model))
    new_topo = UnstructuredGridTopology(new_X[get_vertex_node(model)], topo.n_m_to_nface_to_mfaces,
                                        topo.cell_type, topo.polytopes, topo.orientation_style)
    return UnstructuredDiscreteModel(new_grid, new_topo, get_face_labeling(model))
end

"""
    deform_model(model, dh, D; min_volume_ratio=0.1, check_tangling=true)

Collective. Displace the nodes of the distributed `model` by the order-1
displacement field `dh` (as returned by [`solve_mesh_displacement`](@ref)) and
return the deformed distributed model. Each part moves the nodes of its local
model, ghost cells included (`dh` is consistent); topology, cell types, face
labeling and cell partition are those of the baseline, so the deformed model
has exactly the same DOF layout on every part.

Mesh validity is checked before the deformed model is returned, over all parts:

- every cell must keep the sign of its Jacobian determinant at each of its
  corners (exact tangling detection for simplices, and folding of
  quadrilaterals and hexahedra), in 2D and 3D;
- no cell may shrink below `min_volume_ratio` of its baseline volume, nor grow
  beyond `1/min_volume_ratio`.

An invalid deformation throws a [`MeshQualityError`](@ref) on every rank rather
than silently producing a garbage sensitivity. If a legitimate design step
trips it, the displacement is too large for a single extension: reduce the
step, or remesh (a design update does, `design_model`).
"""
function deform_model(model::DistributedDiscreteModel, dh, D::Int; min_volume_ratio::Float64=0.1,
                      check_tangling::Bool=true)
    models = map(local_views(model), local_views(dh)) do m, dhl
        displaced_model(m, node_displacements(m, dhl, D))
    end
    new_model = GridapDistributed.GenericDistributedDiscreteModel(models, get_cell_gids(model))
    validate_deformed_model(model, new_model, min_volume_ratio, check_tangling)
    return new_model
end

"""
    corner_jacobians(model) -> Vector{Vector{Float64}}

The determinant of the Jacobian of the geometric map of every cell of the serial
(local) model `model` at each corner of its reference cell: one value for a
linear simplex, one per corner for a quadrilateral or a hexahedron. Any
dimension, any cell type of Gridap. Its sign is the orientation of the cell.
"""
function corner_jacobians(model)
    grid = get_grid(model)
    corners = [Gridap.ReferenceFEs.get_vertex_coordinates(Gridap.ReferenceFEs.get_polytope(r)) for r in get_reffes(grid)]
    cell_corners = Gridap.Arrays.CompressedArray(corners, get_cell_type(grid))
    ∇maps = lazy_map(Gridap.Arrays.Broadcasting(∇), get_cell_map(grid))
    J = lazy_map(Gridap.Arrays.evaluate, ∇maps, cell_corners)
    return [map(det, Jc) for Jc in J]
end

"Raise, on every rank, if the deformed mesh is tangled or severely distorted relative to the baseline."
function validate_deformed_model(model0, model1, min_volume_ratio::Float64, check_tangling::Bool)
    stats = map(local_views(model0), local_views(model1), partition(get_cell_gids(model0))) do m0, m1, ids
        own = own_to_local(ids)
        ntangled, first_bad = 0, 0
        if check_tangling
            j0, j1 = corner_jacobians(m0), corner_jacobians(m1)
            for c in own
                # a corner whose determinant changed sign or vanished
                if any(k -> !(j1[c][k] * j0[c][k] > 0), eachindex(j0[c]))
                    ntangled += 1
                    first_bad == 0 && (first_bad = local_to_global(ids)[c])
                end
            end
        end
        v0 = get_cell_measure(Triangulation(m0))
        v1 = get_cell_measure(Triangulation(m1))
        lo, hi = Inf, -Inf
        for c in own
            r = v1[c] / v0[c]
            lo, hi = min(lo, r), max(hi, r)
        end
        (ntangled, first_bad, lo, hi)
    end
    nt, fb, lo, hi = getany(stats)
    ntangled, first_bad = global_sum(nt), global_max(fb)
    lo, hi = global_min(lo), global_max(hi)

    ntangled == 0 || throw(MeshQualityError(
        "Mesh deformation tangled $ntangled cell(s) (one of them: cell $first_bad): " *
        "the surface displacement is too large for a single harmonic extension."))
    (lo >= min_volume_ratio && hi <= 1 / min_volume_ratio) || throw(MeshQualityError(
        "Mesh deformation distorted cell volumes by a factor in [$(round(lo, digits=4)), " *
        "$(round(hi, digits=4))], outside the accepted " *
        "[$min_volume_ratio, $(1/min_volume_ratio)]: reduce the design step or remesh."))
    return nothing
end

#############################################################################
# Entry points
#############################################################################

"""
    mesh_displacement(am0, ap1, simcase; from=am0.airfoil, χ=1.0) -> dh
    mesh_displacements(am0, aps, simcase; from=am0.airfoil, χ=1.0) -> [dh...]

Collective; in a PETSc session. The displacement of the mesh of `am0` that takes
its airfoil from `from` to `ap1` (`AirfoilPoints`, physical coordinates before the
rotation by the angle of attack, as `airfoil_points(design)`): each side of the
airfoil (its mesh tag) moves with its own surface ([`side_displacement`](@ref)),
the far field stays, and the stiffened-Laplacian extension fills the volume. An
`FEFunction` on the order-1 vector space of the mesh, valid over all of Ω, the
airfoil included. `mesh_displacements` solves for each airfoil of `aps` with one
setup of the solver.

`from` is the airfoil the mesh is of, unless the displacement is wanted between two
other airfoils on this mesh (the velocity of a design parameter at another design,
[`IteratorTools.mesh_motion_gradient`](@ref)). The mesh needs the side tags of
AirfoilGmsh: a mesh with only `airfoil` throws, since sides never come from
coordinates.

The mesh-motion operator is cached on `am0` after the first call: every
displacement of this mesh shares one assembly.
"""
function mesh_displacements(am0::AirfoilModel, aps::AbstractVector{<:AirfoilPoints}, simcase::Airfoil;
    from::AirfoilPoints=am0.airfoil, χ::Float64=1.0)
    D = space_dim(simcase)
    D == 2 || throw(ArgumentError(
        "the mesh motion is 2D only until phase 7: on a 3D extruded mesh, the periodic copies of a node " *
        "must move together. The surface displacement (side_displacement) and the quality check are " *
        "dimension-generic."))

    cache = mesh_motion_cache!(am0, D, χ)
    AoA = angle_of_attack(simcase)
    datas = [Dict(tag => side_displacement(from, ap1, tag, AoA, D) for tag in cache.moving_tags) for ap1 in aps]
    return solve_mesh_displacements(cache, datas, D)
end

mesh_displacement(am0::AirfoilModel, ap1::AirfoilPoints, simcase::Airfoil; kwargs...) =
    only(mesh_displacements(am0, [ap1], simcase; kwargs...))

"""
    deform_airfoil_mesh(am0, ap1, simcase; χ=1.0, min_volume_ratio=0.1) -> (model1, dh)

Collective; in a PETSc session. Deform the mesh of `am0` so that its airfoil follows
the change from `am0.airfoil` to the airfoil `ap1` (`AirfoilPoints`, physical
coordinates before the rotation by the angle of attack, as `airfoil_points(design)`),
with the displacement of each side given on its mesh tag ([`mesh_displacement`](@ref)).
Returns:

- `model1`: the deformed distributed model, topologically identical to the mesh of
  `am0`, with the same tags and partition; `AirfoilModel(ap1, model1, simcase)` is the
  model of `ap1`;
- `dh`: the displacement, an `FEFunction` valid over all of Ω.

A deformed mesh that fails the quality check throws a [`MeshQualityError`](@ref).
"""
function deform_airfoil_mesh(am0::AirfoilModel, ap1::AirfoilPoints, simcase::Airfoil;
    χ::Float64=1.0, min_volume_ratio::Float64=0.1)
    dh = mesh_displacement(am0, ap1, simcase; χ)
    model1 = deform_model(am0.problem.model, dh, space_dim(simcase); min_volume_ratio=min_volume_ratio)
    return model1, dh
end
