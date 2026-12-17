#############################################################################
# From an airfoil and its mesh to an AirfoilModel
#############################################################################
#
# Every way in ends in one AirfoilModel constructor, and every mesh file in one
# reader, `read_mesh`:
#
#   design or AirfoilPoints ── mesh_airfoil (AirfoilGmsh) ──► .msh ─┐
#   .geo file ─────────────────── read_mesh ◄── .msh file ◄─────────┘
#                                     │
#   DiscreteModel (e.g. deformed) ────┴──► AirfoilModel(airfoil, model, case)
#
# Gmsh runs and files are read in this file only, so phase 5 puts them on MAIN
# here.
#############################################################################

"An airfoil as VA takes it: an AirfoilTools design, or its points."
const AirfoilInput = Union{AirfoilDesign,AirfoilPoints}

"The groups every airfoil mesh needs: the airfoil and the far field."
const REQUIRED_TAGS = ("airfoil", "inlet", "outlet", "limits")

"The sides of the airfoil, as AirfoilGmsh tags them; `airfoil_base` only on a blunt trailing edge."
const SIDE_TAGS = ("airfoil_top", "airfoil_bottom", "airfoil_base")

"""
    side_tags(model) -> Vector{String}

The sides of the airfoil in `model`, from its tags: `airfoil_top`, `airfoil_bottom` and, on a blunt trailing edge,
`airfoil_base`, as AirfoilGmsh writes them; together they make up `airfoil`. A mesh without them (made before
AirfoilGmsh) has the one side `airfoil`. Sides never come from coordinates or normals.
"""
function side_tags(model)
    tags = get_face_labeling(model).tag_to_name
    sides = [t for t in SIDE_TAGS if t in tags]
    return isempty(sides) ? ["airfoil"] : sides
end

"""
    airfoil_mesh(case) -> AirfoilMesh

The [`AirfoilMesh`](@ref) of the flow case `case`, which VA requires as its `MeshParameters` mesh information.
"""
function airfoil_mesh(case::Airfoil)
    m = mesh_params(case).meshinfo
    m isa AirfoilMesh || throw(ArgumentError("VMSAdjoint needs an AirfoilMesh as the case's mesh information, " *
                                             "got $(nameof(typeof(m)))"))
    return m
end

"""
    mesh_airfoil(airfoil, mesh::AirfoilMesh; name = "airfoil") -> msh

Mesh `airfoil` (a design or `AirfoilPoints`) with AirfoilGmsh: write `<folder>/<name>_<D>D[_hybrid].geo` with the
options of `mesh`, mesh it into the `.msh` next to it, and return the path of the `.msh`.
"""
function mesh_airfoil(airfoil::AirfoilInput, m::AirfoilMesh; name::AbstractString = "airfoil")
    options = m.sizes === nothing ? (m.divisions, m.domain, m.boundary_layer) :
              (m.divisions, m.domain, m.boundary_layer, m.sizes)
    geo = create_geofile(airfoil, options...; dir = m.folder, name)
    return AirfoilGmsh.create_msh(geo)
end

"""
    read_mesh(file, case; max_cells = 1_500_000) -> DiscreteModel

The one place where VA reads a mesh. A `.msh` file is read with GridapGmsh as it is: it must be a mesh at the angle
of attack of `case`. A `.geo` file written by AirfoilGmsh (possibly edited in Gmsh) is first meshed with AirfoilGmsh,
into the `.msh` next to it, with its parameter `AoA` set to the case's angle of attack.

`max_cells` guards against a runaway density, as with a Gmsh version whose size fields behave differently.
`AirfoilModel` checks the rest ([`check_airfoil_model`](@ref)).
"""
function read_mesh(file::AbstractString, case::Airfoil; max_cells::Integer = 1_500_000)
    isfile(file) || throw(ArgumentError("no such mesh file: $file"))
    ext = lowercase(splitext(file)[2])
    msh = ext == ".msh" ? file :
          ext == ".geo" ? AirfoilGmsh.create_msh(file; params = Dict("AoA" => angle_of_attack(case))) :
          throw(ArgumentError("a mesh file is a .geo (AirfoilGmsh) or a .msh, got $file"))
    model = GmshDiscreteModel(msh)
    ncells = num_cells(model)
    ncells <= max_cells || error(
        "the mesh $msh has $ncells cells (> max_cells = $max_cells). This usually means that the Gmsh version " *
        "differs from the one the sizes were chosen for (check `gmsh.option.getString(\"General.Version\")`). " *
        "Raise `max_cells` only if the density is intended.")
    return model
end

"""
    check_airfoil_model(model, case)

Check that `model` is a mesh for `case`: it has the dimension of the case, the groups `airfoil`, `inlet`, `outlet`
and `limits`, and sides ([`side_tags`](@ref)) that make up the airfoil.
"""
function check_airfoil_model(model, case::Airfoil)
    D, d = space_dim(case), num_cell_dims(model)
    d == D || throw(ArgumentError("the mesh is $(d)D and the case $(D)D: set DomainInfo(dimension = $D) in the " *
                                  "AirfoilMesh, or the case's dimension"))
    tags = get_face_labeling(model).tag_to_name
    missing_tags = [t for t in REQUIRED_TAGS if t ∉ tags]
    isempty(missing_tags) || throw(ArgumentError("the mesh lacks the groups $(join(missing_tags, ", ")); " *
                                                 "an airfoil mesh has $(join(REQUIRED_TAGS, ", ")) (AirfoilGmsh)"))
    sides = side_tags(model)
    measure(tag) = sum(get_cell_measure(BoundaryTriangulation(model; tags = tag)))
    total, parts = measure("airfoil"), sum(measure, sides)
    isapprox(parts, total; rtol = 1e-10) || throw(ArgumentError(
        "the sides $(join(sides, ", ")) of the mesh measure $parts, the airfoil $total: the sides must make up the airfoil"))
    return nothing
end

"""
    AirfoilModel(airfoil, case; name = "airfoil")
    AirfoilModel(airfoil, mesh, case)

The [`AirfoilModel`](@ref) of `airfoil`, an AirfoilTools design or `AirfoilPoints`, for the flow case `case`, whose
mesh information is an [`AirfoilMesh`](@ref). The mesh is:
- omitted: `airfoil` is meshed with AirfoilGmsh, with the options of the case's `AirfoilMesh`, into
  `<folder>/<name>_2D[_hybrid].geo` and `.msh` ([`mesh_airfoil`](@ref));
- a `.geo` file written by AirfoilGmsh: meshed at the case's angle of attack;
- a `.msh` file: read as it is; it must be a mesh of `airfoil` at the case's angle of attack;
- a Gridap `DiscreteModel` of `airfoil`, such as a deformed mesh (`deform_airfoil_mesh`): used as it is.

Every file goes through [`read_mesh`](@ref), the one place where VA reads a mesh. The sides of the airfoil come from
the mesh tags ([`side_tags`](@ref)); the points of the airfoil come from `airfoil`, never from the mesh.
"""
AirfoilModel(airfoil::AirfoilInput, case::Airfoil; name::AbstractString = "airfoil") =
    AirfoilModel(airfoil, mesh_airfoil(airfoil, airfoil_mesh(case); name), case)

AirfoilModel(d::AirfoilDesign, mesh, case::Airfoil) = AirfoilModel(airfoil_points(d), mesh, case)

AirfoilModel(ap::AirfoilPoints, file::AbstractString, case::Airfoil) = AirfoilModel(ap, read_mesh(file, case), case)

function AirfoilModel(ap::AirfoilPoints, model::DiscreteModel, case::Airfoil)
    check_airfoil_model(model, case)
    return AirfoilModel(ap, AdjFEProblem(model, case), Ref{Any}(nothing))
end
