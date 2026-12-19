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
# Gmsh runs and files are read in this file only, on MAIN (phase 5): the serial
# model read there is distributed over the parts (`va_parts`, one per MPI
# process) by SVMS's `distribute_serial_model`, which sends each part its local
# model. Every model VA works on is distributed; a serial run is one part.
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
function side_tags(model::DiscreteModel)
    tags = get_face_labeling(model).tag_to_name
    sides = [t for t in SIDE_TAGS if t in tags]
    return isempty(sides) ? ["airfoil"] : sides
end

# Every part has the face labeling of the serial model, with the same tag names.
side_tags(model::DistributedDiscreteModel) = side_tags(getany(local_views(model)))

"""
    distribute_model(smodel) -> DistributedDiscreteModel

Collective. The serial model `smodel` distributed over VA's parts (`va_parts`, one per MPI process): SVMS's
`distribute_serial_model`, METIS partition of the cells (as GridapGmsh), local models detached from `smodel`. Only
MAIN's `smodel` is used; the other ranks may pass `nothing`. On one part the local model has the cells of `smodel`, in
their order.
"""
distribute_model(smodel) = distribute_serial_model(va_parts(), smodel)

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

Collective. Mesh `airfoil` (a design or `AirfoilPoints`) with AirfoilGmsh, on MAIN only: write
`<folder>/<name>_<D>D[_hybrid].geo` with the options of `mesh`, mesh it into the `.msh` next to it, and return the
path of the `.msh` on every rank.
"""
function mesh_airfoil(airfoil::AirfoilInput, m::AirfoilMesh; name::AbstractString = "airfoil")
    options = m.sizes === nothing ? (m.divisions, m.domain, m.boundary_layer) :
              (m.divisions, m.domain, m.boundary_layer, m.sizes)
    return on_main() do
        geo = create_geofile(airfoil, options...; dir = m.folder, name)
        AirfoilGmsh.create_msh(geo)
    end
end

"""
    read_mesh(file, case; max_cells = 1_500_000) -> DistributedDiscreteModel

Collective. The one place where VA reads a mesh, on MAIN only: a `.msh` file is read with GridapGmsh as it is: it
must be a mesh at the angle of attack of `case`. A `.geo` file written by AirfoilGmsh (possibly edited in Gmsh) is
first meshed with AirfoilGmsh, into the `.msh` next to it, with its parameter `AoA` set to the case's angle of
attack. The model is then distributed over the parts ([`distribute_model`](@ref)). An error on MAIN is raised on every
rank.

`max_cells` guards against a runaway density, as with a Gmsh version whose size fields behave differently.
`AirfoilModel` checks the rest ([`check_airfoil_model`](@ref)).
"""
function read_mesh(file::AbstractString, case::Airfoil; max_cells::Integer = 1_500_000)
    smodel = on_main_only() do
        read_serial_mesh(file, case; max_cells)
    end
    return distribute_model(smodel)
end

# The serial model of a mesh file, on MAIN (`read_mesh`).
function read_serial_mesh(file::AbstractString, case::Airfoil; max_cells::Integer)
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
and `limits`, and sides ([`side_tags`](@ref)) that make up the airfoil. A serial or a distributed model; for a
distributed one the check is collective (the measures are global sums), so every rank raises the same error.
"""
function check_airfoil_model(model, case::Airfoil)
    D, d = space_dim(case), num_cell_dims(model)
    d == D || throw(ArgumentError("the mesh is $(d)D and the case $(D)D: set DomainInfo(dimension = $D) in the " *
                                  "AirfoilMesh, or the case's dimension"))
    tags = tag_names(model)
    missing_tags = [t for t in REQUIRED_TAGS if t ∉ tags]
    isempty(missing_tags) || throw(ArgumentError("the mesh lacks the groups $(join(missing_tags, ", ")); " *
                                                 "an airfoil mesh has $(join(REQUIRED_TAGS, ", ")) (AirfoilGmsh)"))
    sides = side_tags(model)
    measure(tag) = boundary_measure(model, tag)
    total, parts = measure("airfoil"), sum(measure, sides)
    isapprox(parts, total; rtol = 1e-10) || throw(ArgumentError(
        "the sides $(join(sides, ", ")) of the mesh measure $parts, the airfoil $total: the sides must make up the airfoil"))
    return nothing
end

"""
    boundary_measure(model, tag) -> Float64

The measure (length in 2D, area in 3D) of the faces of `model` with the tag `tag`. Collective for a distributed model:
each face counted once (a distributed `BoundaryTriangulation` has no ghost faces), summed over the parts.
"""
boundary_measure(model::DiscreteModel, tag) = sum(get_cell_measure(BoundaryTriangulation(model; tags = tag)); init = 0.0)
boundary_measure(model::DistributedDiscreteModel, tag) =
    global_sum(getany(map(Γ -> sum(get_cell_measure(Γ); init = 0.0), local_views(BoundaryTriangulation(model; tags = tag)))))

tag_names(model::DiscreteModel) = get_face_labeling(model).tag_to_name
tag_names(model::DistributedDiscreteModel) = tag_names(getany(local_views(model)))

"""
    AirfoilModel(airfoil, case; name = "airfoil")
    AirfoilModel(airfoil, mesh, case)

The [`AirfoilModel`](@ref) of `airfoil`, an AirfoilTools design or `AirfoilPoints`, for the flow case `case`, whose
mesh information is an [`AirfoilMesh`](@ref). The mesh is:
- omitted: `airfoil` is meshed with AirfoilGmsh, with the options of the case's `AirfoilMesh`, into
  `<folder>/<name>_2D[_hybrid].geo` and `.msh` ([`mesh_airfoil`](@ref));
- a `.geo` file written by AirfoilGmsh: meshed at the case's angle of attack;
- a `.msh` file: read as it is; it must be a mesh of `airfoil` at the case's angle of attack;
- a distributed model of `airfoil`, such as a deformed mesh (`deform_airfoil_mesh`): used as it is;
- a serial Gridap `DiscreteModel` (built in memory): distributed first ([`distribute_model`](@ref)).

Collective. Every file goes through [`read_mesh`](@ref), the one place where VA reads a mesh, on MAIN. The model is
distributed over the parts, one per MPI process (`va_parts`). The sides of the airfoil come from the mesh tags
([`side_tags`](@ref)); the points of the airfoil come from `airfoil`, never from the mesh.
"""
AirfoilModel(airfoil::AirfoilInput, case::Airfoil; name::AbstractString = "airfoil") =
    AirfoilModel(airfoil, mesh_airfoil(airfoil, airfoil_mesh(case); name), case)

AirfoilModel(d::AirfoilDesign, mesh, case::Airfoil) = AirfoilModel(airfoil_points(d), mesh, case)

AirfoilModel(ap::AirfoilPoints, file::AbstractString, case::Airfoil) = AirfoilModel(ap, read_mesh(file, case), case)

function AirfoilModel(ap::AirfoilPoints, model::DistributedDiscreteModel, case::Airfoil)
    check_airfoil_model(model, case)
    return AirfoilModel(ap, AdjFEProblem(model, case), Ref{Any}(nothing))
end

AirfoilModel(ap::AirfoilPoints, model::DiscreteModel, case::Airfoil) = AirfoilModel(ap, distribute_model(model), case)
