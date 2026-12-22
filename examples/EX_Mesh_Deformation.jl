using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef
using Gridap: Triangulation, writevtk, createvtk
using Gridap.Geometry: get_grid, get_cell_node_ids
using Gridap.ReferenceFEs: get_node_coordinates
using Gridap.CellData: get_cell_measure
using GridapDistributed: createpvd, local_views
using PartitionedArrays: getany
using Plots   # from your default environment (] add Plots there); its first load here precompiles for a few minutes

# =============================================================================
# How the mesh follows the airfoil. In an optimization the baseline is meshed once,
# and every design deforms that mesh: the sides of the airfoil move with the design,
# the far field stays, and the nodes in between follow a stiffened Laplacian.
#
# This example moves the mesh of a NACA 0012 to a thicker, cambered airfoil and compares:
#   1. the mesh types: structured C-mesh, hybrid of triangles, hybrid of quadrilaterals;
#   2. the stiffness χ of the mesh motion (AdjSolver(mesh_stiffening = χ));
#   3. the size of the move: a thinner and thinner airfoil, up to the one the mesh cannot follow.
# No flow is solved.
#
# Writes, in ./RUNS/Mesh_Deformation (run from the package root, on one process: the pictures
# draw the mesh of the first one):
#   mesh_<type>.png           the nose and the trailing edge, before (grey) and after (blue)
#   stiffness.png             the nose, for each χ
#   mesh_<type>.pvtu          the baseline mesh with the displacement (Warp By Vector in ParaView)
#   motion.pvd                the mesh of 3, moving step by step: open it in ParaView and press play
#
#   julia +1.12.6 --startup-file=no --project=. examples/EX_Mesh_Deformation.jl
# =============================================================================

# closing_tol = 0 keeps the blunt trailing edge of the file open: the mesh has an airfoil_base
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "n0012.csv"))...; closing_tol=0)

outdir = mkpath(joinpath("RUNS", "Mesh_Deformation"))

# ---------------------------------------------------------------------------
# The move: Hicks-Henne amplitudes, upper surface then lower one. Any design works:
# RBFDesign, HicksHenneDesign, CSTDesign, or your own AirfoilPoints with the same stations
# ---------------------------------------------------------------------------
hhd = HicksHenneDesign(ap0, [0.1, 0.3, 0.6], [0.3, 0.6]; t=3)
moved_airfoil(amplitudes) = airfoil_points(with_design_parameters(hhd, amplitudes))
thicker = [0.01, 0.03, 0.02, 0.01, 0.02]       # up is positive, on both surfaces: thicker, and cambered
thinner = [-0.01, -0.03, -0.02, 0.0, 0.0]      # the upper surface comes down

# ---------------------------------------------------------------------------
# The meshes (AirfoilGmsh), coarse, to see the cells. A mesh has one element type, as Gridap needs.
# DomainDivision(n, g): n nodes along a curve, growing by g
# ---------------------------------------------------------------------------
AoA = 5.0     # the airfoil is rotated nose up in the mesh; the design is not
surface = (airfoil_top=DomainDivision(40, 1.0), airfoil_bottom=DomainDivision(40, 1.0), edge=DomainDivision(3, 1.0))
folder = joinpath(outdir, "MeshFiles")

meshes = [
    # hybrid = false: a structured C-mesh, elements = :quad or :tri. Its BoundaryLayer is the refinement
    # band around the airfoil, which must be thicker than the airfoil
    "structured" => AirfoilMesh(DomainInfo(dimension=2, AoA=AoA, C=6.0, L=6.0, elements=:quad),
        DomainMeshDivisions(; surface..., inlet=DomainDivision(16, 1.0),   # around the leading edge
            vertical=DomainDivision(14, 1.2),                              # from the band to the far field
            shear=DomainDivision(16, 1.2)),                                # along the wake
        BoundaryLayer(H_levels=0.35, N_levels=20, G=1.25); folder=joinpath(folder, "structured")),

    # hybrid = true: a boundary layer inside an unstructured far field, whose sizes are HybridSizes.
    # The first cell is H_levels (G - 1) / (G^(N_levels - 1) - 1) thick
    "hybrid_tri" => AirfoilMesh(DomainInfo(dimension=2, AoA=AoA, C=3.0, L=4.0, elements=:tri, hybrid=true),
        DomainMeshDivisions(; surface...),
        BoundaryLayer(H_levels=0.03, N_levels=8, G=1.25),
        HybridSizes(farfield=0.6, wake=0.1, wake_length=1.5, wake_width=0.3,   # wake_width: half its height
            curv_turn_deg=8.0);                                                # largest turn of the nose per element
        folder=joinpath(folder, "hybrid_tri")),

    # quadrilaterals need a structured boundary layer, which goes on behind the trailing edge by strip_length
    "hybrid_quad" => AirfoilMesh(DomainInfo(dimension=2, AoA=AoA, C=3.0, L=4.0, elements=:quad, hybrid=true, bl_mesh=:structured),
        DomainMeshDivisions(; surface...),
        BoundaryLayer(H_levels=0.03, N_levels=8, G=1.25),
        HybridSizes(farfield=0.6, wake=0.1, wake_length=1.5, wake_width=0.3, curv_turn_deg=8.0, strip_length=0.5);
        folder=joinpath(folder, "hybrid_quad"))]

# The mesh belongs to a flow case; no flow is solved here, so the other parameters do not matter
mesh_case(meshinfo) = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(TimeParameters(dt=0.05, tF=1.0), PhysicalParameters(Re=1000, u_in=[1.0, 0.0]),
        SolverParameters(), ExportParameters()), StabilizedProblem(VMS(1)))

# ---------------------------------------------------------------------------
# Drawing a mesh, and measuring how much its cells changed
# ---------------------------------------------------------------------------
# The edges of the mesh as one line, broken by NaN between the cells
function mesh_lines(model)
    grid = get_grid(getany(local_views(model)))
    X = get_node_coordinates(grid)
    x, y = Float64[], Float64[]
    for nodes in get_cell_node_ids(grid)
        loop = length(nodes) == 4 ? nodes[[1, 2, 4, 3, 1]] : nodes[[1, 2, 3, 1]]   # Gridap's order of a quadrilateral
        append!(x, (X[n][1] for n in loop)); push!(x, NaN)
        append!(y, (X[n][2] for n in loop)); push!(y, NaN)
    end
    return x, y
end

function draw_meshes(before, after, window; title)
    p = plot(; title, xlims=window[1], ylims=window[2], aspect_ratio=:equal, legend=false, grid=false,
        titlefontsize=12, xlabel="x / c", ylabel="y / c")
    plot!(p, mesh_lines(before)...; color="#c2c2c2", lw=0.6)
    plot!(p, mesh_lines(after)...; color="#257de0", lw=0.8)
    return p
end
nose, tail = ((-0.10, 0.30), (-0.14, 0.16)), ((0.80, 1.20), (-0.23, 0.07))

# The volume of every cell over its volume in the baseline: the smallest and the largest ratio
function volume_ratios(before, after)
    v(model) = collect(get_cell_measure(Triangulation(getany(local_views(model)))))
    return extrema(v(after) ./ v(before))
end
show_ratios(r) = "cell volumes between $(round(r[1], digits=2)) and $(round(r[2], digits=2)) of the baseline's"

# ---------------------------------------------------------------------------
# 1. The mesh types, with the default stiffness χ = 1
# ---------------------------------------------------------------------------
models = Dict{String,Any}()
for (name, meshinfo) in meshes
    case = mesh_case(meshinfo)
    am = AirfoilModel(ap0, case; name="baseline")
    models[name] = (am, case)
    # the mesh motion is solved with PETSc, in a session of its own
    model, dh = with_petsc(AdjointSolverParameters(); stage="the mesh motion") do
        deform_airfoil_mesh(am, moved_airfoil(thicker), case; χ=1.0)
    end
    before = am.problem.model
    savefig(plot(draw_meshes(before, model, nose; title="$name, nose"), draw_meshes(before, model, tail; title="trailing edge");
            layout=(1, 2), size=(1300, 560), left_margin=18Plots.mm, right_margin=5Plots.mm, bottom_margin=10Plots.mm, top_margin=4Plots.mm),
        joinpath(outdir, "mesh_$name.png"))
    writevtk(Triangulation(before), joinpath(outdir, "mesh_$name"); cellfields=["displacement" => dh])
    @info "$name: $(show_ratios(volume_ratios(before, model)))"
end

# ---------------------------------------------------------------------------
# 2. The stiffness: each cell is (V_max / V_cell)^χ stiff. With χ = 0 all are the same, and the
#    small cells at the wall take the strain; a larger χ moves them with the wall, and strains the large ones
# ---------------------------------------------------------------------------
am, case = models["hybrid_tri"]
panels = map([0.0, 0.5, 1.0, 2.0]) do χ
    # A model keeps the operator of its first mesh motion, whatever the χ of the next ones: a new χ
    # needs a new AirfoilModel, here on the same mesh
    fresh = AirfoilModel(ap0, am.problem.model, case)
    # min_volume_ratio = 0.1 is the default: a cell must keep between 1/10 and 10 times its volume
    model, _ = with_petsc(AdjointSolverParameters(); stage="the mesh motion") do
        deform_airfoil_mesh(fresh, moved_airfoil(thicker), case; χ, min_volume_ratio=1e-3)
    end
    r = volume_ratios(am.problem.model, model)
    @info "χ = $χ: $(show_ratios(r))"
    draw_meshes(am.problem.model, model, nose; title="χ = $χ, volumes × $(round(r[1], digits=2)) to $(round(r[2], digits=2))")
end
savefig(plot(panels...; layout=(2, 2), size=(1300, 1080), left_margin=18Plots.mm, right_margin=5Plots.mm, bottom_margin=8Plots.mm, top_margin=4Plots.mm),
    joinpath(outdir, "stiffness.png"))

# ---------------------------------------------------------------------------
# 3. The size of the move: s times `thinner`, until the two surfaces nearly meet, as a film for
#    ParaView. The move that the mesh cannot follow throws a MeshQualityError: some cells turned
#    inside out, or kept less than min_volume_ratio of their volume. An optimization then meshes
#    that design again, and goes on from the new mesh
# ---------------------------------------------------------------------------
createpvd(va_parts(), joinpath(outdir, "motion")) do pvd
    mkpath(joinpath(outdir, "motion"))
    for s in 0:0.5:6
        ap = moved_airfoil(s * thinner)
        label = "$s times the move, thickness $(round(100 * max_thickness(ap)[1], digits=1)) %"
        try
            model = with_petsc(AdjointSolverParameters(); stage="the mesh motion") do
                first(deform_airfoil_mesh(am, ap, case; χ=1.0))
            end
            pvd[s] = createvtk(Triangulation(model), joinpath(outdir, "motion", "step_$s"))
            @info "$label: $(show_ratios(volume_ratios(am.problem.model, model)))"
        catch e
            e isa MeshQualityError || rethrow()
            @info "$label: the mesh cannot follow. $(e.msg)"
            break
        end
    end
end
@info "The pictures, the .pvtu files and motion.pvd are in $outdir"
