# Validation against the owner's reference figure (README.md): the CD and CL
# gradient of a NACA 0012 at AoA 2.5°, Re 1000, for 20 + 20 RBF control points.
# Setup of examples/EX_Sensitivity_MeshTypes_Robustness.jl; the gradient uses
# the RBF path (normal velocity from the vertical RBF displacement), as the
# figure does.
#
#   julia +1.12.6 --startup-file=no --project=. test/reference/figure_case.jl [steady] [unsteady] [--mesh=va|ag]
#
# Two meshes, each generated once and kept next to this file (Gmsh's
# unstructured meshes differ slightly from one generation to the next,
# INTEGRATION.md, phase 0 notes):
# - va (default): figure_mesh.msh, made by VA's own Gmsh code before
#   AirfoilGmsh, the mesh of the validated figure. It has the one airfoil group
#   `airfoil`. VA can no longer make it: do not delete it.
# - ag: figure_mesh_ag.msh, the same mesh made with AirfoilGmsh (README.md,
#   "The AirfoilGmsh mesh"), with the side groups. Delete it to remesh.
#
# Writes figure_<mode>.csv (va) or figure_ag_<mode>.csv (ag) next to this file,
# then draws figure.png from the CSVs that exist, so each mode can be rerun
# alone. The drawing is plot_figure.jl, run in the default environment:
# VMSAdjoint's has no Plots. Not part of Pkg.test().

using VMSAdjoint
using AirfoilTools
using Printf
using SegregatedVMSSolver.ParametersDef

const FIGURE_DIR = @__DIR__
const FIGURE_MESH = Dict(:va => joinpath(FIGURE_DIR, "figure_mesh.msh"),
                         :ag => joinpath(FIGURE_DIR, "figure_mesh_ag.msh"))

# Steady: dt enters only the stabilization. Unsteady: the primal settles by
# t ≈ 10, so the window starts there; with tF = 19 the adjoint has had
# τ = tF - t ∈ [6, 9] over it: the shape of the gradient, not yet its magnitude
# (τ ≳ 20 for ≈ 2 %, e.g. tF = 33). README.md, "Time window of the unsteady run".
time_parameters(mode::Symbol) =
    mode === :unsteady ? TimeParameters(dt=0.05, tF=19.0, time_window=(10.0, 13.0)) :
    TimeParameters(dt=0.05, tF=10.0)

"""
    figure_mesh_options(ap) -> AirfoilMesh

VA's former unstructured mesh of the figure with AirfoilGmsh: triangles with a
boundary layer inside an unstructured far field, `H = Lback = 3`, at
`meshref = 1` (AirfoilGmsh's README, "The meshes of VMSAdjoint"). The figure's
boundary layer is 0.01 thick with a first cell of 1e-4 (growth 1.12): 24 nodes
give a first cell of 9.6e-5. The surface spacing is 0.005 beyond x = 0.07.
"""
function figure_mesh_options(ap::AirfoilPoints)
    h = 0.005
    surface_nodes(x, y) = (k = findall(≥(0.07), x); round(Int, sum(hypot.(diff(x[k]), diff(y[k]))) / h) + 1)
    return AirfoilMesh(DomainInfo(dimension=2, AoA=2.5, C=3.0, L=3.0, elements=:tri, hybrid=true),
        DomainMeshDivisions(airfoil_top=DomainDivision(surface_nodes(ap.xu, ap.yu), 1.0),
            airfoil_bottom=DomainDivision(surface_nodes(ap.xl, ap.yl), 1.0)),
        BoundaryLayer(H_levels=0.01, N_levels=24, G=1.12),
        HybridSizes(farfield=0.5, wake=0.03, wake_length=2.0, wake_width=0.3, curv_turn_deg=5.0))
end

function figure_case(mode::Symbol=:steady)
    # closing_tol = 0 keeps the blunt trailing edge of the file open: the mesh has an airfoil_base
    ap0 = AirfoilPoints(read_airfoil(joinpath(FIGURE_DIR, "..", "..", "examples", "n0012.csv"))...;
        closing_tol=0)
    control_px = collect(LinRange(0.05, 0.95, 20))
    rbfd = RBFDesign(RBFGeometry(ControlPoints(control_px, control_px),
            RBFFunctionLocalSupport(RBF_CP4, 0.15)), ap0)
    physicalp = PhysicalParameters(Re=1000, u_in=[1.0, 0.0])
    meshinfo = figure_mesh_options(ap0)
    case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
        SimulationParameters(time_parameters(mode), physicalp,
            SolverParameters(θ=1.0, matrix_freq_update=4),
            ExportParameters(vtu_interval=0, printinitial=false, printmodel=false, name_tags=["airfoil"],
                fieldexport=[["uh", "ph"]])),
        StabilizedProblem(VMS(2)))
    return (; rbfd, case, control_px)
end

"""
    figure_mesh(mesh, rbfd, case) -> path

The stored mesh `mesh` (`:va` or `:ag`). The AirfoilGmsh mesh is generated
first if it is missing; VA's own cannot be.
"""
function figure_mesh(mesh::Symbol, rbfd, case)
    file = FIGURE_MESH[mesh]
    isfile(file) && return file
    mesh === :ag || error("$file is missing: it was made by VA's own Gmsh code, which AirfoilGmsh replaced. " *
                          "Restore it from git, or use --mesh=ag")
    cp(mesh_airfoil(rbfd, airfoil_mesh(case); name="figure_ag"), file)
    return file
end

"""
    run_figure_case(mode, workdir; mesh = :va) -> (; CD, CL, dCD, dCL)

Primal, adjoints for CD and CL (boundary values [-1, 0] and [0, -1]) and the
gradient per design parameter, all `mode` (`:steady` or `:unsteady`), on the
stored mesh `mesh`. The steady primal runs to its Picard tolerance; the
unsteady one is averaged over the window.
"""
function run_figure_case(mode::Symbol, workdir; mesh::Symbol=:va)
    (; rbfd, case) = figure_case(mode)
    cd(workdir) do
        am = AirfoilModel(rbfd, figure_mesh(mesh, rbfd, case), case)
        primal = solve_inc_primal(am, case, mode)   # steady: Picard to its tolerance
        (; uh, ph) = primal
        _, (CD, CL) = obj_fun(am, case, uh, ph, ThickPenalty(active=false), first)

        gradient(bc) = begin
            # unsteady: the adjoint needs the primal history, and its wall-shear
            # correlation replaces the product of uh and the adjoint in the gradient
            adjoint = solve_inc_adj(am, case, bc, mode, uh, ph; history=get(primal, :history, nothing))
            S = get(adjoint, :wall_shear_corr, nothing)
            # RBF path: the normal velocity comes from the design, as in the figure
            [first(compute_sensitivity(am, rbfd, i, 1e-4, case, ThickPenalty(active=false), uh, adjoint.ϕu;
                wall_shear_corr=S)) for i in eachindex(design_parameters(rbfd))]
        end
        (; CD, CL, dCD=gradient([-1.0, 0.0]), dCL=gradient([0.0, -1.0]))
    end
end

figure_csv(mode, mesh::Symbol=:va) = joinpath(FIGURE_DIR, mesh === :va ? "figure_$mode.csv" : "figure_$(mesh)_$mode.csv")

function write_figure_csv(file, mode, res, control_px)
    open(file, "w") do io
        println(io, "# $mode primal and adjoint: CD = $(res.CD), CL = $(res.CL)")
        println(io, "i,side,x,dCD,dCL")
        for i in eachindex(res.dCD)
            side, x = i <= 20 ? ("upper", control_px[i]) : ("lower", control_px[i-20])
            println(io, join((i, side, x, repr(res.dCD[i]), repr(res.dCL[i])), ","))
        end
    end
end

"Draw figure.png with plot_figure.jl, in a separate process on the default environment (it has Plots)."
function plot_figure()
    script = joinpath(FIGURE_DIR, "plot_figure.jl")
    # julia_cmd() carries no --project: the child process uses the default environment
    success(run(ignorestatus(`$(Base.julia_cmd()) --startup-file=no $script`))) ||
        @warn "figure.png not drawn; the CSVs are written. Draw it with: julia --startup-file=no $script"
end

if abspath(PROGRAM_FILE) == @__FILE__
    meshargs = filter(startswith("--mesh="), ARGS)
    mesh = isempty(meshargs) ? :va : Symbol(split(last(meshargs), "=")[2])
    mesh in keys(FIGURE_MESH) || error("--mesh is va or ag, got $mesh")
    modeargs = filter(!startswith("--"), ARGS)
    modes = isempty(modeargs) ? [:steady, :unsteady] : Symbol.(modeargs)
    (; control_px) = figure_case()
    for m in modes
        res = run_figure_case(m, mktempdir(); mesh)
        write_figure_csv(figure_csv(m, mesh), m, res, control_px)   # written as soon as the mode is done
        @printf("%s, mesh %s: CD = %.6f, CL = %.6f\n", m, mesh, res.CD, res.CL)
        flush(stdout)
    end
    plot_figure()
end
