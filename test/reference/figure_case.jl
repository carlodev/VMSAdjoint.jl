# Validation against the owner's reference figure (README.md): the CD and CL
# gradient of a NACA 0012 at AoA 2.5°, Re 1000, for 20 + 20 RBF control points.
# Setup of examples/EX_Sensitivity_MeshTypes_Robustness.jl; the gradient uses
# the RBF path (normal velocity from the vertical RBF displacement), as the
# figure does.
#
#   julia +1.12.6 --startup-file=no --project=. test/reference/figure_case.jl [steady] [unsteady]
#
# Writes figure_<mode>.csv next to this file, then figure.png from the CSVs that
# exist, so each mode can be rerun alone. Not part of Pkg.test().
#
# Gmsh's unstructured meshes differ slightly from one generation to the next
# (INTEGRATION.md, phase 0 notes), so the mesh is generated once, kept as
# figure_mesh.msh, and reused by every mode and every later run. Delete it to remesh.

using VMSAdjoint
using AirfoilTools
using GridapGmsh: GmshDiscreteModel
using Plots
using Printf
using SegregatedVMSSolver.ParametersDef

const FIGURE_DIR = @__DIR__
const FIGURE_MESH = joinpath(FIGURE_DIR, "figure_mesh.msh")

# Steady: dt enters only the stabilization. Unsteady: the primal settles by
# t ≈ 10, so the window starts there; with tF = 19 the adjoint has had
# τ = tF - t ∈ [6, 9] over it: the shape of the gradient, not yet its magnitude
# (τ ≳ 20 for ≈ 2 %, e.g. tF = 33). README.md, "Time window of the unsteady run".
time_parameters(mode::Symbol) =
    mode === :unsteady ? TimeParameters(dt=0.05, tF=19.0, time_window=(10.0, 13.0)) :
    TimeParameters(dt=0.05, tF=10.0)

function figure_case(mode::Symbol=:steady)
    # closing_tol = 0 keeps the blunt trailing edge of the file open, as the Gmsh recipes expect
    ap0 = AirfoilPoints(read_airfoil(joinpath(FIGURE_DIR, "..", "..", "examples", "n0012.csv"))...;
        closing_tol=0)
    control_px = collect(LinRange(0.05, 0.95, 20))
    rbfd = RBFDesign(RBFGeometry(ControlPoints(control_px, control_px),
            RBFFunctionLocalSupport(RBF_CP4, 0.15)), ap0)
    physicalp = PhysicalParameters(Re=1000, u_in=[1.0, 0.0])
    meshinfo = AirfoilMesh{Unstructured}(elements=:TRI, AoA=2.5,
        MS=MeshSize(BL_fl=1e-4, BL_tt=0.01, meshref=1.0, H=3.0, Lback=3.0))
    case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
        SimulationParameters(time_parameters(mode), physicalp,
            SolverParameters(θ=1.0, matrix_freq_update=4),
            ExportParameters(vtu_interval=0, printinitial=false, printmodel=false, name_tags=["airfoil"],
                fieldexport=[["uh", "ph"]])),
        StabilizedProblem(VMS(2)))
    return (; rbfd, physicalp, meshinfo, case, control_px)
end

"Model of figure_mesh.msh, generating the file first if it is missing."
function figure_model(rbfd, meshinfo, physicalp)
    isfile(FIGURE_MESH) || cp(create_msh(meshinfo, rbfd, physicalp, "MeshFiles"), FIGURE_MESH)
    return GmshDiscreteModel(FIGURE_MESH)
end

"""
    run_figure_case(mode, workdir) -> (; CD, CL, dCD, dCL)

Primal, adjoints for CD and CL (boundary values [-1, 0] and [0, -1]) and the
gradient per design parameter, all `mode` (`:steady` or `:unsteady`). The steady
primal runs to its Picard tolerance; the unsteady one is averaged over the window.
"""
function run_figure_case(mode::Symbol, workdir)
    (; rbfd, physicalp, meshinfo, case) = figure_case(mode)
    cd(workdir) do
        am = AirfoilModel(figure_model(rbfd, meshinfo, physicalp), case)
        uh, ph = mode === :steady ? solve_inc_primal(am, case, :steady; picard_iters=200) :
                 solve_inc_primal(am, case, :unsteady)
        _, (CD, CL) = obj_fun(am, case, uh, ph, ThickPenalty(), first)

        uh_mean = copy(uh.free_values)
        gradient(bc) = begin
            # the unsteady adjoint stores its wall-shear correlation in am.params,
            # and compute_gradient uses it whenever it is there
            delete!(am.params, :wall_shear_corr)
            ψ, _ = solve_inc_adj(am, case, bc, mode, uh, ph)
            uh.free_values .= uh_mean   # the unsteady adjoint overwrites the primal mean
            # RBF path: the normal velocity comes from the design, so the perturbed
            # model is not needed (am stands in for it; it only feeds the inactive penalty)
            [first(compute_sensitivity(am, am, rbfd, i, 1e-4, case, ThickPenalty(), uh, ψ))
             for i in eachindex(design_parameters(rbfd))]
        end
        (; CD, CL, dCD=gradient([-1.0, 0.0]), dCL=gradient([0.0, -1.0]))
    end
end

figure_csv(mode) = joinpath(FIGURE_DIR, "figure_$mode.csv")

function write_figure_csv(mode, res, control_px)
    open(figure_csv(mode), "w") do io
        println(io, "# $mode primal and adjoint: CD = $(res.CD), CL = $(res.CL)")
        println(io, "i,side,x,dCD,dCL")
        for i in eachindex(res.dCD)
            side, x = i <= 20 ? ("upper", control_px[i]) : ("lower", control_px[i-20])
            println(io, join((i, side, x, repr(res.dCD[i]), repr(res.dCL[i])), ","))
        end
    end
end

"`(dCD, dCL)` from figure_<mode>.csv."
function read_figure_csv(mode)
    rows = split.(readlines(figure_csv(mode))[3:end], ",")
    return parse.(Float64, getindex.(rows, 4)), parse.(Float64, getindex.(rows, 5))
end

function plot_figure()
    xlabel = "design parameter (1-20 upper, 21-40 lower)"
    pL = plot(; xlabel, ylabel="CL gradient")
    pD = plot(; xlabel, ylabel="CD gradient")
    for m in (:steady, :unsteady)
        isfile(figure_csv(m)) || continue
        dCD, dCL = read_figure_csv(m)
        plot!(pL, dCL; lw=3, marker=:circle, ms=3, label="$m")
        plot!(pD, dCD; lw=3, marker=:circle, ms=3, label="$m")
    end
    savefig(plot(pL, pD; layout=(1, 2), size=(1200, 450), left_margin=16Plots.mm,
        bottom_margin=6Plots.mm), joinpath(FIGURE_DIR, "figure.png"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    modes = isempty(ARGS) ? [:steady, :unsteady] : Symbol.(ARGS)
    (; control_px) = figure_case()
    for m in modes
        res = run_figure_case(m, mktempdir())
        write_figure_csv(m, res, control_px)   # written as soon as the mode is done
        @printf("%s: CD = %.6f, CL = %.6f\n", m, res.CD, res.CL)
        flush(stdout)
    end
    plot_figure()
end
