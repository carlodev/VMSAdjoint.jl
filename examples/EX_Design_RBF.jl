using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef
using Gridap: Triangulation, writevtk
using Plots   # from your default environment (] add Plots there); its first load here precompiles for a few minutes

# =============================================================================
# RBF designs: how the airfoil and the mesh move when a control point moves, for
# different kernels, support radii and numbers of control points.
#
# No flow is solved: change the settings, run again, look at the pictures.
# EX_Optimization_RBF_Steady.jl optimizes such a design.
#
# Writes, in ./RUNS/Design_RBF (run from the package root):
#   radius.png, kernel.png, control_points.png, my_airfoil.png
#   my_airfoil.csv      the airfoil made by hand at the end, in Selig order
#   mesh.pvtu           the baseline mesh and its displacement for each airfoil. In ParaView:
#                       Warp By Vector, with one of the displacements
#
#   julia +1.12.6 --startup-file=no --project=. examples/EX_Design_RBF.jl
# =============================================================================

# closing_tol = 0 keeps the blunt trailing edge of the file open
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "n0012.csv"))...; closing_tol=0)

outdir = mkpath(joinpath("RUNS", "Design_RBF"))

# ---------------------------------------------------------------------------
# The settings to play with
# ---------------------------------------------------------------------------
x_moved = 0.35      # the control point of the upper surface nearest to this x moves ...
move = 0.02         # ... up by this much (in chords); a negative value moves it down

# A design: n control points on each surface, a kernel and its support radius
rbf_design(n, kernel) = RBFDesign(RBFGeometry(ControlPoints(LinRange(0.05, 0.95, n), LinRange(0.05, 0.95, n)), kernel), ap0)

# The design with one control point of the upper surface moved. The design parameters are the y
# of the control points, upper surface first, so this adds `move` to one of them
function move_one(d)
    w = design_parameters(d)
    w[argmin(abs.(d.rbfg.control_points.cu .- x_moved))] += move
    return with_design_parameters(d, w)
end

# ---------------------------------------------------------------------------
# A picture: on top, how far the upper surface moved; below, the airfoils
# ---------------------------------------------------------------------------
blues(n) = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"][round.(Int, LinRange(1, 4, n))]   # light to dark: a growing setting
hues = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]                            # one per kind

function compare(designs, file; title, colors, markers=false)
    p1 = plot(; title, ylabel="Δy / c", legend=:outertop, legend_columns=-1, foreground_color_legend=nothing, gridalpha=0.15)
    p2 = plot(; xlabel="x / c", ylabel="y / c", aspect_ratio=:equal, legend=false, grid=false, ylims=(-0.12, 0.14))
    x0, y0, _ = selig(ap0)
    plot!(p2, x0, y0; color="#666666", ls=:dash)
    for ((name, d), color) in zip(designs, colors)
        ap = airfoil_points(d)
        plot!(p1, ap.xu, ap.yu - ap0.yu; lw=2, color, label=name)
        if markers      # each control point sits on the airfoil point nearest to its x
            xu = to_design(design_frame(d), ap0).xu
            k = [argmin(abs.(xu .- c)) for c in d.rbfg.control_points.cu]
            scatter!(p1, ap.xu[k], (ap.yu-ap0.yu)[k]; ms=4, color, markerstrokecolor=:white, label="")
        end
        x, y, _ = selig(ap)
        plot!(p2, x, y; lw=2, color)
    end
    savefig(plot(p1, p2; layout=grid(2, 1, heights=[0.62, 0.38]), size=(900, 720), xlims=(-0.02, 1.02), titlefontsize=13,
            left_margin=15Plots.mm, right_margin=5Plots.mm, top_margin=4Plots.mm, bottom_margin=4Plots.mm), joinpath(outdir, file))
    # the part of the chord that moves by more than a tenth of the largest move, and the range of the move
    for (name, d) in designs
        Δy = airfoil_points(d).yu - ap0.yu
        part = sum(diff(ap0.xu)[abs.(Δy[1:end-1]) .> maximum(abs, Δy) / 10])
        @info "$file, $name: $(round(Int, 100part)) % of the upper surface moves, by $(round(minimum(Δy), digits=4)) to $(round(maximum(Δy), digits=4)) chords"
    end
end

# ---------------------------------------------------------------------------
# 1. The support radius R, in chords: how far the influence of a control point reaches.
#    With R below the distance between the control points (0.1 here) the move is a spike.
#    A larger R gives a rounder one, but not a much wider one, because the neighbours do not move:
#    the surface swings past them instead, the more the larger R.
# ---------------------------------------------------------------------------
radii = [0.05, 0.1, 0.2, 0.5]
by_radius = ["R = $R" => move_one(rbf_design(10, RBFFunctionLocalSupport(RBF_CP4, R))) for R in radii]
compare(by_radius, "radius.png"; title="Support radius (RBF_CP4, 10 control points per side)", colors=blues(4), markers=true)

# ---------------------------------------------------------------------------
# 2. The kernel. RBFFunctionLocalSupport(fun, R) is zero beyond R, with fun one of
#       RBF_CP0, RBF_CP2, RBF_CP4, RBF_CP6     compact polynomials, smoother and smoother
#       RBF_CTPS0, RBF_CTPS1                   compact thin plate splines
#    RBFFunctionGlobalSupport(fun) has no radius: RBF_IQB, RBF_GAUSS.
#    RBF_CP0 has a kink at the control point, and RBF_IQB ripples along the whole chord.
#    RBF_GAUSS needs few control points: with 12 above and 8 below its matrix is ill-conditioned,
#    and moving one of them by 1 moves the surface by 35.
# ---------------------------------------------------------------------------
by_kernel = [
    "RBF_CP0" => move_one(rbf_design(10, RBFFunctionLocalSupport(RBF_CP0, 0.3))),
    "RBF_CP2" => move_one(rbf_design(10, RBFFunctionLocalSupport(RBF_CP2, 0.3))),
    "RBF_CP6" => move_one(rbf_design(10, RBFFunctionLocalSupport(RBF_CP6, 0.3))),
    "RBF_CTPS1" => move_one(rbf_design(10, RBFFunctionLocalSupport(RBF_CTPS1, 0.3))),
    "RBF_IQB" => move_one(rbf_design(10, RBFFunctionGlobalSupport(RBF_IQB)))]
compare(by_kernel, "kernel.png"; title="Kernel (R = 0.3, 10 control points per side)", colors=hues, markers=false)

# ---------------------------------------------------------------------------
# 3. The number of control points: the neighbours of the one that moves hold the surface,
#    so many control points make local changes, and few make wide ones.
#    The two surfaces can have different ones: ControlPoints(x_top, x_bottom).
# ---------------------------------------------------------------------------
by_number = ["$n per side" => move_one(rbf_design(n, RBFFunctionLocalSupport(RBF_CP4, 0.3))) for n in (3, 6, 12, 20)]
compare(by_number, "control_points.png"; title="Number of control points (RBF_CP4, R = 0.3)", colors=blues(4), markers=true)

# ---------------------------------------------------------------------------
# 4. An airfoil made by hand: choose the control points, then move the ones you like
# ---------------------------------------------------------------------------
control_top = [0.05, 0.15, 0.30, 0.50, 0.70, 0.90]
control_bottom = [0.10, 0.30, 0.60, 0.90]
moves_top = [0.000, 0.010, 0.015, 0.012, 0.005, 0.000]      # up is positive, on both surfaces
moves_bottom = [0.000, 0.005, 0.010, 0.005]
base = RBFDesign(RBFGeometry(ControlPoints(control_top, control_bottom), RBFFunctionLocalSupport(RBF_CP4, 0.5)), ap0)
mine = with_design_parameters(base, design_parameters(base) + [moves_top; moves_bottom])

compare(["my airfoil" => mine], "my_airfoil.png"; title="An airfoil made by hand (upper surface above)", colors=hues[1:1], markers=true)
write_airfoil_csv(joinpath(outdir, "my_airfoil.csv"), airfoil_points(mine))
t, xt = max_thickness(airfoil_points(mine))
@info "my airfoil: thickness $(round(100t, digits=1)) % at x = $(round(xt, digits=2)) " *
      "(baseline $(round(100 * max_thickness(ap0)[1], digits=1)) %)"

# ---------------------------------------------------------------------------
# 5. The mesh follows the airfoil: the baseline is meshed once, and its mesh moves to each
#    design (EX_Mesh_Deformation.jl has the settings of that motion)
# ---------------------------------------------------------------------------
meshinfo = AirfoilMesh(DomainInfo(dimension=2, AoA=0.0, C=3.0, L=3.0, elements=:tri, hybrid=true),
    DomainMeshDivisions(airfoil_top=DomainDivision(60, 1.0), airfoil_bottom=DomainDivision(60, 1.0)),
    BoundaryLayer(H_levels=0.02, N_levels=8, G=1.2), HybridSizes(farfield=0.6, wake=0.1);
    folder=joinpath(outdir, "MeshFiles"))
# the mesh belongs to a flow case; no flow is solved here, so the other parameters do not matter
case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(TimeParameters(dt=0.05, tF=1.0), PhysicalParameters(Re=1000, u_in=[1.0, 0.0]),
        SolverParameters(), ExportParameters()), StabilizedProblem(VMS(1)))

am = AirfoilModel(ap0, case; name="baseline")
airfoils = ["R_$(radii[k])" => airfoil_points(last(by_radius[k])) for k in eachindex(radii)]
push!(airfoils, "my_airfoil" => airfoil_points(mine))
displacements = with_petsc(AdjointSolverParameters(); stage="the mesh motion") do
    mesh_displacements(am, last.(airfoils), case)
end
writevtk(Triangulation(am.problem.model), joinpath(outdir, "mesh");
    cellfields=["displacement_$name" => dh for (name, dh) in zip(first.(airfoils), displacements)])
@info "The pictures and mesh.pvtu are in $outdir"
