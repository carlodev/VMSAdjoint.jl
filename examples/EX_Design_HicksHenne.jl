using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef
using Gridap: Triangulation, writevtk
using Plots   # from your default environment (] add Plots there); its first load here precompiles for a few minutes

# =============================================================================
# Hicks-Henne designs: how the airfoil and the mesh move with the bumps, for
# different widths, peaks and numbers of bumps.
#
# No flow is solved: change the settings, run again, look at the pictures.
# EX_Optimization_HicksHenne_Unsteady.jl optimizes such a design.
#
# Writes, in ./RUNS/Design_HicksHenne (run from the package root):
#   width.png, peaks.png, bumps.png, my_airfoil.png
#   my_airfoil.csv      the airfoil made by hand at the end, in Selig order
#   mesh.pvtu           the baseline mesh and its displacement for each airfoil. In ParaView:
#                       Warp By Vector, with one of the displacements
#
#   julia +1.12.6 --startup-file=no --project=. examples/EX_Design_HicksHenne.jl
# =============================================================================

# closing_tol = 0 keeps the blunt trailing edge of the file open
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "n0012.csv"))...; closing_tol=0)

outdir = mkpath(joinpath("RUNS", "Design_HicksHenne"))

# ---------------------------------------------------------------------------
# The bump that peaks at x = h, with the width exponent t:
#     b(x) = sin(π x^m)^t,   m = ln(0.5) / ln(h)
# It is 1 at x = h, and 0 at the leading and the trailing edge, which never move.
# The design parameters are the amplitudes of the bumps, upper surface first, all 0 at the
# baseline: the bumps are ADDED to the airfoil, and overlapping ones add up.
# ---------------------------------------------------------------------------
amplitude = 0.02    # of the bumps below, in chords; a negative value moves the surface down

# The design with the amplitudes `a_top` on the upper surface and 0 on the lower one
raise(d, a_top) = with_design_parameters(d, [a_top; zeros(length(d.h_bottom))])

# ---------------------------------------------------------------------------
# A picture: on top, how far the upper surface moved; below, the airfoils
# ---------------------------------------------------------------------------
blues(n) = ["#84b9f3", "#338ced", "#1b64be", "#0e3d7e"][round.(Int, LinRange(1, 4, n))]   # light to dark: a growing setting

function compare(designs, file; title, colors)
    p1 = plot(; title, ylabel="Δy / c", legend=:outertop, legend_columns=-1, foreground_color_legend=nothing, gridalpha=0.15)
    p2 = plot(; xlabel="x / c", ylabel="y / c", aspect_ratio=:equal, legend=false, grid=false, ylims=(-0.12, 0.14))
    x0, y0, _ = selig(ap0)
    plot!(p2, x0, y0; color="#666666", ls=:dash)
    for ((name, d), color) in zip(designs, colors)
        ap = airfoil_points(d)
        plot!(p1, ap.xu, ap.yu - ap0.yu; lw=2, color, label=name)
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
# 1. The width exponent t: the larger, the narrower the bump. 3 is the default, 2 to 5 is usual
# ---------------------------------------------------------------------------
widths = [1, 2, 3, 6]
by_width = ["t = $t" => raise(HicksHenneDesign(ap0, [0.35]; t), [amplitude]) for t in widths]
compare(by_width, "width.png"; title="Width exponent (one bump, peak at x = 0.35)", colors=blues(4))

# ---------------------------------------------------------------------------
# 2. The peak h. The bumps are not symmetric: near the leading edge they are steep in front
#    and long behind, near the trailing edge the reverse
# ---------------------------------------------------------------------------
peaks = [0.05, 0.2, 0.5, 0.8]
by_peak = ["h = $h" => raise(HicksHenneDesign(ap0, [h]; t=3), [amplitude]) for h in peaks]
compare(by_peak, "peaks.png"; title="Peak of the bump (t = 3)", colors=blues(4))

# ---------------------------------------------------------------------------
# 3. The number of bumps, all with the same amplitude. HicksHenneDesign(ap0, n) spreads the
#    peaks with a cosine, denser near the two edges; HicksHenneDesign(ap0, n, m) has n above
#    and m below. With many bumps the surface moves by several times one amplitude: mind it
#    when you choose the bounds, bounds=(; amplitude=0.01), of an optimization
# ---------------------------------------------------------------------------
by_number = ["$n bumps" => raise(HicksHenneDesign(ap0, n; t=3), fill(amplitude / 4, n)) for n in (2, 4, 8, 16)]
compare(by_number, "bumps.png"; title="Number of bumps, each of amplitude $(amplitude / 4) (t = 3)", colors=blues(4))

# ---------------------------------------------------------------------------
# 4. An airfoil made by hand: choose the peaks, then the amplitudes
# ---------------------------------------------------------------------------
h_top, h_bottom = [0.10, 0.30, 0.60, 0.85], [0.30, 0.70]
a_top = [0.004, 0.010, 0.008, 0.002]       # up is positive, on both surfaces
a_bottom = [0.005, 0.010]
mine = with_design_parameters(HicksHenneDesign(ap0, h_top, h_bottom; t=3), [a_top; a_bottom])

compare(["my airfoil" => mine], "my_airfoil.png"; title="An airfoil made by hand (upper surface above)", colors=["#257de0"])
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
airfoils = ["t_$(widths[k])" => airfoil_points(last(by_width[k])) for k in eachindex(widths)]
append!(airfoils, ["h_$(peaks[k])" => airfoil_points(last(by_peak[k])) for k in eachindex(peaks)])
push!(airfoils, "my_airfoil" => airfoil_points(mine))
displacements = with_petsc(AdjointSolverParameters(); stage="the mesh motion") do
    mesh_displacements(am, last.(airfoils), case)
end
writevtk(Triangulation(am.problem.model), joinpath(outdir, "mesh");
    cellfields=["displacement_$name" => dh for (name, dh) in zip(first.(airfoils), displacements)])
@info "The pictures and mesh.pvtu are in $outdir"
