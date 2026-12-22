using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef
using Gridap: Triangulation, writevtk
using Plots   # from your default environment (] add Plots there); its first load here precompiles for a few minutes

# =============================================================================
# RBF, Hicks-Henne and CST side by side, on the same NACA 0012:
#   1. one design parameter of each, moving the surface by the same amount: what else moves?
#   2. the same target airfoil: how close can each design get, with how many parameters?
#   3. the mesh of the baseline moved to each airfoil of 1.
# No flow is solved. EX_Design_RBF.jl and EX_Design_HicksHenne.jl go through the settings
# of the first two designs; the CST design is explained here.
#
# Writes, in ./RUNS/Compare_Parametrizations (run from the package root):
#   one_parameter.png    the move of the surface, and the airfoils
#   target.png           the target, the fits, and their error against the number of parameters
#   mesh.pvtu            the baseline mesh and its displacement for each design. In ParaView:
#                        Warp By Vector, with one of the displacements
#
#   julia +1.12.6 --startup-file=no --project=. examples/EX_Compare_Parametrizations.jl
# =============================================================================

# closing_tol = 0 keeps the blunt trailing edge of the file open
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "n0012.csv"))...; closing_tol=0)

outdir = mkpath(joinpath("RUNS", "Compare_Parametrizations"))

# ---------------------------------------------------------------------------
# The three designs, with n parameters on each surface
#
#                 RBF                          Hicks-Henne            CST
#   parameters    y of the control points      amplitude of bumps     weights of Bernstein polynomials
#   baseline      the y of the airfoil         0                      a fit of the airfoil
#   settings      control points, kernel, R    peaks, width t         class N1, N2, trailing edge dz
#
# CSTDesign(ap0, n; dz, N1, N2) fits y(x) = x^N1 (1 - x)^N2 Σ w_i B_i(x) ± dz x to the airfoil.
# N1 = 0.5 and N2 = 1 give a round nose and a sharp tail; dz is half the thickness of the trailing
# edge: nothing (the default) keeps the airfoil's, 0 closes it.
# ---------------------------------------------------------------------------
control_points(n) = collect(LinRange(0.05, 0.95, n))
parametrizations = [
    "RBF" => n -> RBFDesign(RBFGeometry(ControlPoints(control_points(n), control_points(n)),
        RBFFunctionLocalSupport(RBF_CP4, 0.5)), ap0),
    "Hicks-Henne" => n -> HicksHenneDesign(ap0, n; t=3),
    "CST" => n -> CSTDesign(ap0, n; dz=nothing, N1=0.5, N2=1.0)]
colors = Dict("RBF" => "#257de0", "Hicks-Henne" => "#f47230", "CST" => "#00b894")
ink = "#666666"

x = collect(LinRange(0, 1, 401))      # stations along the chord

# How far the surface moves per unit change of parameter i of the design d, at the stations x.
# The three designs are linear in their parameters: any move of the surface is a sum of these
velocity(d, i) = surface_velocity(d, i, parameter_side(d, i)).(x)
top_parameters(d) = [i for i in eachindex(design_parameters(d)) if parameter_side(d, i) === :top]

# ---------------------------------------------------------------------------
# 1. One parameter of each design: the upper one that moves the surface most near x = 0.4,
#    scaled so that the largest move of the surface is 0.02 chords
# ---------------------------------------------------------------------------
n = 8               # parameters per surface
x_moved = 0.4
largest_move = 0.02

p1 = plot(; title="One parameter of each design ($n per surface)", ylabel="Δy / c", legend=:topright, gridalpha=0.15)
p2 = plot(; xlabel="x / c", ylabel="y / c", aspect_ratio=:equal, legend=false, grid=false, ylims=(-0.12, 0.14))
x0, y0, _ = selig(ap0)
plot!(p2, x0, y0; color=ink, ls=:dash)

moved = map(parametrizations) do (name, design)
    d = design(n)
    i = argmin(i -> abs(x[argmax(abs.(velocity(d, i)))] - x_moved), top_parameters(d))
    v = velocity(d, i)
    w = design_parameters(d)
    w[i] += largest_move / maximum(abs, v)
    ap = airfoil_points(with_design_parameters(d, w))

    Δy = v * largest_move / maximum(abs, v)
    plot!(p1, x, Δy; lw=2, color=colors[name], label=name)
    xs, ys, _ = selig(ap)
    plot!(p2, xs, ys; lw=2, color=colors[name])
    # the part of the chord that moves by more than a tenth of the largest move
    @info "$name: parameter $i changes by $(round(largest_move / maximum(abs, v), sigdigits=2)), and " *
          "$(round(Int, 100 * count(>(largest_move / 10), abs.(Δy)) / length(x))) % of the upper surface moves"
    name => ap
end
savefig(plot(p1, p2; layout=grid(2, 1, heights=[0.62, 0.38]), size=(900, 720), xlims=(-0.02, 1.02), titlefontsize=13,
        left_margin=15Plots.mm, right_margin=5Plots.mm, top_margin=4Plots.mm, bottom_margin=4Plots.mm), joinpath(outdir, "one_parameter.png"))

# ---------------------------------------------------------------------------
# 2. The same target for every design: the baseline with the camber of a NACA 4412.
#    The parameters come from a least-squares fit of the move of the surface. The errors are those
#    of the settings above: change R, the kernel or t, and look again
# ---------------------------------------------------------------------------
target_move = camber(AirfoilPoints(naca4("4412")...), x)

function fit(d)
    A = stack(velocity(d, i) for i in top_parameters(d))    # one column per upper parameter
    a = A \ target_move
    return A * a
end

numbers = [2, 3, 4, 6, 8, 10, 12]
p3 = plot(; title="Move of the upper surface, 4 parameters", xlabel="x / c", ylabel="Δy / c", legend=:bottom, gridalpha=0.15)
plot!(p3, x, target_move; color=ink, ls=:dash, lw=2, label="target: camber of a NACA 4412")
p4 = plot(; title="Largest error of the fit", xlabel="parameters per surface", ylabel="error / c", yscale=:log10,
    legend=:topright, gridalpha=0.15, xticks=numbers)
for (name, design) in parametrizations
    plot!(p3, x, fit(design(4)); lw=2, color=colors[name], label=name)
    errors = [maximum(abs, fit(design(m)) - target_move) for m in numbers]
    plot!(p4, numbers, errors; lw=2, color=colors[name], marker=:circle, ms=5, markerstrokecolor=:white, label=name)
    @info "$name: the target within " * join(["$(round(e, sigdigits=2)) ($m)" for (m, e) in zip(numbers, errors)], ", ") *
          " chords (parameters per surface)"
end
savefig(plot(p3, p4; layout=(1, 2), size=(1300, 560), titlefontsize=13, left_margin=15Plots.mm, right_margin=5Plots.mm,
        top_margin=4Plots.mm, bottom_margin=10Plots.mm), joinpath(outdir, "target.png"))

# ---------------------------------------------------------------------------
# 3. The mesh follows the airfoil: the baseline is meshed once, and its mesh moves to each
#    airfoil of 1 (EX_Mesh_Deformation.jl has the settings of that motion). The CST design is a
#    fit, not ap0 itself: its displacement includes the error of the fit, about 1e-4 chords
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
displacements = with_petsc(AdjointSolverParameters(); stage="the mesh motion") do
    mesh_displacements(am, last.(moved), case)
end
writevtk(Triangulation(am.problem.model), joinpath(outdir, "mesh");
    cellfields=["displacement_$(replace(name, "-" => ""))" => dh for (name, dh) in zip(first.(moved), displacements)])
@info "The pictures and mesh.pvtu are in $outdir"
