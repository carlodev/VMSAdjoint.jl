# Draws figure.png from the CSV files that figure_case.jl writes next to this
# script: figure_<mode>.csv (VA's stored mesh, solid lines) and
# figure_ag_<mode>.csv (the AirfoilGmsh mesh, dashed lines). Needs only Plots,
# which VMSAdjoint's environment does not have: run it in an environment that
# does, e.g. the default one,
#
#   julia +1.12.6 --startup-file=no test/reference/plot_figure.jl
#
# figure_case.jl runs it that way at the end of every run.

using Plots

"`(dCD, dCL)` from a CSV written by figure_case.jl (`i, side, x, dCD, dCL`, after two header lines)."
function read_gradient_csv(file)
    rows = split.(readlines(file)[3:end], ",")
    return parse.(Float64, getindex.(rows, 4)), parse.(Float64, getindex.(rows, 5))
end

function plot_figure(dir=@__DIR__)
    xlabel = "design parameter (1-20 upper, 21-40 lower)"
    pL = plot(; xlabel, ylabel="CL gradient")
    pD = plot(; xlabel, ylabel="CD gradient")
    for (mesh, prefix, ls) in (("VA mesh", "figure_", :solid), ("AirfoilGmsh mesh", "figure_ag_", :dash)),
        (mode, color) in (("steady", 1), ("unsteady", 2))
        file = joinpath(dir, "$prefix$mode.csv")
        isfile(file) || continue
        dCD, dCL = read_gradient_csv(file)
        style = (; lw=ls === :solid ? 3 : 2, ls, color, marker=:circle, ms=ls === :solid ? 3 : 2, label="$mode, $mesh")
        plot!(pL, dCL; style...)
        plot!(pD, dCD; style...)
    end
    savefig(plot(pL, pD; layout=(1, 2), size=(1200, 450), left_margin=16Plots.mm,
        bottom_margin=10Plots.mm), joinpath(dir, "figure.png"))
end

if abspath(PROGRAM_FILE) == @__FILE__
    plot_figure()
end
