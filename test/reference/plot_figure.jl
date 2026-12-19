# The pictures of the acceptance test (figure_case.jl), drawn from its CSVs.
# Needs only Plots, which VMSAdjoint's environment does not have: run it in an
# environment that does, e.g. the default one. figure_case.jl runs it that way.
#
#   julia +1.12.6 --startup-file=no test/reference/plot_figure.jl              # figure.png
#   julia +1.12.6 --startup-file=no test/reference/plot_figure.jl --check=DIR  # DIR/figure_check.png
#
# figure.png: the stored CSVs next to this script, figure_<mode>.csv (VA's
# mesh, the reference, solid) and figure_ag_<mode>.csv (the AirfoilGmsh mesh,
# dashed).
#
# figure_check.png: the runs in DIR (run_<mesh>_<mode>.csv), one row per mode
# and one column per coefficient, each against its reference (grey band) and
# the stored baseline of its mesh (dashed). The references are figure_case.jl's
# (reference_csv): the figure for the steady mode, the steady baseline of the
# mesh for the unsteady mode (owner, 2026-12-19), whose panels also show the
# figure's unsteady curve (thin), made with the adjoint's former condition on
# `limits`.

using Plots

"`(dCD, dCL)` from a CSV written by figure_case.jl (`i, side, x, dCD, dCL`, after two header lines)."
function read_gradient_csv(file)
    rows = split.(readlines(file)[3:end], ",")
    return parse.(Float64, getindex.(rows, 4)), parse.(Float64, getindex.(rows, 5))
end

const XLABEL = "design parameter (1-20 upper, 21-40 lower)"

function plot_figure(dir=@__DIR__)
    pL = plot(; xlabel=XLABEL, ylabel="CL gradient")
    pD = plot(; xlabel=XLABEL, ylabel="CD gradient")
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

function plot_check(rundir; dir=@__DIR__)
    panels = []
    for mode in ("steady", "unsteady"), mesh in ("ag", "va")
        run = joinpath(rundir, "run_$(mesh)_$mode.csv")
        isfile(run) || continue
        # the reference, as figure_case.jl's reference_csv
        ref_file = joinpath(dir, mode == "steady" || mesh == "va" ? "figure_steady.csv" : "figure_$(mesh)_steady.csv")
        ref = read_gradient_csv(ref_file)
        ref_label = mode == "steady" ? "reference (figure, VA mesh)" : "reference: steady baseline ($(basename(ref_file)))"
        old = mode == "unsteady" ? read_gradient_csv(joinpath(dir, "figure_unsteady.csv")) : nothing
        # VA's mesh has the reference as its baseline: no separate line
        base_file = joinpath(dir, "figure_$(mesh)_$mode.csv")
        base = mesh != "va" && isfile(base_file) ? read_gradient_csv(base_file) : nothing
        new = read_gradient_csv(run)
        meshname = mesh == "va" ? "VA mesh" : "AirfoilGmsh mesh"
        for (k, name) in ((2, "CL"), (1, "CD"))
            p = plot(; title="$name gradient, $mode, $meshname", xlabel=XLABEL, ylabel="d$name/dw",
                legend=k == 2 ? :bottomleft : :topright, titlefontsize=11)
            lo, hi = extrema([ref[k]; new[k]; base === nothing ? Float64[] : base[k]; old === nothing ? Float64[] : old[k]])
            pad = 0.08 * (hi - lo)
            plot!(p; ylims=(lo - pad, hi + pad))
            plot!(p, [20.5, 20.5], [lo - pad, hi + pad]; color=:gray, ls=:dot, label="")
            plot!(p, ref[k]; lw=6, color=:lightgray, label=ref_label)
            old === nothing || plot!(p, old[k]; lw=1, color=:black, label="figure's unsteady curve (former adjoint BC)")
            base === nothing || plot!(p, base[k]; lw=2, ls=:dash, color=2, label="baseline ($(basename(base_file)))")
            scatter!(p, new[k]; ms=3, color=1, markerstrokewidth=0, label="this run")
            push!(panels, p)
        end
    end
    isempty(panels) && error("no run_<mesh>_<mode>.csv in $rundir")
    out = joinpath(rundir, "figure_check.png")
    rows = length(panels) ÷ 2
    savefig(plot(panels...; layout=(rows, 2), size=(1300, 450rows), left_margin=14Plots.mm,
        bottom_margin=8Plots.mm), out)
    return out
end

if abspath(PROGRAM_FILE) == @__FILE__
    check = filter(startswith("--check="), ARGS)
    isempty(check) ? plot_figure() : println(plot_check(split(last(check), "="; limit=2)[2]))
end
