# The picture of the morphing comparison (morphing_case.jl), drawn from its
# CSVs. Needs only Plots, which VMSAdjoint's environment does not have: run it
# in an environment that does, e.g. the default one.
#
#   julia +1.12.6 --startup-file=no test/reference/plot_morphing.jl [--out=DIR]
#
# DIR/morphing.png: one row per design, the CL and the CD gradient against the
# chordwise position x of each parameter, upper surface solid, lower dashed;
# the mesh-motion gradient as small dots, central FD as black diamonds. The RBF
# row also draws the reference figure's single-bump parameter (grey). The
# gradients of different designs cannot be compared value by value: their
# parameters differ.

using Plots

const TITLES = Dict("rbf" => "RBF, 20 + 20 (AirfoilTools v2: cardinal functions)",
                    "hh" => "Hicks-Henne, 20 + 20 bumps (t = 3) at the figure's stations",
                    "hhcos" => "Hicks-Henne, 8 + 8 bumps (t = 3) on cosine peaks",
                    "cst" => "CST, 10 + 10 weights (fit of the NACA 0012)")

parse_or_nan(s) = isempty(s) ? NaN : parse(Float64, s)

function read_morphing(file)
    rows = split.(readlines(file)[2:end], ",")
    col(k) = parse_or_nan.(getindex.(rows, k))
    return (; side=String.(getindex.(rows, 2)), x=col(3), dCD=col(4), dCL=col(5), dCD_mm=col(6), dCL_mm=col(7),
            dCD_fd=col(8), dCL_fd=col(9))
end

function plot_morphing(dir)
    bump = isfile(joinpath(dir, "morphing_bump.csv")) ? read_morphing(joinpath(dir, "morphing_bump.csv")) : nothing
    panels = []
    for name in ("rbf", "hh", "hhcos", "cst")
        file = joinpath(dir, "morphing_$name.csv")
        isfile(file) || continue
        r = read_morphing(file)
        for (k, coef) in ((:dCL, "CL"), (:dCD, "CD"))
            p = plot(; title="$(TITLES[name]): $coef", xlabel="x / c", ylabel="d$coef/dw", titlefontsize=9,
                     legend=:outerright, legendfontsize=7)
            if name == "rbf" && bump !== nothing
                for (s, ls) in (("top", :solid), ("bottom", :dash))
                    m = bump.side .== s
                    plot!(p, bump.x[m], getproperty(bump, k)[m]; lw=5, color=:lightgray, ls, label="figure's bump, $s")
                end
            end
            for (s, ls, c) in (("top", :solid, 1), ("bottom", :dash, 2))
                m = r.side .== s
                plot!(p, r.x[m], getproperty(r, k)[m]; lw=2, ls, color=c, marker=:circle, ms=3, label="analytic, $s")
                scatter!(p, r.x[m], getproperty(r, Symbol(k, :_mm))[m]; ms=2, color=:black, markerstrokewidth=0,
                         label=s == "top" ? "mesh motion" : "")
                fd = getproperty(r, Symbol(k, :_fd))[m]
                any(!isnan, fd) && scatter!(p, r.x[m], fd; marker=:diamond, ms=6, color=c, markerstrokecolor=:black,
                                            label="central FD, $s")
            end
            push!(panels, p)
        end
    end
    isempty(panels) && error("no morphing_<design>.csv in $dir")
    rows = length(panels) ÷ 2
    out = joinpath(dir, "morphing.png")
    savefig(plot(panels...; layout=(rows, 2), size=(1500, 400rows), left_margin=12Plots.mm, bottom_margin=6Plots.mm), out)
    return out
end

if abspath(PROGRAM_FILE) == @__FILE__
    o = filter(startswith("--out="), ARGS)
    println(plot_morphing(isempty(o) ? joinpath(@__DIR__, "morphing") : split(last(o), "="; limit=2)[2]))
end
