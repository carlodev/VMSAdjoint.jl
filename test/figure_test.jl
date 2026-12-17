# =============================================================================
# The acceptance test: the reference figure (test/reference/README.md)
#
# The steady CD and CL gradient of the figure case on the stored AirfoilGmsh
# mesh, checked against its baseline (to round-off) and against the owner's
# reference figure (signs and relative L2), by check_figure in
# test/reference/figure_case.jl. About 3 minutes after the other tests.
#
# Environment variables:
# - VMSADJOINT_FIGURE_MODES: the modes, comma-separated (default "steady";
#   "steady,unsteady" adds the unsteady mode, about an hour).
# - VMSADJOINT_FIGURE_OUT: the folder for the run CSVs (default: a temporary
#   one). CI keeps it; draw it with test/reference/plot_figure.jl --check=DIR.
# =============================================================================

include(joinpath(@__DIR__, "reference", "figure_case.jl"))

let modes = Symbol.(strip.(split(get(ENV, "VMSADJOINT_FIGURE_MODES", "steady"), ","))),
    out = mkpath(get(ENV, "VMSADJOINT_FIGURE_OUT", mktempdir())),
    control_px = figure_case().control_px

    for mode in modes
        res = run_figure_case(mode, mktempdir(); mesh=:ag)
        write_figure_csv(run_csv(out, mode, :ag), mode, res, control_px)
        check_figure(res, mode; mesh=:ag)
    end
end
