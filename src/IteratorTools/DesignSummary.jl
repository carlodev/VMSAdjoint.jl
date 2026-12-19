#############################################################################
# The per-design summary: <design folder>/summary.jld2
#############################################################################
#
# One file per design, to load in the REPL and compare designs (owner,
# 2026-12-18): written at the end of each design of the optimization
# (f_and_∇f, results/design_<k>/) and by adjoint_job (its folder). Plain values
# only (Int, Float64, String and vectors of them, in groups), so a file keeps
# loading when VMSAdjoint, AirfoilTools or Gridap change their types; no fields.
#
#   (root)      format_version, iter
#   case/       AoA, Re, u_in, chord, D, primal_mode, adjoint_mode,
#               primal_solver ("svms" or "picard"), time_window ([] without
#               one), packages/<name> (versions, and julia)
#   design/     type (the AirfoilTools type name), w (the optimizer's),
#               w_design (design_parameters of the design: differs from w after
#               a regularization, which sets a new RBF baseline)
#   airfoil/    xu, yu, xl, yl, name: AirfoilTools' airfoil_record of the
#               design's points (physical coordinates, before the rotation by
#               the angle of attack); summary_airfoil(r) gives the AirfoilPoints
#   objective/  J (with the penalty), CD, CL, penalty
#   gradient/   total, adjoint, penalty: dJ/dw and its two parts
#   surface/    SVMS's primal only (surface_coefficients): xc_top, cp_top,
#               cf_top, xc_bottom, cp_bottom, cf_bottom (leading to trailing
#               edge, Cf positive downstream), x_sep, window ([t_a, t_b]),
#               nsteps, CD, CL (SVMS's force integral on its surface export)
#
# AirfoilTools records only the airfoil (owner, 2026-12-18: "I just want to be
# able to replot the same airfoil"): the design is its type name and w_design,
# not a rebuildable design. Written on MAIN only (its callers wrap it in
# on_main): it reads SVMS's surface export and writes one file.
#############################################################################

const SUMMARY_FILE = "summary.jld2"
const SUMMARY_FORMAT_VERSION = 1

"The versions of Julia and of the packages of a run, name => version string (in `design.h5` and the summaries)."
function package_versions()
    v = Dict{String,String}("julia" => string(VERSION))
    for m in (parentmodule(@__MODULE__), AirfoilTools, AirfoilGmsh, SegregatedVMSSolver, Gridap)
        v[string(nameof(m))] = string(pkgversion(m))
    end
    return v
end

"""
    surface_coefficients(surface_dir, simcase) -> NamedTuple | nothing

Cp and Cf on both sides of the airfoil, and SVMS's lift and drag, from SVMS's
surface export in `surface_dir` (`svms_case` writes it): its `ReadAirfoilResults`,
with the sides from the exports of the side tags (`airfoil_surface(s, top, bottom)`),
averaged over the case's `time_window`, or at the last step without one. `nothing`
when the folder has no export of `airfoil`, `airfoil_top` and `airfoil_bottom`
(VA's Picard primal; a mesh without side tags: the sides never come from geometry).
No surface code of VA's own.
"""
function surface_coefficients(surface_dir::AbstractString, simcase::Airfoil)
    all(t -> isdir(joinpath(surface_dir, t)), ("airfoil", "airfoil_top", "airfoil_bottom")) || return nothing
    s = SurfaceData(surface_dir; tag="airfoil")
    top, bottom = SurfaceData(surface_dir; tag="airfoil_top"), SurfaceData(surface_dir; tag="airfoil_bottom")
    (; ν, u_in_mag, c) = physical_params(simcase)
    surf = airfoil_surface(s, top, bottom; α=angle_of_attack(simcase), chord=c)
    timep = time_params(simcase)
    steps = if timep.time_average
        ε = 1e-6 * timep.dt   # the round-off of the times, as SVMS's own averaging window
        time_steps(s; from=timep.time_window[1] - ε, to=timep.time_window[2] + ε)
    else
        [lastindex(s.times)]
    end
    isempty(steps) && error("the surface export in $surface_dir has no step in the averaging window $(timep.time_window)")
    r = airfoil_coefficients(s, surf; μ=ν, u0=u_in_mag, rho=1.0, steps)
    return (; r.xc_top, r.cp_top, r.cf_top, r.xc_bottom, r.cp_bottom, r.cf_bottom, x_sep=Float64(r.x_sep),
            window=[s.times[first(steps)], s.times[last(steps)]], nsteps=length(steps), CD=Float64(r.CD), CL=Float64(r.CL))
end

"""
    design_summary(adjp, d; iter, w, fval, CDCL, Ju, Jt, surface = nothing) -> Dict{String,Any}

The summary of the design `d` of the problem `adjp` (layout in
`IteratorTools/DesignSummary.jl`), as `"group/key" => plain value`: the
optimizer's weights `w`, the objective `fval` (with the penalty) and `CDCL`, the
adjoint and penalty parts of the gradient `Ju` and `Jt`, and `surface`, from
[`surface_coefficients`](@ref) (`nothing`: no `surface` group).
"""
function design_summary(adjp::AdjointProblem, d::AirfoilDesign; iter::Integer, w::AbstractVector{<:Real},
                        fval::Real, CDCL::AbstractVector{<:Real}, Ju::AbstractVector{<:Real},
                        Jt::AbstractVector{<:Real}, surface=nothing)
    (; vbcase, timesol, solver) = adjp
    (; Re, u_in, c) = physical_params(vbcase)
    timep = time_params(vbcase)
    ap = airfoil_points(d)
    s = Dict{String,Any}("format_version" => SUMMARY_FORMAT_VERSION, "iter" => Int(iter))
    s["case/AoA"] = Float64(angle_of_attack(vbcase))
    s["case/Re"] = Float64(Re)
    s["case/u_in"] = collect(Float64, u_in)
    s["case/chord"] = Float64(c)
    s["case/D"] = space_dim(vbcase)
    s["case/primal_mode"], s["case/adjoint_mode"] = String(timesol[1]), String(timesol[2])
    s["case/primal_solver"] = String(solver.primal)
    s["case/time_window"] = timep.time_average ? collect(Float64, timep.time_window) : Float64[]
    for (name, version) in package_versions()
        s["case/packages/$name"] = version
    end
    s["design/type"] = string(nameof(typeof(d)))
    s["design/w"] = collect(Float64, w)
    s["design/w_design"] = collect(Float64, design_parameters(d))
    for (k, v) in airfoil_record(ap)
        s["airfoil/$k"] = v
    end
    s["objective/J"], s["objective/CD"], s["objective/CL"] = Float64(fval), Float64(CDCL[1]), Float64(CDCL[2])
    s["objective/penalty"] = Float64(thickness_penalty(ap, solver.thick_penalty))
    s["gradient/total"] = collect(Float64, Ju .+ Jt)
    s["gradient/adjoint"], s["gradient/penalty"] = collect(Float64, Ju), collect(Float64, Jt)
    if surface !== nothing
        for (k, v) in pairs(surface)
            s["surface/$k"] = v
        end
    end
    return s
end

"Write the summary `summary` (`design_summary`) to `file`, through a temporary file renamed at the end."
function write_design_summary(file::AbstractString, summary::AbstractDict)
    tmp = file * ".tmp"
    jldopen(tmp, "w") do f
        for (k, v) in summary
            f[k] = v
        end
    end
    mv(tmp, file; force=true)
    return file
end

"""
    save_design_summary(file, adjp, d; surface_dir = nothing, kw...)

On MAIN only (`f_and_∇f` and `adjoint_job` call it in `on_main`). Write the
summary of the design `d` to `file`: [`design_summary`](@ref) with the keywords
`kw`, and Cp and Cf from SVMS's surface export in `surface_dir` (`nothing` for VA's
Picard primal, which has none). A failure warns and returns `nothing`: a summary
never stops an optimization.
"""
function save_design_summary(file::AbstractString, adjp::AdjointProblem, d::AirfoilDesign;
                             surface_dir::Union{Nothing,AbstractString}=nothing, kw...)
    try
        surface = surface_dir === nothing ? nothing : surface_coefficients(surface_dir, adjp.vbcase)
        return write_design_summary(file, design_summary(adjp, d; surface, kw...))
    catch e
        @warn "The summary $file was not written" exception = (e, catch_backtrace())
        return nothing
    end
end

# A JLD2 file or group as a NamedTuple, its groups as nested NamedTuples.
function group_namedtuple(g)
    ks = collect(keys(g))
    vals = map(k -> (v = g[k]; v isa JLD2.Group ? group_namedtuple(v) : v), ks)
    return NamedTuple{Tuple(Symbol.(ks))}(Tuple(vals))
end

"""
    load_design(file) -> NamedTuple
    load_design(dir, k) -> NamedTuple

The summary of one design (layout in `IteratorTools/DesignSummary.jl`), its groups
as nested named tuples: `r.objective.J`, `r.gradient.total`, `r.surface.cp_top`,
`r.case.packages`. With `dir` and `k`, the summary of design `k` of an
optimization run in `dir` (`results`, `dir/design_<k>/summary.jld2`). Without VA,
`JLD2.load(file)` gives the same values in a `Dict` with `"group/key"` keys.
"""
function load_design(file::AbstractString)
    isfile(file) || error("no design summary $file")
    return jldopen(group_namedtuple, file, "r")
end

load_design(dir::AbstractString, k::Integer) = load_design(joinpath(dir, "design_$k", SUMMARY_FILE))

"""
    load_designs(dir) -> Vector{NamedTuple}

The summaries of every design of the optimization run in `dir` (`results`), in the
order of the iterations (the folders `design_<k>`, by `k`).
"""
function load_designs(dir::AbstractString)
    ks = Int[]
    for name in readdir(dir)
        m = match(r"^design_(\d+)$", name)
        m !== nothing && isfile(joinpath(dir, name, SUMMARY_FILE)) && push!(ks, parse(Int, m.captures[1]))
    end
    return [load_design(dir, k) for k in sort!(ks)]
end

"""
    summary_airfoil(r) -> AirfoilPoints

The airfoil of a design summary `r` (`load_design`), to replot it: AirfoilTools'
`AirfoilPoints` of its airfoil record.
"""
summary_airfoil(r::NamedTuple) = AirfoilPoints(Dict{String,Any}(string(k) => v for (k, v) in pairs(r.airfoil)))
