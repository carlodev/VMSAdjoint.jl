# The three morphing methods compared (phase 3, INTEGRATION.md): the steady CD
# and CL gradient of the figure case (figure_case.jl: NACA 0012, AoA 2.5°,
# Re 1000, the stored AirfoilGmsh mesh) for each of AirfoilTools' designs.
# One primal and two adjoints serve every design: each gradient is the same
# surface sensitivity projected on that design's V_i·n.
#
#   julia +1.12.6 --startup-file=no --project=. test/reference/morphing_case.jl analytic [--out=DIR]
#   julia +1.12.6 --startup-file=no --project=. test/reference/morphing_case.jl fd DESIGN [--out=DIR]
#   julia +1.12.6 --startup-file=no --project=. test/reference/morphing_case.jl merge [--out=DIR]
#   julia +1.12.6 --startup-file=no test/reference/plot_morphing.jl [--out=DIR]
#
# - analytic: the primal (Picard to 1e-10), the CD and CL adjoints, and for
#   every design the analytic gradient (compute_gradient, AirfoilTools' surface
#   velocity) and the mesh-motion gradient on the same mesh
#   (mesh_motion_gradient, (dh·n)/δ): the exit comparison of phase 3. Also the
#   reference figure's single-bump line (SingleBumpRBF). Writes
#   analytic_<design>.csv.
# - fd DESIGN: central finite differences of CD and CL at six parameters of the
#   design (near the LE, at mid-chord and near the TE, on each side), on the
#   baseline mesh deformed to the airfoil moved by ±δᵢVᵢ: the design-frame
#   vertical move of parameter i, of size δᵢ = 5e-4 / max|Vᵢ| (5e-4 chords at
#   most). Writes fd_<design>.csv. The designs run in separate processes.
# - merge: morphing_<design>.csv, `i, side, x, dCD, dCL, dCD_mm, dCL_mm,
#   dCD_fd, dCL_fd` (FD empty where not computed). x is the RBF station, the HH
#   peak, or for CST the maximum of C·Bᵢ.
#
# The designs, on the NACA 0012 of examples/n0012.csv:
# - rbf: the figure's 20 + 20 control points with AirfoilTools v2's parameters
#   (cardinal functions);
# - hh: Hicks-Henne, 20 + 20 bumps (t = 3) peaking at the figure's stations;
# - hhcos: Hicks-Henne, 8 + 8 bumps on AirfoilTools' cosine peaks (no FD);
# - cst: CST, 10 + 10 weights. Its baseline is the fit of the NACA 0012, not the
#   airfoil of the mesh; the gradient uses the CST velocities C(x)·Bᵢ(x) on the
#   n0012.csv mesh and ignores the fit error (< 1e-4), and so does the FD.
#
# In morphing/, the gradients are of 2026-12-22 and the FD points (fd_<design>.csv) of
# 2026-12-18, before the adjoint and the Picard primal fixed the whole velocity on `limits`:
# that moved the gradients by at most 0.5 % (relative L2), so the FD was not run again.
#
# Steady only; run by hand, not by Pkg.test(). DIR defaults to
# test/reference/morphing.

include(joinpath(@__DIR__, "figure_case.jl"))
using Gridap: get_free_dof_values
using Printf

const MORPHING_DESIGNS = (:rbf, :hh, :hhcos, :cst)
const FD_DESIGNS = (:rbf, :hh, :cst)
const FD_SIZE = 5e-4      # largest surface move of an FD step, in chords

"The designs of the comparison, on the airfoil of the figure case."
function morphing_designs(rbfd)
    ap0 = airfoil_points(rbfd)
    px = collect(LinRange(0.05, 0.95, 20))
    return Dict(:rbf => rbfd,
                :hh => HicksHenneDesign(ap0, px, px; t=3),
                :hhcos => HicksHenneDesign(ap0, 8; t=3),
                :cst => CSTDesign(ap0, 10))
end

"The chordwise position that labels parameter i of `d`: the RBF station, the HH peak, the maximum of the CST velocity."
function parameter_x(d, i)
    side = parameter_side(d, i)
    d isa RBFDesign && return side === :top ? d.rbfg.control_points.cu[i] : d.rbfg.control_points.cl[i-length(d.cy.cu)]
    d isa HicksHenneDesign && return side === :top ? d.h_top[i] : d.h_bottom[i-length(d.h_top)]
    xs = range(0, 1; length=2001)
    v = surface_velocity(d, i, side)
    return xs[argmax(abs.(v.(xs)))]
end

"The six FD parameters of `d`: the first, the middle and the last of each surface."
function fd_parameters(d)
    n = length(design_parameters(d))
    nu = count(i -> parameter_side(d, i) === :top, 1:n)
    return [1, cld(nu, 2), nu, nu + 1, nu + cld(n - nu, 2), n]
end

"`ap` moved by `t` times the surface velocity of parameter i of `d`: vertically in the design frame."
function moved_airfoil(ap::AirfoilPoints, d, i, t)
    f = design_frame(d)
    a = to_design(f, ap)
    vu, vl = surface_velocity(d, i, :top), surface_velocity(d, i, :bottom)
    xu, yu = to_physical(f, a.xu, a.yu .+ t .* vu.(a.xu))
    xl, yl = to_physical(f, a.xl, a.yl .+ t .* vl.(a.xl))
    return AirfoilPoints(xu, yu, xl, yl)
end

"The largest |Vᵢ| of parameter i of `d` over the stations of `ap` (design frame)."
function max_velocity(ap, d, i)
    a = to_design(design_frame(d), ap)
    return max(maximum(abs, surface_velocity(d, i, :top).(a.xu)), maximum(abs, surface_velocity(d, i, :bottom).(a.xl)))
end

const MORPHING_SOLVERP = AdjointSolverParameters(picard=PicardParameters(tol=1e-10, maxiter=200))

"The baseline: the case, the model on the stored AirfoilGmsh mesh, the converged primal and CD, CL."
function morphing_baseline()
    (; rbfd, case) = figure_case(:steady)
    am = AirfoilModel(rbfd, figure_mesh(:ag, rbfd, case), case)
    primal = solve_inc_primal(am, case, :steady; solverp=MORPHING_SOLVERP)
    _, (CD, CL) = obj_fun(am, case, primal.uh, primal.ph, ThickPenalty(active=false), first)
    @info "baseline: CD = $CD, CL = $CL, Picard $(primal.picard.status) in $(primal.picard.iterations) sweeps"
    return (; rbfd, case, am, primal, CD, CL)
end

function write_rows(file, header, rows)
    open(file, "w") do io
        println(io, header)
        foreach(r -> println(io, join(r, ",")), rows)
    end
end

function run_analytic(out)
    (; rbfd, case, am, primal, CD, CL) = morphing_baseline()
    (; uh, ph) = primal
    solver = AdjSolver(δ=1e-4)
    ψ = Dict(:CD => solve_inc_adj(am, case, [-1.0, 0.0], :steady, uh, ph).ϕu,
             :CL => solve_inc_adj(am, case, [0.0, -1.0], :steady, uh, ph).ϕu)
    designs = morphing_designs(rbfd)
    for name in (MORPHING_DESIGNS..., :bump)
        d = name === :bump ? SingleBumpRBF(rbfd) : designs[name]
        t = @elapsed begin
            ga = Dict(k => compute_gradient(am, d, case, uh, ψ[k]) for k in (:CD, :CL))
            gm = name === :bump ? Dict(k => fill(NaN, length(ga[k])) for k in (:CD, :CL)) :
                 with_petsc(MORPHING_SOLVERP; stage="the mesh motion of $name") do   # the mesh motion needs a session
                     Dict(k => mesh_motion_gradient(am, d, case, solver, uh, ψ[k]) for k in (:CD, :CL))
                 end
        end
        dd = name === :bump ? rbfd : d
        rows = [(i, parameter_side(dd, i), parameter_x(dd, i), repr(ga[:CD][i]), repr(ga[:CL][i]),
                 repr(gm[:CD][i]), repr(gm[:CL][i])) for i in eachindex(ga[:CD])]
        write_rows(joinpath(out, "analytic_$name.csv"), "i,side,x,dCD,dCL,dCD_mm,dCL_mm", rows)
        if name !== :bump
            rel(k) = norm(ga[k] - gm[k]) / norm(gm[k])
            @info @sprintf("%s: %.0f s; analytic vs mesh motion, relative L2: CD %.2e, CL %.2e; largest per parameter (of the largest component): CD %.2e, CL %.2e",
                           name, t, rel(:CD), rel(:CL), maximum(abs, ga[:CD] - gm[:CD]) / maximum(abs, gm[:CD]),
                           maximum(abs, ga[:CL] - gm[:CL]) / maximum(abs, gm[:CL]))
        end
    end
    write_rows(joinpath(out, "baseline.csv"), "CD,CL", [(repr(CD), repr(CL))])
end

function run_fd(name::Symbol, out)
    name in FD_DESIGNS || error("FD runs for $(join(FD_DESIGNS, ", ")), got $name")
    (; rbfd, case, am, primal) = morphing_baseline()
    d = morphing_designs(rbfd)[name]
    ap0 = am.airfoil
    rows = []
    for i in fd_parameters(d)
        δ = FD_SIZE / max_velocity(ap0, d, i)
        CDCL = map((δ, -δ)) do t
            ap1 = moved_airfoil(ap0, d, i, t)
            with_petsc(MORPHING_SOLVERP; stage="the FD of $name, parameter $i") do   # its mesh motion and its primal
                model1, _ = deform_airfoil_mesh(am, ap1, case)
                am1 = AirfoilModel(ap1, model1, case)
                p = solve_inc_primal(am1, case, :steady; solverp=MORPHING_SOLVERP,
                                     uh0=get_free_dof_values(primal.uh), ph0=get_free_dof_values(primal.ph))
                p.picard.status === :maxiter && @warn "FD primal of $name parameter $i did not converge"
                last(obj_fun(am1, case, p.uh, p.ph, ThickPenalty(active=false), first))
            end
        end
        dCD, dCL = (CDCL[1] - CDCL[2]) ./ 2δ
        @info "FD $name parameter $i (δ = $δ): dCD = $dCD, dCL = $dCL"
        push!(rows, (i, repr(δ), repr(dCD), repr(dCL)))
        write_rows(joinpath(out, "fd_$name.csv"), "i,delta,dCD_fd,dCL_fd", rows)   # as each parameter is done
    end
end

read_rows(file) = (lines = readlines(file); [split(l, ",") for l in lines[2:end]])

function run_merge(out)
    for name in (MORPHING_DESIGNS..., :bump)
        rows = read_rows(joinpath(out, "analytic_$name.csv"))
        fdfile = joinpath(out, "fd_$name.csv")
        fd = isfile(fdfile) ? Dict(parse(Int, r[1]) => (r[3], r[4]) for r in read_rows(fdfile)) : Dict()
        merged = [(r..., get(fd, parse(Int, r[1]), ("", ""))...) for r in rows]
        write_rows(joinpath(out, "morphing_$name.csv"), "i,side,x,dCD,dCL,dCD_mm,dCL_mm,dCD_fd,dCL_fd", merged)
    end
    println("morphing_<design>.csv written in $out")
end

if abspath(PROGRAM_FILE) == @__FILE__
    out = abspath(mkpath(cli_option("out", joinpath(FIGURE_DIR, "morphing"))))
    args = filter(!startswith("--"), ARGS)
    isempty(args) && error("give a mode: analytic, fd DESIGN, or merge")
    mode = args[1]
    cd(mktempdir()) do
        mode == "analytic" ? run_analytic(out) :
        mode == "fd" ? run_fd(Symbol(args[2]), out) :
        mode == "merge" ? run_merge(out) : error("unknown mode $mode")
    end
end
