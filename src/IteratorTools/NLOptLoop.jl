"""
    solve_adjoint_optimization(adjp::AdjointProblem)

Optimize the design of `adjp` with NLopt (`adjp.solver.opt_alg`), within the
bounds `design_bounds(adesign, adjp.solver.bounds)`. The initial design is
meshed once, with the case's `AirfoilMesh`, into `MeshFiles/baseline...`; every
later design deforms that mesh (`design_model`). Each iteration appends a row to
`results/history.csv`.
"""
function solve_adjoint_optimization(adjp::AdjointProblem)
    @unpack solver = adjp
    @unpack opt_alg = solver

    #create initial
    w_init = design_parameters(adjp.adesign)

    #create bounds
    Ndes = length(w_init)
    lb, ub = design_bounds(adjp.adesign, solver.bounds)
    @info "Bounds of the design parameters" lb ub

    [@assert ub1 >= w1 >= lb1 "Parameter number:$(i) not valid: $(ub1) $(w1) $(lb1) not in-bound" for (i,(ub1,w1,lb1)) in enumerate(zip(ub,w_init,lb)) ]

    @info "Number of Design parameters: $Ndes"
    opt = NLopt.Opt(opt_alg, Ndes)
    NLopt.lower_bounds!(opt, lb)
    NLopt.upper_bounds!(opt, ub)

    baseline = AirfoilModel(adjp.adesign, adjp.vbcase; name="baseline")
    scache = SharedCache(0, nothing, adjp, baseline)

    opt_loop_obj = (x,g) -> f_and_∇f(x,g, scache)

    # L-BFGS optimizer with line search control
    #ls and step-options defined in the solver
    NLopt.min_objective!(opt, opt_loop_obj)

    min_f, min_x, ret = NLopt.optimize(opt, w_init)


    return true
end


"""
    SharedCache

State carried between the evaluations of the optimization loop: the iteration
count, what warm-starts the next primal (`warm`: the previous design's SVMS
field files, or its Picard fields; `nothing` before the first design and after a
remesh, see `solve_primal`), the problem, and the baseline model whose mesh every
design deforms (replaced when a design is remeshed, see `design_model`).
"""
mutable struct SharedCache{TA<:AdjointProblem}
    iter::Int64
    warm::Any
    adjp::TA
    baseline::AirfoilModel
end

"""
    f_and_∇f(w, grad, cache) -> J

One design of the optimization, in a PETSc session of its own (`with_petsc`):
the mesh of the design (the baseline mesh deformed to it), the primal
(`AdjSolver.primal`), the objective, the adjoint and the gradient, written to
`grad`. SVMS's output goes to `results/design_<iter>/`, with the design's summary
(`summary.jld2`, [`load_design`](@ref)), and one row to `results/history.csv`.
After each stage, `check_petsc_objects` warns about PETSc objects left alive.
"""
function f_and_∇f(w::Vector{Float64}, grad::Vector{Float64}, cache::SharedCache)
    @unpack adjp = cache
    @unpack vbcase, timesol, solver = adjp
    iter = cache.iter + 1
    @info "Iteration $iter started"
    println("Design parameters = $w")
    design_dir = joinpath("results", "design_$iter")
    mkpath(design_dir)

    fval, adj_sol, baseline, warm, d, Ju, Jt = with_petsc(solver.solverp; stage="design $iter") do
        # the design of the weights w, on the baseline mesh deformed to it
        d = design_at(adjp, w, iter)
        am, baseline = design_model(d, cache.baseline, vbcase, solver; name="design_$iter")
        writevtk(am.problem.model, joinpath(design_dir, "model"))
        # a remeshed design has another mesh: the previous fields cannot warm-start it
        warm_start = baseline === cache.baseline ? cache.warm : nothing
        check_petsc_objects("the mesh of design $iter")

        primal = solve_primal(am, vbcase, timesol[1]; primal=solver.primal, dir=joinpath(design_dir, "primal"),
            warm_start, solverp=solver.solverp)
        check_petsc_objects("the primal of design $iter")

        e = evaluate_design(am, d, adjp, primal; dir=design_dir, label="design $iter")
        e.fval, AdjSolution(iter, e.fval, e.CDCL, copy(w), e.g, am, e.adj_bc, primal.uh, primal.ph, e.uhadj, e.phadj),
            baseline, primal.warm, d, e.Ju, e.Jt
    end
    grad[:] = adj_sol.fgrad
    append_history_csv(joinpath("results", "history.csv"), adj_sol)
    save_design_summary(joinpath(design_dir, SUMMARY_FILE), adjp, d;
        surface_dir=solver.primal === :svms ? joinpath(design_dir, "primal", "surface") : nothing,
        iter, w, fval, adj_sol.CDCL, Ju, Jt)
    @info "Iteration $iter completed"

    cache.iter = iter
    cache.baseline = baseline
    cache.warm = warm
    return fval
end

"""
    design_at(adjp, w, iter) -> AirfoilDesign

The design of the optimization at iteration `iter` for the weights `w`: the design
of `adjp` with the parameters `w`, smoothed when the regularization of
`adjp.solver` is due at `iter` (`regularize_airfoil`). The optimization and the
separate-job mode (`primal_job`, `adjoint_job`) both build it here, so a design is
rebuilt from `w` and `iter` alone.
"""
design_at(adjp::AdjointProblem, w::AbstractVector{<:Real}, iter::Integer) =
    regularize_airfoil(with_design_parameters(adjp.adesign, collect(Float64, w)), Int64(iter),
                       adjp.solver.regularization)

"""
    evaluate_design(am, d, adjp, primal; dir, label) -> (; fval, CDCL, adj_bc, uhadj, phadj, Ju, Jt, g)

Everything of the design `d` after its primal: the objective `fval` and `CDCL`
from the primal fields `primal.uh`, `primal.ph` on the model `am`, the adjoint
(`adjp.timesol[2]`, written to `dir/adjoint`) with the adjoint boundary value
`adj_bc = -dJ/d[CD, CL]`, and the gradient `g`, the adjoint part `Ju` plus the
thickness-penalty part `Jt`. `primal.history` is the snapshot history the unsteady
adjoint needs (`nothing` when steady). Called in the design's PETSc session, by the
optimization (`f_and_∇f`) and by `adjoint_job`; `label` names the design in the
PETSc leak warning.
"""
function evaluate_design(am::AirfoilModel, d::AirfoilDesign, adjp::AdjointProblem, primal;
                         dir::AbstractString, label::AbstractString)
    (; J, vbcase, timesol, solver) = adjp
    (; uh, ph) = primal
    fval, CDCL = obj_fun(am, vbcase, uh, ph, solver.thick_penalty, J)
    adj_bc = -dJobj_fun(J, CDCL)   # the adjoint boundary value on the airfoil

    # the unsteady adjoint needs the primal history, and returns the wall-shear
    # correlation the gradient uses instead of the product of uh and uhadj
    adjoint = solve_inc_adj(am, vbcase, adj_bc, joinpath(dir, "adjoint"), timesol[2], uh, ph;
        solverp=solver.solverp, history=primal.history)
    check_petsc_objects("the adjoint of $label")

    # one surface integral per parameter, with AirfoilTools' surface velocity of
    # the design: no mesh motion per parameter (the mesh moved once)
    Ju = compute_gradient(am, d, vbcase, uh, adjoint.ϕu; wall_shear_corr=get(adjoint, :wall_shear_corr, nothing))
    Jt = penalty_gradient(d, solver.thick_penalty)
    @info "Adjoint Gradient: $Ju"
    @info "Thickness Penalty Gradient: $Jt"
    return (; fval, CDCL, adj_bc, uhadj=adjoint.ϕu, phadj=adjoint.ϕp, Ju, Jt, g=Ju + Jt)
end



"""
    append_history_csv(file, sol::AdjSolution)

Append one optimization iteration to `file`, writing the header first if the file
does not exist: `iter, J, CD, CL`, then the design parameters `w_i` and the
gradient `dJ_i`.
"""
function append_history_csv(file, sol::AdjSolution)
    N = length(sol.βv)
    if !isfile(file)
        open(file, "w") do io
            println(io, join(["iter", "J", "CD", "CL", ("w_$i" for i in 1:N)..., ("dJ_$i" for i in 1:N)...], ","))
        end
    end
    open(file, "a") do io
        println(io, join([string(sol.iter); repr.([sol.fitnessval; sol.CDCL; sol.βv; sol.fgrad])], ","))
    end
end
