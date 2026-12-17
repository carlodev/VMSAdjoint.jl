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
    scache = SharedCache(-1, Float64[], Float64[], adjp, baseline)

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
count, the free values of the previous design's primal (`uh0`, `ph0`, empty
before the first design), which warm-start the next primal when the number of
DOFs allows it, the problem, and the baseline model whose mesh every design
deforms (replaced when a design is remeshed, see `design_model`).
"""
mutable struct SharedCache{TA<:AdjointProblem}
    iter::Int64
    uh0::Vector{Float64}
    ph0::Vector{Float64}
    adjp::TA
    baseline::AirfoilModel
end

function f_and_∇f(w::Vector{Float64}, grad::Vector{Float64}, cache::SharedCache)
    @unpack iter, adjp = cache
    uh0 = isempty(cache.uh0) ? nothing : cache.uh0
    ph0 = isempty(cache.ph0) ? nothing : cache.ph0
    @unpack J, adesign, vbcase, timesol,solver = adjp
    @unpack thick_penalty,regularization = solver

    iter = iter+1
    @info "Iteration $iter started"
    println("Design parameters = $w")


    #the design of the weights w, on the baseline mesh deformed to it
    adesign = with_design_parameters(adesign, w)
    adesign = regularize_airfoil(adesign, iter, regularization) #design regularization
    am, cache.baseline = design_model(adesign, cache.baseline, vbcase, solver; name="design_$iter")

    writevtk(am.problem.model, "model_$iter")


    #Solve Primal, warm-started from the previous design's solution when the
    #DOF layout allows it (see set_free_values!)
    filename = "sol_$(iter)"
    primal = solve_inc_primal(am, vbcase, filename, timesol[1];
        uh0=uh0, ph0=ph0, solverp=solver.solverp)
    (; uh, ph) = primal

    fval, CDCL = obj_fun(am, vbcase, uh,ph, thick_penalty, J)
    #### Adjoint Boundary Conditions
    #use the CLCD value to set the Boundary Condition

    adj_bc = -dJobj_fun(J, CDCL)

    #### Start Computing the Gradient ####

    # the unsteady adjoint needs the primal history, and returns the wall-shear
    # correlation the gradient uses instead of the product of uh and uhadj
    adjoint = solve_inc_adj(am, vbcase, adj_bc, "inc-adj-"*string( timesol[2]) *"-$iter", timesol[2], uh, ph;
        solverp=solver.solverp, history=get(primal, :history, nothing))
    uhadj, phadj = adjoint.ϕu, adjoint.ϕp

    shiftv = perturbation_steps(adesign, solver.δ)   # outward: +δ on the upper surface, -δ on the lower

    Ju,Jt = iterate_perturbation(shiftv,adesign,am, vbcase,solver, uh,uhadj;
        wall_shear_corr=get(adjoint, :wall_shear_corr, nothing))
    @info "Adjoint Gradient: $Ju"
    @info "Thickness Penalty Gradient: $Jt"
    grad[:] = Ju+Jt #update the gradients


    ### Save the Solution ###
    #update values iteration
    adj_sol = AdjSolution(iter, fval, CDCL, w, grad, am, adj_bc, uh, ph, uhadj, phadj)

    mkpath("results")
    append_history_csv(joinpath("results", "history.csv"), adj_sol)
    @info "Iteration $iter completed"

    ### update the cache
    cache.iter = iter
    cache.uh0 = copy(get_free_dof_values(uh))
    cache.ph0 = copy(get_free_dof_values(ph))



    return fval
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

"""
    iterate_perturbation(shift, adesign, am, airfoil_case, solver, uh, uhadj; wall_shear_corr=nothing) -> (Ji, Jthickness)

The gradient of the objective and of the thickness penalty, one design parameter
at a time: parameter `i` moved by `shift[i]`, the mesh of `am` deformed to it,
and the deformation `dh` as the mesh velocity of the sensitivity kernel. One
factorization of the mesh-motion operator serves every parameter.
"""
function iterate_perturbation(shift::Vector{Float64}, adesign::AirfoilDesign, am::AirfoilModel, airfoil_case::Airfoil, solver::AdjSolver, uh,uhadj; wall_shear_corr=nothing)
    Ndes = length(shift)
    @unpack thick_penalty = solver

    Ji = zeros(Ndes)
    Jthickness = zeros(Ndes)
    for (i,ss) in enumerate(shift)
        @info "Perturbation Domain $i"

        # the mesh velocity of parameter i; the deformed mesh itself is not needed
        _, dh = deform_airfoil_mesh(am, airfoil_points(perturbed_design(adesign, i, ss)), airfoil_case;
            χ=solver.mesh_stiffening)

        Ji[i],Jthickness[i] = compute_sensitivity(am, adesign, i, ss, airfoil_case, thick_penalty, uh, uhadj;
            mesh_velocity=dh, wall_shear_corr=wall_shear_corr)

    end

    return Ji, Jthickness
end
