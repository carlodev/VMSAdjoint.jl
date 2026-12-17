

function solve_adjoint_optimization(adjp::AdjointProblem)
    @unpack solver = adjp
    @unpack opt_alg = solver

    #create initial
    w_init = get_DesignParameters(adjp.adesign)

    #create bounds
    Ndes = length(w_init)
    lb,ub = bounds_w(adjp.adesign, Ndes, solver.bounds)

    [@assert ub1 >= w1 >= lb1 "Parameter number:$(i) not valid: $(ub1) $(w1) $(lb1) not in-bound" for (i,(ub1,w1,lb1)) in enumerate(zip(ub,w_init,lb)) ]

    @info "Number of Design parameters: $Ndes"
    opt = NLopt.Opt(opt_alg, Ndes)
    NLopt.lower_bounds!(opt, lb)
    NLopt.upper_bounds!(opt, ub)
    
    scache = SharedCache(-1, Float64[], Float64[], adjp)

    opt_loop_obj = (x,g) -> f_and_∇f(x,g, scache)
    
    # L-BFGS optimizer with line search control
    #ls and step-options defined in the solver
    NLopt.min_objective!(opt, opt_loop_obj)

    min_f, min_x, ret = NLopt.optimize(opt, w_init)

    
    return true
end



#Boundary conditions on design parameters

function bounds_w(adesign::RBFDesign, Ndes::Int64,bounds::DesignBounds )
    @unpack upper, lower, Δy = bounds
    Nhalf = Int(Ndes ÷ 2)
    lb = [-Δy .* ones(Nhalf);lower.* ones(Nhalf)]
    ub =[upper .* ones(Nhalf); Δy.* ones(Nhalf)]
    lb[1] = Δy
    ub[Nhalf+1] = -Δy
    
    @info "Bounds settings"
    println("lower:$lb")
    println("upper:$ub")
 
    [@assert ub1>lb1 for (ub1,lb1) in zip(ub,lb)]

    return lb,ub
end


function bounds_w(adesign::AirfoilCSTDesign,  Ndes::Int64, bounds::DesignBounds)
    @unpack upper, lower, nose, cross = bounds

    Nhalf = Ndes ÷ 2
    @assert Nhalf > 3 "CST bounds need more than 3 weights per side, got $Nhalf"

    # suction side (first Nhalf weights): the 3 leading-edge weights stay ≥ nose,
    # the rest may cross zero down to -cross; pressure side mirrored.
    lb = [fill(nose, 3); fill(-cross, Nhalf - 3); fill(lower, Nhalf)]
    ub = [fill(upper, Nhalf); nose; fill(-nose, 2); fill(cross, Nhalf - 3)]

    @info "Bounds settings"
    println("lower:$lb")
    println("upper:$ub")

    [@assert ub1 > lb1 "Inconsistent CST bounds: upper $ub1 <= lower $lb1" for (ub1, lb1) in zip(ub, lb)]

    return lb,ub
end


"""
    SharedCache

State carried between the evaluations of the optimization loop: the iteration
count, the free values of the previous design's primal (`uh0`, `ph0`, empty
before the first design), which warm-start the next primal when the number of
DOFs allows it, and the problem.
"""
mutable struct SharedCache{TA<:AdjointProblem}
    iter::Int64
    uh0::Vector{Float64}
    ph0::Vector{Float64}
    adjp::TA
end

function f_and_∇f(w::Vector{Float64}, grad::Vector{Float64}, cache::SharedCache)

    @unpack iter, adjp = cache
    uh0 = isempty(cache.uh0) ? nothing : cache.uh0
    ph0 = isempty(cache.ph0) ? nothing : cache.ph0
    @unpack J, adesign, vbcase, timesol,solver = adjp
    @unpack thick_penalty,regularization = solver

    meshinfo = vbcase.meshp.meshinfo
    physicalp = vbcase.simulationp.physicalp

    Ndes = length(w)
    
    iter = iter+1
    @info "Iteration $iter started"
    println("Design parameters = $w")


    #create the new airfoil model from the weights w
    adesign = create_AirfoilDesign(adesign,w)
    adesign = regularize_airfoil(adesign, iter, regularization) #design regularization
    model = generate_model(adesign, iter, 0.0, meshinfo, physicalp, "MeshFiles")
    
    writevtk(model, "model_$iter")
    am =  AirfoilModel(model, vbcase)


    #Solve Primal, warm-started from the previous design's solution when the
    #DOF layout allows it (see set_free_values!)
    filename = "sol_$(iter)"
    primal = solve_inc_primal(am, vbcase, filename, timesol[1];
        uh0=uh0, ph0=ph0, solverp=solver.solverp)
    (; uh, ph) = primal

    #### extract results from primal solution: Cp (and Cf)
    PressureCoefficient = get_aerodynamic_features(am, physicalp, uh, ph)
    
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

    δ = solver.δ #0.0001
    shift = CSTweights(Int(Ndes/2), δ)
    shiftv =   vcat(shift) #[δ,δ,δ,δ,δ...., -δ,-δ,-δ,-δ,.....]

    Ju,Jt = iterate_perturbation(shiftv,adesign,am, vbcase,solver, uh,uhadj;
        wall_shear_corr=get(adjoint, :wall_shear_corr, nothing))
    @info "Adjoint Gradient: $Ju"
    @info "Thickness Penalty Gradient: $Jt"
    grad[:] = Ju+Jt #update the gradients


    ### Save the Solution ###
    #update values iteration
    adj_sol = AdjSolution(iter, fval, CDCL, w, grad, am, adj_bc, PressureCoefficient, uh, ph, uhadj, phadj  )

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

function iterate_perturbation(shift::Vector{Float64}, adesign::AirfoilDesign, am::AirfoilModel, airfoil_case::Airfoil, solver::AdjSolver, uh,uhadj; wall_shear_corr=nothing)
    Ndes = length(shift)
    @unpack thick_penalty = solver

    Ji = zeros(Ndes)
    Jthickness = zeros(Ndes)
    for (i,ss) in enumerate(shift)
        @info "Perturbation Domain $i"

        # with solver.mesh_motion the baseline mesh is deformed instead of
        # remeshed: one factorization is shared by all Ndes perturbations, and
        # `dh` is the exact mesh velocity for the sensitivity kernel
        am_tmp, dh = perturbed_airfoil_model(adesign, i, ss, am, airfoil_case, solver, "MeshPerturb")

        Ji[i],Jthickness[i] = compute_sensitivity(am, am_tmp,adesign, i,ss, airfoil_case,thick_penalty, uh,uhadj;
            mesh_velocity=dh, wall_shear_corr=wall_shear_corr)

    end

    return Ji, Jthickness
end

