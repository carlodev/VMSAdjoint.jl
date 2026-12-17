"""
    equations_primal(simcase, prob::AdjFEProblem, uh, time_dep::Symbol)

Forms of the coupled primal, linearized about the velocity `uh`, from SVMS's
`segregated_equations` with the stabilization coefficients of `prob`.
`time_dep ∈ (:steady, :unsteady)`.
"""
function equations_primal(simcase::Airfoil, prob::AdjFEProblem, uh, time_dep::Symbol)
    equations_primal(simcase, prob, uh, Val(time_dep))
end

function equations_primal(simcase::Airfoil, prob::AdjFEProblem, uh, ::Val{:steady})
    (; dΩ, stab_coeff) = prob
    D = space_dim(simcase)

    _,_,Auu,Aup,Apu,App,_,_,_ = segregated_equations(uh, dΩ, stab_coeff, simcase)
    res_prim((u, p), (v, q)) = Auu(u,v) + Aup(p,v) + Apu(u,q) + App(p,q)

    rhs((v,q)) = ∫(VectorValue(zeros(D)...) ⋅ v)dΩ

    return res_prim, rhs
end



function equations_primal(simcase::Airfoil, prob::AdjFEProblem, uh, ::Val{:unsteady})
    (; dΩ, stab_coeff) = prob
    D = space_dim(simcase)
    Tuu,Tpu,Auu,Aup,Apu,App,_,_,rhs_v = segregated_equations(uh, dΩ, stab_coeff, simcase)
    
    m(t, (u, p), (v, q)) = Tuu(u,v) + Tpu(u,q)

    res_prim(t,(u, p), (v, q)) = Auu(u,v) + Aup(p,v) + Apu(u,q) + App(p,q)

    rhs(t,(v,q)) = ∫(VectorValue(zeros(D)...) ⋅ v)dΩ

    return m, res_prim, rhs
end

