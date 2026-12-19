####################################################################
#STEADY ADJOINT
####################################################################

"""
    equations_adjoint(simcase, prob::AdjFEProblem, uh, time_dep::Symbol; ph = nothing, uh_prev = nothing)

Forms of the adjoint, linearized about the primal velocity `uh`, with the
stabilization coefficients of `prob`. `time_dep ∈ (:steady, :unsteady)`.

When the primal has SVMS's second VMS term (`VMS(order; reynolds_stress = true)`,
`has_reynolds_stress`), the adjoint has its counterpart ([`adjoint_vms2_test`](@ref)),
which needs the primal momentum residual: the primal pressure `ph`, and when
unsteady the primal velocity `uh_prev` one time step before `uh`. Without it, `ph`
and `uh_prev` are not used.
"""
function equations_adjoint(simcase::Airfoil, prob::AdjFEProblem, uh, time_dep::Symbol; ph=nothing, uh_prev=nothing)
    equations_adjoint(simcase, prob, uh, Val(time_dep); ph, uh_prev)
end

"""
    adjoint_conservation(uh)

Steady conservation equations of the adjoint problem 
"""
function adjoint_conservation(uh)
    Rmadj(u, p) =  - ∇(p) - transpose(∇(u)) ⋅ uh - ∇(u)⋅uh
    Rcadj(u) = -1 .* (∇ ⋅ (u))
    return Rmadj, Rcadj
end

"""
    adjoint_vms2_test(∇v, u′)

The test factor of the adjoint VMS2 term at a point, `-(∇v⋅u′ + u′⋅∇v)`, with the
primal fine-scale velocity `u′ = τm Rm`. Contracted with `τm Rmadj(u, p)`, it gives

  -∫ τm² ∇v ⊙ (Rmadj ⊗ Rm + Rm ⊗ Rmadj) dΩ = -∫ τm² Rmadj⋅(∇v⋅Rm + Rm⋅∇v) dΩ

on the left-hand side: the owner's right-hand-side term 2∫ τm² Rmadj⋅[∇(v)⋅Rm] dΩ
(INTEGRATION.md, phase 4) with both index orders, since ∇v is not symmetric
(owner, 2026-12-18), and implicit: it is linear in the adjoint unknowns. It is the
cross term of the adjoint and the primal fine scales, the counterpart of SVMS's
`∇v ⊙ (u′ ⊗ u′)` (`vms2_rhs`); like the other stabilization terms of the adjoint,
not the exact transpose of the primal's. In Gridap, `(∇v)ᵢⱼ = ∂ᵢvⱼ`: `∇v⋅u′`
contracts `j`, `u′⋅∇v` contracts `i`.
"""
adjoint_vms2_test(∇v, u′) = -(∇v ⋅ u′ + u′ ⋅ ∇v)

"""
    primal_fine_scale_velocity(Tm, uh, ph, uh_prev, simcase) -> CellField

`u′ = τm Rm`, with SVMS's momentum residual `Rm = (uh - uh_prev)/dt + (uh⋅∇)uh + ∇ph`
(`momentum_residual`, the residual of its `vms2_rhs`). The steady adjoint passes
`uh_prev = nothing`: on the mean flow the time term is zero. One pointwise function,
as in SVMS: `u′` enters the test factor twice, and a CellField expression would be
evaluated once per occurrence.
"""
function primal_fine_scale_velocity(Tm, uh, ph, uh_prev, simcase::Airfoil)
    isnothing(ph) && throw(ArgumentError(
        "the adjoint VMS2 term (VMS(order; reynolds_stress = true)) needs the primal pressure: pass `ph`"))
    (; dt) = time_params(simcase)
    # SegregatedVMSSolver.Equations.momentum_residual is not public in SVMS: one formula for both packages
    Rm = SegregatedVMSSolver.Equations.momentum_residual
    if isnothing(uh_prev)
        return ((τ, u, ∇u, ∇p) -> τ * Rm(u, u, ∇u, ∇p, dt)) ∘ (Tm, uh, ∇(uh), ∇(ph))
    else
        return ((τ, u, u_prev, ∇u, ∇p) -> τ * Rm(u, u_prev, ∇u, ∇p, dt)) ∘ (Tm, uh, uh_prev, ∇(uh), ∇(ph))
    end
end

"""
    equations_adjoint(simcase, prob, uh, ::Val{:steady}; ph = nothing, uh_prev = nothing)

Steady adjoint equations.
Symbol convention: O. Soto, & R. Lohner. (2004). On the Boundary Computation of Flow Sensitivities. https://doi.org/10.2514/6.2004-112

The SUPG, VMS1 and (with the primal's) VMS2 terms share the trial factor
`τm Rmadj(u, p)`: their test factors are added first, and it is contracted once, as
in SVMS's `segregated_equations` (every operation between a test and a trial basis
is a pass over quadrature points × test × trial values).
"""
function equations_adjoint(simcase::Airfoil, prob::AdjFEProblem, uh, ::Val{:steady}; ph=nothing, uh_prev=nothing)
    (; ν) = physical_params(simcase)
    D = space_dim(simcase)
    (; dΩ, stab_coeff) = prob

    Tm = SegregatedVMSSolver.Equations.momentum_stabilization(uh, stab_coeff, simcase)
    Tc = SegregatedVMSSolver.Equations.continuity_stabilization(uh, stab_coeff, simcase)

    Rmadj, Rcadj = adjoint_conservation(uh)

    TRm(u, p) = Tm * Rmadj(u, p)

    # test factors of τm Rmadj(u, p)
    w_supg(v, q) = - transpose(∇(v)) ⋅ uh - ∇(v)⋅uh - ∇(q)
    w_vms1(v) = -uh ⋅ (∇(v))'
    w_stab = if has_reynolds_stress(simcase)
        u′ = primal_fine_scale_velocity(Tm, uh, ph, uh_prev, simcase)
        (v, q) -> w_supg(v, q) + w_vms1(v) + adjoint_vms2_test ∘ (∇(v), u′)
    else
        (v, q) -> w_supg(v, q) + w_vms1(v)
    end

    ADJBᴳ((u, p), (v, q)) = ∫(ν * ∇(v) ⊙ ∇(u) - q * (∇ ⋅ u))dΩ + ∫(v ⊙ Rmadj(u, p))dΩ

    ADJB_STAB((u, p), (v, q)) = ∫(w_stab(v, q) ⊙ TRm(u, p))dΩ +
            -1 * ∫( Tc ⋅ (∇ ⋅ v) ⊙ Rcadj(u))dΩ

    res_adj( (u, p), (v, q)) = ADJBᴳ((u, p), (v, q)) + ADJB_STAB((u, p), (v, q))
    
    # zero, but on both fields: on several parts, Gridap's linear θ-method sizes its
    # residual vector from the right-hand side alone, and one without q has no ghost
    # pressure entries, which the forms then add to (phase 5)
    rhs_adj((v,q)) = ∫(VectorValue(zeros(D)...) ⋅ v + 0.0 * q)dΩ

    return res_adj, rhs_adj
end



"""
    equations_adjoint(simcase, prob, uh, ::Val{:unsteady}; ph = nothing, uh_prev = nothing)

Unsteady adjoint equations: the steady forms plus the (stabilized) mass term. With
the primal's VMS2, the steady forms have its adjoint counterpart, with the primal
residual's time term `(uh - uh_prev)/dt`; like VMS1, it adds nothing to the mass term.
"""
function equations_adjoint(simcase::Airfoil, prob::AdjFEProblem, uh, ::Val{:unsteady}; ph=nothing, uh_prev=nothing)
    (; dΩ, stab_coeff) = prob
    has_reynolds_stress(simcase) && isnothing(uh_prev) && throw(ArgumentError(
        "the unsteady adjoint VMS2 term needs the primal velocity one time step before: pass `uh_prev`"))

    res_adj_s, rhs_adj_s = equations_adjoint(simcase, prob, uh, Val(:steady); ph, uh_prev)

    Tm = SegregatedVMSSolver.Equations.momentum_stabilization(uh, stab_coeff, simcase)


    time_sign = 1.0
    m_adj(t, (u, p), (v, q)) =   time_sign *∫(u ⋅ v)dΩ -  ∫( Tm ⋅ (-uh ⋅ ∇(v) - ∇(v) ⋅ uh - ∇(q)) ⋅ u)dΩ


    res_adj(t, (u, p), (v, q)) = res_adj_s( (u, p), (v, q))
    
    rhs_adj(t,(v,q)) = rhs_adj_s((v,q))


    return m_adj, res_adj, rhs_adj
end
