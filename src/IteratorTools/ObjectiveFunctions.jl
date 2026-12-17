#############################################################################
# Aerodynamic coefficients, objective function and its derivative
#############################################################################

"""
    compute_airfoil_forces(uh, ph, nΓ, dΓ, ν)

Drag and lift over the airfoil boundary, accounting for pressure and viscous
stresses. `nΓ` must point outward with respect to the body. Dimension-generic:
drag/lift are the x/y components of the total force (spanwise force is dropped).
"""
function compute_airfoil_forces(uh::SingleFieldFEFunction, ph::SingleFieldFEFunction, nΓ::OperationCellField, dΓ::GenericMeasure, ν::Float64)
    IForce = ∫(-ph ⋅ nΓ + ν * (∇(uh) + transpose(∇(uh))) ⋅ nΓ)dΓ
    F = sum(IForce)
    return F[1], F[2]
end

"""
    compute_airfoil_coefficients(uh, ph, sides, physicalp)

Drag and lift summed over the `sides` of the airfoil (SVMS `WallForce`s, as in
`AdjFEProblem.sides`), normalized by the dynamic-pressure reference: `(CD, CL)`.

SVMS's `wall_force` computes the same integrals but reduces over the parts of a
distributed model only, so the serial models of today use
[`compute_airfoil_forces`](@ref) on each side's measure and normal.
"""
function compute_airfoil_coefficients(uh::SingleFieldFEFunction, ph::SingleFieldFEFunction, sides, physicalp::PhysicalParameters)
    @unpack c, u_in_mag, ν = physicalp

    q = 0.5 * c * u_in_mag^2 # dynamic pressure reference C∞ (ρ=1); must match compute_gradient

    forces = [compute_airfoil_forces(uh, ph, w.n_Γ, w.dΓ, ν) for w in values(sides)]
    D, L = sum(first, forces), sum(last, forces)
    CD = D / q
    CL = L / q

    @info "CL = $CL ; CD = $CD"

    return CD, CL
end

"""
    obj_fun(am::AirfoilModel, vbcase::Airfoil, uh, ph, thick_penalty, fun::Function)

Value of the objective function `fun([CD, CL])`, augmented with the
minimum-thickness penalty of the airfoil of `am` (the design's points, see
[`ThickPenalty`](@ref)). Returns `(fitness + penalty, [CD, CL])`.
"""
function obj_fun(am::AirfoilModel, vbcase::Airfoil, uh, ph, thick_penalty::ThickPenalty, fun::Function)
    physicalp = vbcase.simulationp.physicalp
    CD, CL = compute_airfoil_coefficients(uh, ph, am.problem.sides, physicalp)

    thick_pen = thickness_penalty(am, thick_penalty)
    fitnessval = fun([CD, CL])

    @info "fitnessval = $fitnessval ; thickness_penalty = $thick_pen"

    return fitnessval + thick_pen, [CD, CL]
end

"""
    dJobj_fun(fun::Function, CDCL::Vector{Float64})

Gradient of the objective function with respect to `[CD, CL]` via automatic
differentiation; its negative is the adjoint boundary condition on the airfoil.
"""
function dJobj_fun(fun::Function, CDCL::Vector{Float64})
    @assert length(CDCL) == 2
    ForwardDiff.gradient(fun, CDCL)
end
