#############################################################################
# Aerodynamic coefficients, objective function and its derivative
#############################################################################

"""
    force_reference(prob::AdjFEProblem, case)

The reference of the force coefficients, `C∞ = ½ c b u∞²` (ρ = 1): the dynamic pressure times the chord times the span
`b` of the mesh (`prob.span`; 1 in 2D), as SVMS's. So the coefficients ([`compute_airfoil_coefficients`](@ref)) and
the gradient ([`ShapeSensitivity`](@ref)), which divide by it, are per unit span in 3D.
"""
function force_reference(prob::AdjFEProblem, case::Airfoil)
    (; c, u_in_mag) = physical_params(case)
    return 0.5 * c * prob.span * u_in_mag^2
end

"""
    compute_airfoil_coefficients(uh, ph, prob::AdjFEProblem, case)

Collective. Drag and lift summed over the sides of the airfoil (`prob.sides`,
SVMS `WallForce`s), normalized by [`force_reference`](@ref), per unit span in 3D:
`(CD, CL)`, on every rank. The force of each side is SVMS's `wall_force`, the
pressure and viscous traction integrated over its faces (each face once) and
summed over the parts; drag and lift are its x and y components (the spanwise
force of a 3D mesh is dropped).
"""
function compute_airfoil_coefficients(uh, ph, prob::AdjFEProblem, case::Airfoil)
    q = force_reference(prob, case)
    F = sum(values(prob.sides)) do w
        pressure, viscous = wall_force(w, uh, ph)
        pressure .+ viscous
    end
    CD, CL = F[1] / q, F[2] / q
    @info_main "CL = $CL ; CD = $CD"
    return CD, CL
end

"""
    obj_fun(am::AirfoilModel, vbcase::Airfoil, uh, ph, thick_penalty, fun::Function)

Value of the objective function `fun([CD, CL])`, augmented with the
minimum-thickness penalty of the airfoil of `am` (the design's points, see
[`ThickPenalty`](@ref)). Returns `(fitness + penalty, [CD, CL])`.
"""
function obj_fun(am::AirfoilModel, vbcase::Airfoil, uh, ph, thick_penalty::ThickPenalty, fun::Function)
    CD, CL = compute_airfoil_coefficients(uh, ph, am.problem, vbcase)

    thick_pen = thickness_penalty(am, thick_penalty)
    fitnessval = fun([CD, CL])

    @info_main "fitnessval = $fitnessval ; thickness_penalty = $thick_pen"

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
