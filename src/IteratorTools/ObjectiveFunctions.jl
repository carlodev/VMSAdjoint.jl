#############################################################################
# Aerodynamic coefficients, objective function and its derivative
#############################################################################

"""
    force_reference(physicalp or case)

The reference of the force coefficients, `C∞ = ½ c u∞²` (ρ = 1): the dynamic pressure times the chord. The
coefficients ([`compute_airfoil_coefficients`](@ref)) and the gradient ([`sensitivity_integral`](@ref)) divide by it.
"""
force_reference(physicalp::PhysicalParameters) = 0.5 * physicalp.c * physicalp.u_in_mag^2
force_reference(case::Airfoil) = force_reference(case.simulationp.physicalp)

"""
    compute_airfoil_coefficients(uh, ph, sides, physicalp)

Collective. Drag and lift summed over the `sides` of the airfoil (SVMS
`WallForce`s, as in `AdjFEProblem.sides`), normalized by the dynamic-pressure
reference: `(CD, CL)`, on every rank. The force of each side is SVMS's
`wall_force`, the pressure and viscous traction integrated over its faces (each
face once) and summed over the parts; drag and lift are its x and y components
(the spanwise force of a 3D mesh is dropped).
"""
function compute_airfoil_coefficients(uh, ph, sides, physicalp::PhysicalParameters)
    q = force_reference(physicalp)
    F = sum(values(sides)) do w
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
    physicalp = vbcase.simulationp.physicalp
    CD, CL = compute_airfoil_coefficients(uh, ph, am.problem.sides, physicalp)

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
