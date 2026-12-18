#############################################################################
# The shape gradient: one surface integral per design parameter
#############################################################################
#
#   dJ/dw_i = (1/C∞) Σ_s ∫_{Γ_s} ν S (V_i^s · n) dΓ,   s ∈ {top, bottom, base}
#
# Γ_s, its measure and its normal n are the side tags' SVMS WallForces
# (AdjFEProblem.sides); V_i^s is AirfoilTools' surface_velocity of the design
# on that side (Interfaces.design_velocity); S is the wall-shear product of the
# primal and the adjoint. The boundary formula reads V·n on the airfoil only,
# so the gradient needs no mesh motion: one surface integral per parameter,
# with no step δ. The mesh moves once per design update, for the next primal.
#############################################################################

"""
    SingleBumpRBF(rbfd::RBFDesign)

The parameter of the owner's reference figure (`test/reference/`), for the control points of the RBF design `rbfd`:
parameter `i` moves the surface along the **mesh y axis** by a single RBF bump φᵢ centred on control point `i` (placed
in the design frame), and the gradient takes `δβ = +φᵢ` on `airfoil_top` for an upper parameter, `−φᵢ` on
`airfoil_bottom` for a lower one, and 0 elsewhere (the other surface, `airfoil_base`): the size of the move, not its
normal component.

The acceptance test keeps this parameter, so that its gradient can still be compared with the figure. It is not
AirfoilTools v2's RBF parameter: [`compute_gradient`](@ref) of `rbfd` itself takes AirfoilTools' `surface_velocity`,
which moves the surface by the cardinal function (not a single bump), perpendicular to the chord (not along y), and
the gradient takes its normal component (`test/reference/README.md`).
"""
struct SingleBumpRBF{T<:RBFDesign}
    rbfd::T
end

"The number of design parameters of `d` (an AirfoilTools design, or [`SingleBumpRBF`](@ref))."
num_parameters(d::AirfoilDesign) = length(design_parameters(d))
num_parameters(p::SingleBumpRBF) = num_parameters(p.rbfd)

"The faces of the side `w` (an SVMS `WallForce`): a Measure reaches its triangulation through its quadrature."
side_triangulation(w) = get_triangulation(w.dΓ.quad)

"""
    normal_velocity(d, i, simcase) -> (tag, w) -> CellField or nothing

The normal velocity `δβ = V_i·n` of design parameter `i` of `d` on each side of the airfoil, as a function of the side
tag and its SVMS `WallForce` `w`: a `CellField` on the faces of that side, or `nothing` where parameter `i` does not
move it.

- An AirfoilTools design: `V_i` is AirfoilTools' `surface_velocity(d, i, side)` in the mesh frame
  ([`Interfaces.design_velocity`](@ref)), evaluated at the quadrature points, dotted with the side's normal `n_Γ`.
  A parameter of one surface (`parameter_side`) does not move the other one.
- [`SingleBumpRBF`](@ref): the reference figure's `±φᵢ`.

The side is the mesh tag (`airfoil_top`, `airfoil_bottom`, `airfoil_base`), never the coordinates or the normal: a
mesh with only the tag `airfoil` throws.
"""
function normal_velocity(d::AirfoilDesign, i::Integer, simcase::Airfoil)
    AoA, D = angle_of_attack(simcase), space_dim(simcase)
    moved = parameter_side(d, i)
    return function (tag, w)
        side = tag_side(tag)
        side in (:top, :bottom) && moved in (:top, :bottom) && side !== moved && return nothing
        return CellField(design_velocity(d, i, tag, AoA, D), side_triangulation(w)) ⋅ w.n_Γ
    end
end

function normal_velocity(p::SingleBumpRBF, i::Integer, simcase::Airfoil)
    rbfd = p.rbfd
    α = deg2rad(angle_of_attack(simcase))
    moved = parameter_side(rbfd, i)
    sgn = moved === :top ? 1.0 : -1.0
    # The bump is placed in the design frame (the control point's x and y), and the mesh point is pulled back by the
    # angle of attack only, as the figure did (the isotropic kernel makes the frame free, only consistency matters).
    xr, yr = rbfd.rbfg.control_points[i], rbfd.cy[i]
    RB = rbfd.rbfg.RBFfun
    function φ(x)
        x1, y1 = rotate((Float64(x[1]), Float64(x[2])), α)
        return sgn * Float64(AirfoilTools.AirfoilRBF.fRBF(hypot(x1 - xr, y1 - yr), RB.support_radius, RB.fun))
    end
    return (tag, w) -> tag_side(tag) === moved ? CellField(φ, side_triangulation(w)) : nothing
end

"""
    sensitivity_integral(sides, uh, uhadj, ν, Vn, wall_shear_corr, C∞)

The boundary form of the shape derivative of the total-force objective (Sorgiovanni 2016, Eq. 3.78; Castro et al.),
summed over the sides `s` of the airfoil (SVMS `WallForce`s, `tag => w`, with the measure `w.dΓ` and the normal
`w.n_Γ`, from the body into the fluid):

    dJ/dβ = (1/C∞) Σ_s ∫_{Γ_s} ν S δβ dΓ,   S = ⟨∂ₙᵗv ⋅ ∂ₙᵗψ⟩

with v the primal velocity `uh`, ψ the adjoint velocity `uhadj`, ∂ₙᵗ the tangential wall-shear operator
[`tangential_normal_derivative`](@ref) (dimension-generic; in 2D the former kernel (∂v_t/∂n)(∂ψ_t/∂n)), and
`δβ = Vn(tag, w)` the normal velocity of the side (`nothing`: the side does not move).

- Steady or averaged flow: S is the product ∂ₙᵗv ⋅ ∂ₙᵗψ of the two fields.
- Unsteady flow: the unsteady adjoint returns the time-averaged product per side tag, `wall_shear_corr`, which keeps
  the primal–adjoint covariance that a product of time averages drops (Srinath & Mittal, JCP 2010, Eq. 12); when
  given, it is used instead.

`C∞ = ½ c u∞²` is the force-coefficient reference ([`force_reference`](@ref)).
"""
function sensitivity_integral(sides, uh, uhadj, ν, Vn, wall_shear_corr, C∞)
    J = 0.0
    for (tag, w) in sides
        δβ = Vn(tag, w)
        isnothing(δβ) && continue
        ∂ₙᵗ(u) = tangential_normal_derivative(u, w.n_Γ)
        wall_shear = isnothing(wall_shear_corr) ? ∂ₙᵗ(uh) ⋅ ∂ₙᵗ(uhadj) : wall_shear_corr[tag]
        J += sum(∫(ν * wall_shear * δβ)w.dΓ)
    end
    return J / C∞
end

"""
    compute_sensitivity(am, d, i, simcase, uh, uhadj; wall_shear_corr=nothing) -> dJ/dw_i

The derivative of the objective with respect to design parameter `i` of `d`, from the primal velocity `uh` and the
adjoint velocity `uhadj` on the mesh of `am`: one integral over the sides of the airfoil
([`sensitivity_integral`](@ref)) of the normal velocity of the parameter ([`normal_velocity`](@ref)). `d` is an
AirfoilTools design (its exact `surface_velocity`) or the reference figure's [`SingleBumpRBF`](@ref).

`wall_shear_corr` is the time-averaged wall-shear correlation per side that the unsteady adjoint returns
(`solve_inc_adj(:unsteady)`); without it, the steady product of `uh` and `uhadj` is used.

The thickness penalty is not included: see [`penalty_gradient`](@ref).
"""
function compute_sensitivity(am::AirfoilModel, d, i::Integer, simcase::Airfoil, uh, uhadj; wall_shear_corr=nothing)
    (; ν) = physical_params(simcase)
    return sensitivity_integral(am.problem.sides, uh, uhadj, ν, normal_velocity(d, i, simcase), wall_shear_corr,
                                force_reference(simcase))
end

"""
    compute_gradient(am, d, simcase, uh, uhadj; wall_shear_corr=nothing) -> Vector

The gradient of the objective with respect to every design parameter of `d` ([`compute_sensitivity`](@ref)): one
surface integral per parameter, no mesh motion and no step. `d` is an AirfoilTools design or the reference figure's
[`SingleBumpRBF`](@ref).

```math
\\frac{dJ}{dw_i} = \\frac{1}{C_\\infty} \\sum_s \\int_{\\Gamma_s} \\nu\\, S\\, (V_i^s \\cdot n)\\, d\\Gamma
```

The boundary formula reads only `V_i·n` on the airfoil, so how the motion would be extended into the domain does not
enter it; AirfoilTools gives `V_i` in closed form (CST `C(x)·Bᵢ(x)`, Hicks-Henne `bᵢ(x)`, RBF the cardinal function).
Its direction is the design's: perpendicular to the chord, so `V·n = V_y n_y` in the design frame, which is small
near the nose (`n_y` = 0.78 at x = 0.01 on a NACA 0012, 0 at the LE).

[`mesh_motion_gradient`](@ref) computes the same gradient through one mesh motion per parameter, to verify it.
"""
compute_gradient(am::AirfoilModel, d, simcase::Airfoil, uh, uhadj; wall_shear_corr=nothing) =
    [compute_sensitivity(am, d, i, simcase, uh, uhadj; wall_shear_corr) for i in 1:num_parameters(d)]

"""
    penalty_gradient(d, thick_penalty) -> Vector

The gradient of the thickness penalty of the design `d` with respect to its design parameters, by ForwardDiff through
AirfoilTools: `with_design_parameters` is pure in `w` and generic in its element type, and so is the penalty
(`thickness_penalty(ap, tp)`, on the design's points, in the design frame). No mesh, no step.
"""
function penalty_gradient(d::AirfoilDesign, thick_penalty::ThickPenalty)
    w = design_parameters(d)
    thick_penalty.active || return zeros(length(w))
    return ForwardDiff.gradient(v -> thickness_penalty(airfoil_points(with_design_parameters(d, v)), thick_penalty), w)
end


#############################################################################
# The same gradient through mesh motion (verification)
#############################################################################

"""
    deformation_normal_field(dh, nΓ, δ)

The normal velocity `δβ = (dh·n)/δ` of the surface from the displacement `dh` of a mesh motion for a perturbation of
size `δ` ([`Interfaces.mesh_displacement`](@ref)). On the airfoil `dh` is the displacement the design imposes (the
Dirichlet data of each side), so this is the normal velocity of the parameter, up to the interpolation of `dh` on the
mesh; the displacement inside the domain is not used. For [`mesh_motion_gradient`](@ref).
"""
deformation_normal_field(dh, nΓ, δ::Real) = (dh ⋅ nΓ) / δ

"""
    mesh_motion_gradient(am, d, simcase, solver, uh, uhadj; wall_shear_corr=nothing, idxs=all) -> Vector

The gradient of [`compute_gradient`](@ref) computed through mesh motion, the method of phase 2, kept to verify the
analytic one: for each parameter `i` (of `idxs`), the mesh of `am` is moved by the step `perturbation_steps(d,
solver.δ)[i]` of parameter `i` at the design `d` (from `airfoil_points(d)` to the perturbed design's points, whatever
airfoil the mesh is of), and `δβ = (dh·n)/δ` is integrated as in the analytic gradient. One factorization of the
mesh-motion operator serves every parameter; the displacement inside the domain is solved for and thrown away.

On the same mesh the two agree parameter by parameter, up to the interpolation of the displacement on the mesh's P1
nodes (the analytic velocity is evaluated at the quadrature points), and the linearization of designs that are not
linear in `w` (AirfoilTools' CST, Hicks-Henne and RBF designs are).
"""
function mesh_motion_gradient(am::AirfoilModel, d::AirfoilDesign, simcase::Airfoil, solver::AdjSolver, uh, uhadj;
                              wall_shear_corr=nothing, idxs=1:num_parameters(d))
    (; ν) = physical_params(simcase)
    steps = perturbation_steps(d, solver.δ)
    ap = airfoil_points(d)
    return map(idxs) do i
        dh = mesh_displacement(am, airfoil_points(perturbed_design(d, i, steps[i])), simcase;
                               from=ap, χ=solver.mesh_stiffening)
        Vn = (tag, w) -> deformation_normal_field(dh, w.n_Γ, steps[i])
        sensitivity_integral(am.problem.sides, uh, uhadj, ν, Vn, wall_shear_corr, force_reference(simcase))
    end
end
