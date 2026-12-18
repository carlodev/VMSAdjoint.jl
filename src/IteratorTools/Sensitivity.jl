
"""
    compute_sensitivity(am0, adesign, IIDX, δ, simcase, thick_penalty, uh, uhadj;
                        mesh_velocity=nothing, wall_shear_corr=nothing)

From the primal solution `uh` and the adjoint solution `uhadj` on the mesh of
`am0`, the shape sensitivity of the (total-force) objective with respect to
design parameter `IIDX` of `adesign`, and the derivative of the thickness
penalty. Returns `(dJ, dpenalty)`.

The normal velocity of the surface is either
- `mesh_velocity`, the displacement `dh` that `deform_airfoil_mesh` applied for
  the perturbation `δ` of parameter `IIDX`: `δβ = dh·n/δ`, exact and the same for
  every design; or
- without it, for an RBF design only, the vertical displacement of a single RBF
  bump, the definition of the owner's reference figure (`test/reference/`).

`wall_shear_corr` is the time-averaged wall-shear correlation per side that the
unsteady adjoint returns (`solve_inc_adj(:unsteady)`); without it the steady
product of `uh` and `uhadj` is used (see [`compute_gradient`](@ref)).

The penalty derivative is a finite difference of `thickness_penalty` between the
design and the design with parameter `IIDX` moved by `δ`, on the design's points.
"""
function compute_sensitivity(am0::AirfoilModel, adesign::AirfoilDesign, IIDX::Integer, δ::Real, simcase::Airfoil, thick_penalty::ThickPenalty, uh, uhadj; mesh_velocity=nothing, wall_shear_corr=nothing)
    (; ν) = physical_params(simcase)

    physicalp = simcase.simulationp.physicalp
    C∞ = 0.5 * physicalp.c * physicalp.u_in_mag^2  # force-coefficient reference; must match ObjectiveFunctions.q

    normal_velocity(nΓ) = isnothing(mesh_velocity) ?
                          deformation_normal_field(adesign, IIDX, am0, simcase, nΓ) :
                          deformation_normal_field(mesh_velocity, nΓ, δ)

    J_sens = compute_gradient(am0.problem.sides, uh, uhadj, ν, normal_velocity, wall_shear_corr, C∞)
    Jp = penalty_derivative(thick_penalty, adesign, IIDX, δ)

    return J_sens, Jp
end

"""
    penalty_derivative(thick_penalty, adesign, i, δ)

The derivative of the thickness penalty with respect to design parameter `i`: a
finite difference with step `δ` on the points of the design (no mesh, so the
same at every angle of attack).
"""
function penalty_derivative(thick_penalty::ThickPenalty, adesign::AirfoilDesign, i::Integer, δ::Real)
    thick_penalty.active || return 0.0
    p0 = thickness_penalty(airfoil_points(adesign), thick_penalty)
    p1 = thickness_penalty(airfoil_points(perturbed_design(adesign, i, δ)), thick_penalty)
    return (p1 - p0) / δ
end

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

"""
    deformation_normal_field(dh, nΓ, δ)

Normal mesh-deformation velocity `δβ = (∂x/∂β)·n` straight from the
mesh-motion displacement field `dh` produced by
[`Interfaces.deform_airfoil_mesh`](@ref) for a perturbation of size `δ`: `dh`
is the actual displacement applied to the mesh, so it is exact and the same for
every parametrization.
"""
deformation_normal_field(dh, nΓ, δ::Real) = (dh ⋅ nΓ) / δ


"Vector Lagrangian space of the solution order on the mesh of `am`."
vector_space(am::AirfoilModel, simcase::Airfoil) =
    FESpace(am.problem.model, ReferenceFE(lagrangian, VectorValue{space_dim(simcase),Float64}, am.problem.order); conformity=:H1)

"""
    deformation_normal_field(rbfd::RBFDesign, IIDX, am0, simcase, nΓ)

The normal velocity of parameter `IIDX` of an RBF design as the owner's
reference figure defines it: the vertical displacement of a single RBF bump
centred on control point `IIDX`, upward on the upper side, downward on the
lower side. AirfoilTools' `RBFDesign` moves the surface by the cardinal function
instead, so this differs where the supports overlap (`test/reference/README.md`).
Phase 3 replaces it with AirfoilTools' `surface_velocity`.
"""
function deformation_normal_field(rbfd::RBFDesign, IIDX::Integer, am0::AirfoilModel, simcase::Airfoil, nΓ)
    α = deg2rad(angle_of_attack(simcase))
    VV0 = vector_space(am0, simcase)

    # RBF control points live on the 2D airfoil section
    top_cp(n::VectorValue{2,Float64})    = n[2] > 0 ? VectorValue(0.0,  1.0) : VectorValue(0.0, 0.0)
    bottom_cp(n::VectorValue{2,Float64}) = n[2] < 0 ? VectorValue(0.0, -1.0) : VectorValue(0.0, 0.0)

    Ndes = length(design_parameters(rbfd))
    Nhalf = Int(Ndes ÷ 2)

    # Control point lives in the airfoil-fixed design frame (read straight off
    # AirfoilPoints, no AoA). fx_rbf pulls each mesh-frame query point back into
    # the design frame, so the control point must stay there too — rotating it
    # here would offset the two by 2·AoA and misplace the RBF bump (isotropic
    # kernel ⇒ frame choice is free, only consistency matters).
    xr, yr = rbfd.rbfg.control_points[IIDX], rbfd.cy[IIDX]
    RB = rbfd.rbfg.RBFfun

    function fx_rbf(x)
        x1, y1 = rotate((x[1], x[2]), α)
        dist = norm([x1, y1] - [xr, yr])
        rb = AirfoilTools.AirfoilRBF.fRBF(dist, RB.support_radius, RB.fun)
        return VectorValue(0.0, float(rb))
    end

    vv_corr = IIDX <= Nhalf ? top_cp ∘ nΓ : bottom_cp ∘ nΓ

    v_field = interpolate_everywhere(fx_rbf, VV0)
    return v_field ⋅ vv_corr
end

deformation_normal_field(d::AirfoilDesign, IIDX::Integer, am0::AirfoilModel, simcase::Airfoil, nΓ) =
    throw(ArgumentError("without a mesh velocity, only RBF designs have a normal velocity (the reference " *
                        "figure's); pass mesh_velocity = dh from deform_airfoil_mesh, for $(nameof(typeof(d)))"))


"""
    compute_gradient(sides, uh, uhadj, ν, normal_velocity, wall_shear_corr, C∞)

Higher-derivative-free surface sensitivity (Sorgiovanni 2016, Eq. 3.78 / Castro et al.,
Total-Force LFA), summed over the sides `s` of the airfoil (SVMS `WallForce`s,
`tag => w`, with the measure `w.dΓ` and the outward normal `w.n_Γ`):

    dJ/dβ = (1/C∞) Σ_s ∫_{Γ_s}  ν S δβ  dΓ ,   S = ⟨∂ₙᵗv ⋅ ∂ₙᵗψ⟩

with v = primal velocity (uh), ψ = adjoint velocity (uhadj), δβ =
`normal_velocity(n_Γ)` the normal mesh displacement, and ∂ₙᵗ the tangential
wall-shear operator [`tangential_normal_derivative`](@ref) — dimension-independent
replacement of the former 2D tangent-based kernel (∂v_t/∂n)(∂ψ_t/∂n), to which it
is identical in 2D.

- Steady / averaged flow: S is the instantaneous product ∂ₙᵗv ⋅ ∂ₙᵗψ.
- Unsteady flow: the unsteady adjoint solver builds the *time-averaged product*
  ⟨∂ₙᵗv ⋅ ∂ₙᵗψ⟩ (which keeps the primal–adjoint covariance term that a
  product of time-averages would drop — see Srinath & Mittal, JCP 2010, Eq. 12)
  and returns it per side tag, `wall_shear_corr`. When given, it is used directly.

`C∞` is passed explicitly (previously hard-coded as the factor 2, valid only for
c = u∞ = 1). The kernel returns the same value as before when C∞ = 0.5.
"""
function compute_gradient(sides, uh, uhadj, ν, normal_velocity, wall_shear_corr, C∞)
    J = 0.0
    for (tag, w) in sides
        ∂ₙᵗ(u) = tangential_normal_derivative(u, w.n_Γ)
        # unsteady: time-averaged wall-shear correlation built by the adjoint solver;
        # steady: instantaneous product of the two supplied fields.
        wall_shear = isnothing(wall_shear_corr) ? ∂ₙᵗ(uh) ⋅ ∂ₙᵗ(uhadj) : wall_shear_corr[tag]
        J += sum(∫(ν * wall_shear * normal_velocity(w.n_Γ))w.dΓ)
    end
    return (1 / C∞) * J
end
