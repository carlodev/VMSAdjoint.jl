
"""
    compute_sensitivity(am0, am1, adesign, IIDX, δ, simcase, thick_penalty, uh, uhadj;
                        mesh_velocity=nothing, wall_shear_corr=nothing)

From the primal solution `uh` and the adjoint solution `uhadj`, compute the shape
sensitivity of the (total-force) objective with respect to design parameter `IIDX`.
Returns `(dJ, dpenalty)`.

am0 :: AirfoilModel of the un-perturbed geometry
am1 :: AirfoilModel of the perturbed geometry
δ   :: signed perturbation of the design parameter

`wall_shear_corr` is the time-averaged wall-shear correlation per side that the
unsteady adjoint returns (`solve_inc_adj(:unsteady)`); without it the steady
product of `uh` and `uhadj` is used (see [`compute_gradient`](@ref)).

The two supported parametrizations (RBF and CST) differ *only* in how the normal
mesh-deformation field is built; that part is dispatched through
`deformation_normal_field`, while the actual gradient kernel lives in
`compute_gradient`.
"""
function compute_sensitivity(am0::AirfoilModel, am1::AirfoilModel, adesign::AirfoilDesign, IIDX::Int64, δ::Float64, simcase::Airfoil, thick_penalty::ThickPenalty, uh, uhadj; mesh_velocity=nothing, wall_shear_corr=nothing)
    (; ν) = physical_params(simcase)

    physicalp = simcase.simulationp.physicalp
    C∞ = 0.5 * physicalp.c * physicalp.u_in_mag^2  # force-coefficient reference; must match ObjectiveFunctions.q

    # `mesh_velocity` is the volume displacement field produced by the
    # mesh-deformation path; when present it IS the mesh velocity (up to the
    # 1/δ scaling) and needs no parametrization-specific reconstruction.
    normal_velocity(nΓ) = isnothing(mesh_velocity) ?
                          deformation_normal_field(adesign, IIDX, am0, am1, δ, simcase, nΓ) :
                          deformation_normal_field(mesh_velocity, nΓ, δ)

    J_sens = compute_gradient(am0.problem.sides, uh, uhadj, ν, normal_velocity, wall_shear_corr, C∞)

    # thickness-constraint penalty gradient (finite difference between the two designs)
    Jp = compute_∇penalty(am0, am1, δ, thick_penalty)

    return J_sens, Jp
end

"""
    deformation_normal_field(dh, nΓ, δ)

Normal mesh-deformation velocity `δβ = (∂x/∂β)·n` straight from the
mesh-motion displacement field `dh` produced by
[`Interfaces.deform_airfoil_mesh`](@ref) for a perturbation of size `δ`.

This is the same quantity the two remeshing-based methods below reconstruct,
but exact rather than inferred: `dh` is the actual displacement applied to the
mesh, so no assumption about matching mesh topology (CST) or about the shape of
the surface perturbation (RBF) is needed, and it is parametrization-independent.
"""
deformation_normal_field(dh, nΓ, δ::Float64) = (dh ⋅ nΓ) / δ


"Vector Lagrangian space of the solution order on the mesh of `am`, and its reference FE."
function vector_space(am::AirfoilModel, simcase::Airfoil)
    reffe = ReferenceFE(lagrangian, VectorValue{space_dim(simcase),Float64}, am.problem.order)
    return FESpace(am.model, reffe; conformity=:H1), reffe
end

"""
    deformation_normal_field(adesign, IIDX, am0, am1, δ, simcase, nΓ)

Normal component (δβ) on a side of the airfoil, of outward normal `nΓ`, of the
mesh-deformation velocity induced by perturbing design parameter `IIDX`. One
method per parametrization.
"""
function deformation_normal_field(::AirfoilCSTDesign, IIDX::Int64, am0::AirfoilModel, am1::AirfoilModel, δ::Float64, simcase::Airfoil, nΓ)
    VV0, reffe = vector_space(am0, simcase)

    fx(x) = x
    m0 = get_free_dof_values(interpolate_everywhere(fx, VV0))          # node positions, un-perturbed mesh
    VV1 = FESpace(am1.model, reffe; conformity=:H1)
    m1 = get_free_dof_values(interpolate_everywhere(fx, VV1))          # node positions, perturbed mesh
    vi = (m1 - m0) ./ δ                                                # mesh velocity ≈ ∂x/∂β

    v_field = FEFunction(VV0, vi)
    return v_field ⋅ nΓ
end


function deformation_normal_field(rbfd::RBFDesign, IIDX::Int64, am0::AirfoilModel, am1::AirfoilModel, δ::Float64, simcase::Airfoil, nΓ)
    (; AoA) = mesh_params(simcase).meshinfo
    VV0, _ = vector_space(am0, simcase)

    # RBF control points live on the 2D airfoil section (see the 2D guard in AirfoilModel)
    top_cp(n::VectorValue{2,Float64})    = n[2] > 0 ? VectorValue(0.0,  1.0) : VectorValue(0.0, 0.0)
    bottom_cp(n::VectorValue{2,Float64}) = n[2] < 0 ? VectorValue(0.0, -1.0) : VectorValue(0.0, 0.0)

    Ndes = length(get_DesignParameters(rbfd))
    Nhalf = Int(Ndes ÷ 2)

    # Control point lives in the airfoil-fixed design frame (read straight off
    # AirfoilPoints, no AoA). fx_rbf pulls each mesh-frame query point back into
    # the design frame, so the control point must stay there too — rotating it
    # here would offset the two by 2·AoA and misplace the RBF bump (isotropic
    # kernel ⇒ frame choice is free, only consistency matters).
    xr, yr = rbfd.rbfg.control_points[IIDX], rbfd.cy[IIDX]
    RB = rbfd.rbfg.RBFfun

    function fx_rbf(x)
        x1, y1 = rotate_points([x...], -AoA)
        dist = norm([x1, y1] - [xr, yr])
        rb = AirfoilTools.AirfoilRBF.fRBF(dist, RB.support_radius, RB.fun)
        return VectorValue(0.0, float(rb))
    end

    vv_corr = IIDX <= Nhalf ? top_cp ∘ nΓ : bottom_cp ∘ nΓ

    v_field = interpolate_everywhere(fx_rbf, VV0)
    return v_field ⋅ vv_corr
end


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


function compute_∇penalty(am0::AirfoilModel, am1::AirfoilModel, δ::Float64, thick_penalty::ThickPenalty)
    @unpack thickness_penalty, valid = thick_penalty

    interpolated_points0 = interpolate_points_x(am0)
    interpolated_points1 = interpolate_points_x(am1)

    penalty0 = valid ? thickness_penalty(interpolated_points0) : 0.0
    penalty1 = valid ? thickness_penalty(interpolated_points1) : 0.0

    ∇penalty = (penalty1 - penalty0) / δ

    return ∇penalty
end
