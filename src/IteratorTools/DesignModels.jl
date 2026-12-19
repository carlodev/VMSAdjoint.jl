#############################################################################
# Designs in the loop: bounds, perturbations, and the mesh of each design
#############################################################################
#
# Every perturbed and updated airfoil deforms a baseline mesh, so that the
# gradient, the finite differences and the optimization see meshes of one
# topology, which differ only by the displacement of the airfoil. Gmsh's
# unstructured meshes are not deterministic: two meshings of one airfoil
# differ more than a perturbation does. A design update is remeshed only when
# the deformed mesh fails the quality check.
#############################################################################

"""
    design_bounds(d, bounds) -> (lb, ub)

The bounds of the design parameters of `d`: AirfoilTools' `default_bounds(d; bounds...)` when `bounds` is a named
tuple of its keywords (`(;)` for its defaults), or `bounds` itself when it is a tuple `(lb, ub)` of vectors.
"""
design_bounds(d::AirfoilDesign, bounds::NamedTuple) = default_bounds(d; bounds...)

function design_bounds(d::AirfoilDesign, (lb, ub)::Tuple{AbstractVector{<:Real},AbstractVector{<:Real}})
    n = length(design_parameters(d))
    length(lb) == length(ub) == n ||
        throw(DimensionMismatch("bounds of lengths $(length(lb)) and $(length(ub)) for $n design parameters"))
    return float.(lb), float.(ub)
end

"""
    perturbed_design(d, i, δ)

The design `d` with its parameter `i` moved by `δ`.
"""
function perturbed_design(d::AirfoilDesign, i::Integer, δ::Real)
    w = design_parameters(d)
    w[i] += δ
    return with_design_parameters(d, w)
end

"""
    perturbation_steps(d, δ) -> Vector

The signed step of each design parameter of `d`, for the finite differences and the mesh-motion gradient
(`mesh_motion_gradient`, which verifies the analytic one): `-δ` for a
parameter that moves the lower surface, `+δ` otherwise (AirfoilTools' `parameter_side`). In CST, Hicks-Henne and RBF
designs `+w` moves a surface up, so every step moves the surface outward. Any number of parameters works.
"""
perturbation_steps(d::AirfoilDesign, δ::Real) =
    [parameter_side(d, i) === :bottom ? -float(δ) : float(δ) for i in eachindex(design_parameters(d))]

"""
    perturbed_airfoil_model(adesign, i, ss, am0, simcase, solver) -> (am1, dh)

The [`AirfoilModel`](@ref) of `adesign` with its parameter `i` moved by `ss`, on the mesh of `am0` deformed to it
([`Interfaces.deform_airfoil_mesh`](@ref)), and the displacement `dh` of that deformation: the perturbed designs of
the finite differences. Collective, in a PETSc session: the mesh-motion operator is assembled once per baseline and reused for every parameter. Too
large a step throws a `MeshQualityError`.
"""
function perturbed_airfoil_model(adesign::AirfoilDesign, i::Integer, ss::Real, am0::AirfoilModel, simcase::Airfoil,
                                 solver::AdjSolver)
    ap1 = airfoil_points(perturbed_design(adesign, i, ss))
    model1, dh = deform_airfoil_mesh(am0, ap1, simcase; χ=solver.mesh_stiffening)
    return AirfoilModel(ap1, model1, simcase), dh
end

"""
    design_model(design, baseline, simcase, solver; name, remesh = true) -> (am, baseline)

The [`AirfoilModel`](@ref) of `design` in the optimization: the mesh of `baseline` deformed to the design's airfoil.
When the deformed mesh fails the quality check (`MeshQualityError`), the design is remeshed with AirfoilGmsh instead,
into `<folder>/<name>...`, and that mesh becomes the baseline of the next designs. Returns the model and the baseline.

With `remesh = false` the `MeshQualityError` is thrown instead: the separate-job mode (`primal_job`, `adjoint_job`)
recomputes each design's mesh from the baseline file, which a Gmsh remeshing would not reproduce.
"""
function design_model(design::AirfoilDesign, baseline::AirfoilModel, simcase::Airfoil, solver::AdjSolver;
                      name::AbstractString, remesh::Bool=true)
    ap = airfoil_points(design)
    ap == baseline.airfoil && return baseline, baseline
    try
        model, _ = deform_airfoil_mesh(baseline, ap, simcase; χ=solver.mesh_stiffening)
        return AirfoilModel(ap, model, simcase), baseline
    catch e
        e isa MeshQualityError || rethrow()
        remesh || throw(MeshQualityError("$(e.msg). The separate-job mode does not remesh: mesh this design " *
                                         "(mesh_airfoil) and use that .msh as the baseline of the next designs"))
        @warn_main "The baseline mesh does not deform to this design, remeshing it as $name ($(e.msg))"
        am = AirfoilModel(design, simcase; name)
        return am, am
    end
end
