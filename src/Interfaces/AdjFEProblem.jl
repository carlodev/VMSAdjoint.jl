#############################################################################
# AdjFEProblem: the finite-element setting of the adjoint on one mesh
#############################################################################

"""
    AdjFEProblem(model, simcase; sides = side_tags(model))

Build the [`AdjFEProblem`](@ref) of `model`: the adjoint test spaces, the
volume measure, SVMS's stabilization coefficients, one SVMS `WallForce` per
side of the airfoil, from the mesh tags, and the span of the airfoil. D, the order
and ν come from `simcase`. Collective.

The Dirichlet tags of the adjoint velocity space are, in this order,
`airfoil`, `outlet`, `limits`, every component on each (SVMS's primal fixes
the whole velocity on `limits`, phase 4): the trial spaces list their values in
the same order.
"""
function ParametersAdj.AdjFEProblem(model, simcase::Airfoil; sides=side_tags(model))
    order = fe_order(simcase)
    D = space_dim(simcase)
    (; ν) = physical_params(simcase)
    degree = 2 * order

    reffe_u = ReferenceFE(lagrangian, VectorValue{D,Float64}, order)
    V = TestFESpace(model, reffe_u, conformity=:H1, dirichlet_tags=["airfoil", "outlet", "limits"])
    reffe_p = ReferenceFE(lagrangian, Float64, order)
    Q = TestFESpace(model, reffe_p, conformity=:H1, dirichlet_tags="inlet")

    Ω = Triangulation(model)
    dΩ = Measure(Ω, degree)
    stab_coeff = SegregatedVMSSolver.Equations.compute_stab_coeff(simcase, Ω, D)
    walls = Dict(String(tag) => WallForce(model, String(tag), order, ν) for tag in sides)
    span = wall_span(BoundaryTriangulation(model; tags="airfoil"), D)

    return AdjFEProblem(model, V, Q, Ω, dΩ, order, degree, stab_coeff, walls, span)
end
