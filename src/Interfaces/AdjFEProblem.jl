#############################################################################
# AdjFEProblem: the finite-element setting of the adjoint on one mesh
#############################################################################

"Dirichlet mask constraining every velocity component."
full_mask(D::Int) = ntuple(_ -> true, D)

"Dirichlet mask constraining only the wall-normal (y) component: free-slip lateral boundaries."
wall_normal_mask(D::Int) = ntuple(i -> i == 2, D)

"""
    AdjFEProblem(model, simcase; sides = side_tags(model))

Build the [`AdjFEProblem`](@ref) of `model`: the adjoint test spaces, the
volume measure, SVMS's stabilization coefficients and one SVMS `WallForce` per
side of the airfoil, from the mesh tags. D, the order and ν come from `simcase`.

The Dirichlet tags of the adjoint velocity space are, in this order,
`airfoil`, `outlet`, `limits`: the trial spaces list their values in the same
order.
"""
function ParametersAdj.AdjFEProblem(model, simcase::Airfoil; sides=side_tags(model))
    order = fe_order(simcase)
    D = space_dim(simcase)
    (; ν) = physical_params(simcase)
    degree = 2 * order

    reffe_u = ReferenceFE(lagrangian, VectorValue{D,Float64}, order)
    V = TestFESpace(model, reffe_u, conformity=:H1,
        dirichlet_tags=["airfoil", "outlet", "limits"],
        dirichlet_masks=[full_mask(D), full_mask(D), wall_normal_mask(D)])
    reffe_p = ReferenceFE(lagrangian, Float64, order)
    Q = TestFESpace(model, reffe_p, conformity=:H1, dirichlet_tags="inlet")

    Ω = Triangulation(model)
    dΩ = Measure(Ω, degree)
    stab_coeff = SegregatedVMSSolver.Equations.compute_stab_coeff(simcase, Ω, D)
    walls = Dict(String(tag) => WallForce(model, String(tag), order, ν) for tag in sides)

    return AdjFEProblem(model, V, Q, Ω, dΩ, order, degree, stab_coeff, walls)
end
