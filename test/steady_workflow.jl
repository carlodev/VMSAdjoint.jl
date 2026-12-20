# =============================================================================
# Steady adjoint gradient of a NACA 0012 (AoA = 2.5 deg, Re = 1000)
#
# The whole workflow on a coarse structured mesh:
#   mesh → steady primal → objective → steady adjoint → gradient
# The gradient is one surface integral per parameter (AirfoilTools' surface
# velocity), checked against the mesh-motion gradient on the same mesh.
#
# Run by Pkg.test(), or on its own:
#   julia +1.12.6 --startup-file=no --project=. test/steady_workflow.jl
#
# The test checks that every step runs and returns finite numbers, and that CD
# and CL are positive at +2.5°. It does not check accuracy: the acceptance test,
# run next by Pkg.test() (figure_test.jl), checks the gradient against the
# reference figure.
# =============================================================================

using VMSAdjoint
using AirfoilTools
using SegregatedVMSSolver.ParametersDef
using Gridap
using LinearAlgebra: norm
using Test
import SegregatedVMSSolver
using PartitionedArrays: getany, local_values, own_values

# ---------------------------------------------------------------------------
# Geometry and design: RBF control points on both surfaces
# ---------------------------------------------------------------------------
# closing_tol = 0 keeps the blunt trailing edge open: the mesh has an airfoil_base
ap0 = AirfoilPoints(read_airfoil(joinpath(@__DIR__, "..", "examples", "n0012.csv"))...;
    closing_tol=0)

control_px = collect(LinRange(0.1, 0.9, 4))           # 4 + 4 = 8 design parameters
rbfg = RBFGeometry(ControlPoints(control_px, control_px),
    RBFFunctionLocalSupport(RBF_CP4, 0.25))            # support radius 0.25
rbfd = RBFDesign(rbfg, ap0)

# ---------------------------------------------------------------------------
# Flow, mesh and solver parameters
# ---------------------------------------------------------------------------
physicalp = PhysicalParameters(Re=1000, u_in=[1.0, 0.0])
# Coarse structured C-mesh of triangles: VA's former structured mesh at meshref = 0.5,
# with AirfoilGmsh (its README, "The meshes of VMSAdjoint"). Meshes go in MeshFiles/.
meshinfo = AirfoilMesh(DomainInfo(dimension=2, AoA=2.5, C=8.0, L=8.0, elements=:tri),
    DomainMeshDivisions(inlet=DomainDivision(12, 1.0), vertical=DomainDivision(20, 1.15),
        shear=DomainDivision(12, 1.1), airfoil_top=DomainDivision(30, 1.0),
        airfoil_bottom=DomainDivision(18, 1.0)),
    BoundaryLayer(H_levels=0.35, N_levels=25, G=1.15))
timep = TimeParameters(dt=0.05, tF=1.0)    # the steady solvers use dt in the stabilization only
solverp = SolverParameters(θ=1.0)
exportp = ExportParameters(printinitial=false, printmodel=false, name_tags=["airfoil"],
    fieldexport=[["uh", "ph"]])

airfoil_case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
    SimulationParameters(timep, physicalp, solverp, exportp),
    StabilizedProblem(VMS(1)))

# Objective: small drag and CL = 1. The adjoint boundary value is -dJ/d[CD, CL].
J(CDCL) = 8 * CDCL[1]^2 + (CDCL[2] - 1.0)^2

thick_penalty = ThickPenalty()   # active, and zero on a 12 % thick airfoil
solver = AdjSolver(δ=1e-4)       # the step of the mesh-motion gradient, which checks the analytic one

# Meshes and results are written to the working directory: use a temporary one
cd(mktempdir()) do

    # -----------------------------------------------------------------------
    # 1. Mesh of the baseline airfoil
    # -----------------------------------------------------------------------
    am = AirfoilModel(rbfd, airfoil_case)
    @test side_tags(am.problem.model) == ["airfoil_top", "airfoil_bottom", "airfoil_base"]

    # -----------------------------------------------------------------------
    # 2. Steady primal: Picard sweeps until the relative change is below 1e-6
    #    (18 sweeps here; PicardParameters sets the tolerance and the cap)
    # -----------------------------------------------------------------------
    primal = solve_inc_primal(am, airfoil_case, :steady)
    (; uh, ph) = primal
    @test primal.picard.status === :converged

    # -----------------------------------------------------------------------
    # 3. Objective and the adjoint boundary condition
    # -----------------------------------------------------------------------
    fval, CDCL = obj_fun(am, airfoil_case, uh, ph, thick_penalty, J)
    adj_bc = -dJobj_fun(J, CDCL)
    @test isfinite(fval)
    @test all(>(0), CDCL)     # CD and CL positive at +2.5°

    # -----------------------------------------------------------------------
    # 4. Steady adjoint
    # -----------------------------------------------------------------------
    uhadj, _ = solve_inc_adj(am, airfoil_case, adj_bc, :steady, uh, ph)
    @test all(isfinite, getany(own_values(get_free_dof_values(uhadj))))

    # The adjoint VMS2 term, with the primal's (VMS(1; reynolds_stress = true)),
    # on this flow: the grouped, implicit term is the plain formula
    # -∫ τm² ∇v ⊙ (Rmadj ⊗ Rm + Rm ⊗ Rmadj) dΩ, with both index orders; without
    # VMS2, the grouped forms are the former separate SUPG and VMS1 terms.
    @testset "adjoint VMS2 term" begin
        prob, dΩ = am.problem, am.problem.dΩ
        vms2_case = Airfoil(airfoil_case.meshp, airfoil_case.simulationp,
            StabilizedProblem(VMS(1; reynolds_stress=true)))
        U = TrialFESpace(prob.V, [VectorValue(1.0, 0.0), VectorValue(0.0, 0.0), VectorValue(0.0, 0.0)])
        X, Y = MultiFieldFESpace([U, TrialFESpace(prob.Q, 0.0)]), MultiFieldFESpace([prob.V, prob.Q])
        # this rank's block of the distributed matrix (the whole matrix on one rank)
        matrix(form) = getany(local_values(assemble_matrix(form, X, Y)))
        rel(A, B) = norm(A - B) / norm(B)

        A_off = matrix(first(equations_adjoint(airfoil_case, prob, uh, :steady)))
        A_on = matrix(first(equations_adjoint(vms2_case, prob, uh, :steady; ph)))

        Tm = SegregatedVMSSolver.Equations.momentum_stabilization(uh, prob.stab_coeff, airfoil_case)
        Tc = SegregatedVMSSolver.Equations.continuity_stabilization(uh, prob.stab_coeff, airfoil_case)
        Rm = transpose(∇(uh)) ⋅ uh + ∇(ph)                       # (uh⋅∇)uh + ∇ph, the steady primal residual
        Rmadj(u, p) = -∇(p) - transpose(∇(u)) ⋅ uh - ∇(u) ⋅ uh
        vms2((u, p), (v, q)) = -1 * ∫(Tm * Tm * (∇(v) ⊙ (Rmadj(u, p) ⊗ Rm + Rm ⊗ Rmadj(u, p))))dΩ
        A_vms2 = matrix(vms2)
        # the grouped test factor of the adjoint (u′ = τm Rm once per point) is the formula
        E = VMSAdjoint.Equations
        u′ = E.primal_fine_scale_velocity(Tm, uh, ph, nothing, vms2_case)
        grouped((u, p), (v, q)) = ∫((E.adjoint_vms2_test ∘ (∇(v), u′)) ⊙ (Tm * Rmadj(u, p)))dΩ
        @test rel(matrix(grouped), A_vms2) < 1e-12
        # and it is in the adjoint's forms: A_on - A_off is it, to the round-off of the whole matrix
        @test norm(A_on - A_off - A_vms2) < 1e-12 * norm(A_off)
        @info "adjoint VMS2 term on the steady workflow's flow: ‖VMS2‖/‖adjoint matrix‖ = $(norm(A_vms2) / norm(A_off))"
        # one index order doubled is another term: ∇v is not symmetric
        vms2_one_order((u, p), (v, q)) = -2 * ∫(Tm * Tm * (Rmadj(u, p) ⋅ (∇(v) ⋅ Rm)))dΩ
        @test rel(matrix(vms2_one_order), A_vms2) > 1e-3

        ν = physical_params(airfoil_case).ν
        former((u, p), (v, q)) = ∫(ν * ∇(v) ⊙ ∇(u) - q * (∇ ⋅ u))dΩ + ∫(v ⊙ Rmadj(u, p))dΩ +
            ∫((-transpose(∇(v)) ⋅ uh - ∇(v) ⋅ uh - ∇(q)) ⊙ (Tm * Rmadj(u, p)))dΩ +
            -1 * ∫(Tc ⋅ (∇ ⋅ v) ⊙ (-1 .* (∇ ⋅ u)))dΩ +
            ∫((-uh ⋅ (∇(v))') ⊙ (Tm * Rmadj(u, p)))dΩ
        @test rel(A_off, matrix(former)) < 1e-12

        @test_throws ArgumentError equations_adjoint(vms2_case, prob, uh, :steady)   # it needs ph
        @test_throws ArgumentError solve_inc_primal(am, vms2_case, :steady)          # VA's primal has no VMS2
    end

    # -----------------------------------------------------------------------
    # 5. Gradient: one integral over the sides of the airfoil per design
    #    parameter, of AirfoilTools' surface velocity: no mesh motion
    # -----------------------------------------------------------------------
    Ndes = length(design_parameters(rbfd))
    grad = compute_gradient(am, rbfd, airfoil_case, uh, uhadj)
    @test penalty_gradient(rbfd, thick_penalty) == zeros(Ndes)   # the penalty is zero on a 12 % airfoil

    # Its quadrature, set up once per design (ShapeSensitivity: the weights of every parameter at
    # the points), against the plain integrals, one per parameter: the same to round-off
    ν = physical_params(airfoil_case).ν
    plain = zeros(Ndes)
    for i in 1:Ndes, (tag, w) in am.problem.sides
        δβ = VMSAdjoint.IteratorTools.normal_velocity(rbfd, i, airfoil_case)(tag, w)
        isnothing(δβ) && continue
        ∂ₙᵗ(u) = tangential_normal_derivative(u, w.n_Γ)
        plain[i] += sum(∫(ν * (∂ₙᵗ(uh) ⋅ ∂ₙᵗ(uhadj)) * δβ)w.dΓ) / force_reference(airfoil_case)
    end
    @test grad ≈ plain rtol = 1e-12

    # The same gradient through one mesh motion per parameter, (dh·n)/δ: on the
    # same mesh they agree, up to the P1 interpolation of the velocity on this
    # coarse surface (30 + 18 nodes; 3 % in L2 on 2026-12-18)
    grad_mm = with_petsc(solver.solverp; stage="the mesh-motion gradient") do
        mesh_motion_gradient(am, rbfd, airfoil_case, solver, uh, uhadj)
    end
    @test grad ≈ grad_mm rtol = 0.06
    @info "Steady workflow: CD = $(CDCL[1]), CL = $(CDCL[2]), J = $fval\n" *
          join(("  dJ/dw[$i] ($(i <= 4 ? "upper" : "lower"), x = $(round(control_px[mod1(i, 4)], digits=2))) = $(grad[i])"
                for i in 1:Ndes), "\n")

    # Reasonable values, not accuracy (the acceptance test checks the gradient).
    # J is dominated by its lift term: dJ/dw ≈ 2(CL - 1) dCL/dw with CL ≪ 1, and
    # raising the upper surface near the leading edge raises CL (J falls). Only
    # that sign is checked: on a mesh this coarse the adjoint gradient differs
    # from central finite differences by up to a factor of a few, and changes
    # sign on the lower side between meshes of the same resolution (VA's former
    # structured mesh and this one, 2026-12-17). The parameters are AirfoilTools
    # v2's (the cardinal function of each control point).
    @test all(isfinite, grad)
    @test 1e-3 < maximum(abs, grad) < 10   # of order one: |dJ/dCL| ≈ 2, |dCL/dw| = O(1)
    @test grad[1] < 0                      # upper, x = 0.1
end
