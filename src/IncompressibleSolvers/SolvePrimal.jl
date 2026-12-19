#############################################################################
# VA's steady primal incompressible Navier–Stokes solver (the verification primal)
#############################################################################

"""
    ConstantInTime(value)

Callable representing a time-independent Dirichlet value, in the two-form
convention expected by Gridap transient spaces: `f(x, t)` and `f(t::Real) -> x -> value`.
Used for inlet/wall boundary conditions of both the primal and the adjoint problem.
"""
struct ConstantInTime{T} <: Function
    value::T
end
(f::ConstantInTime)(x, t) = f.value
(f::ConstantInTime)(t::Real) = x -> f.value

"""
    tangential_normal_derivative(u, nΓ)

Tangential projection of the wall-normal derivative of the vector field `u` on a
boundary with outward normal `nΓ`:

    ∂ₙᵗu = (I - n ⊗ n) ⋅ (∂u/∂n),    (∂u/∂n)ᵢ = nⱼ ∂uᵢ/∂xⱼ

In Gridap's convention (∇u)[i,j] = ∂u_j/∂x_i, the normal derivative is
`transpose(∇(u)) ⋅ nΓ`; subtracting its normal component leaves the tangential
shear vector.

Replaces the former 2D-only kernel

    ∂ₜ∂n(u) = (∇(u) ⋅ tΓ) ⋅ nΓ,      tΓ = nΓ rotated by +90°

which returned the scalar shear ∂u_t/∂n along the single in-plane tangent `tΓ`.
The two formulations produce identical sensitivity kernels in 2D:

    ∂ₜ∂n(u) * ∂ₜ∂n(ψ) == ∂ₙᵗu ⋅ ∂ₙᵗψ

since in 2D the tangential space is spanned by `tΓ` alone (and at a no-slip wall
the normal-normal component ∂u_n/∂n vanishes by incompressibility — the projector
merely removes its discretization residue). The projector form needs no tangent
vector, so it carries over unchanged to 3D, where a single rotated tangent would
drop the spanwise shear contribution ν(∂u_z/∂n)(∂ψ_z/∂n).
"""
function tangential_normal_derivative(u, nΓ)
    ∂ₙu = transpose(∇(u)) ⋅ nΓ
    return ∂ₙu - (∂ₙu ⋅ nΓ) * nΓ
end

#############################################################################
# Dimension-generic boundary-condition helpers (the Dirichlet masks are in
# Interfaces, next to the adjoint spaces of AdjFEProblem)
#############################################################################

"""
    boundary_vector(vals, D)

`VectorValue{D}` from the (possibly shorter) vector `vals`, zero-padding the
remaining components. Used to build D-dimensional Dirichlet values from the
2-component adjoint boundary condition `-dJ/d[CD,CL]` (the spanwise component
is zero in 3D).
"""
boundary_vector(vals::AbstractVector{<:Real}, D::Int) =
    VectorValue(ntuple(i -> i <= length(vals) ? Float64(vals[i]) : 0.0, D))

"""
    set_free_values!(fh, fh0, name)

Copy the free values of `fh0` (an FE function, or its free values) into `fh`
when `fh0` is provided and the DOF counts match; warn and keep `fh` unchanged on
a mismatch (e.g. warm-starting across a remeshing that changed the number of
DOFs). Returns whether the copy happened.
"""
function set_free_values!(fh, fh0, name::String)
    isnothing(fh0) && return false
    v, v0 = get_free_dof_values(fh), fh0 isa AbstractVector ? fh0 : get_free_dof_values(fh0)
    n, n0 = length(v), length(v0)
    if n == n0
        v .= v0
        return true
    end
    @warn "Skipping initial values for $name: DOF count changed ($n0 -> $n)"
    return false
end

#############################################################################
# Entry points
#############################################################################

"""
    solve_inc_primal(am, simcase, [filename,] :steady; uh0=nothing, ph0=nothing,
                     solverp=AdjointSolverParameters())

VA's steady coupled primal on the mesh of `am` (its [`AdjFEProblem`](@ref)), kept
to verify gradients: the production primal is SVMS's ([`solve_svms_primal`](@ref),
phase 4). It has SVMS's boundary conditions and equations, solved coupled.
When `filename` is omitted it defaults to `"inc-primal-steady"`.
`solverp.linear_backend` selects the linear solver (see [`linear_solver`](@ref)).

A Picard loop, configured by `solverp.picard` ([`PicardParameters`](@ref)): it ends
at the tolerance, when the residual stalls, or at the cap. It starts from `uh0`,
`ph0` (FE functions or free values) when given and of the right size.

Returns `(; uh, ph, picard)`, with `picard` how the loop ended:
`(; status, iterations, rel_du, rel_dp, residuals)`, `status ∈ (:converged,
:stalled, :maxiter)` and `residuals` the `max(rel Δu, rel Δp)` of every sweep.

VA's unsteady primal is gone (phase 4): unsteady primals are SVMS's.
"""
function solve_inc_primal(am::AirfoilModel, simcase::Airfoil, timed::Symbol; uh0=nothing, ph0=nothing, solverp::AdjointSolverParameters=AdjointSolverParameters())
    solve_inc_primal(am, simcase, "inc-primal-$timed", timed; uh0=uh0, ph0=ph0, solverp=solverp)
end

function solve_inc_primal(am::AirfoilModel, simcase::Airfoil, filename::String, timed::Symbol; uh0=nothing, ph0=nothing, solverp::AdjointSolverParameters=AdjointSolverParameters())
    timed === :unsteady && throw(ArgumentError(
        "VA's unsteady primal was removed in phase 4: use SVMS's, solve_svms_primal(am, simcase, :unsteady; dir)"))
    timed === :steady || throw(ArgumentError("timed must be :steady, got :$timed"))
    # the adjoint would have the VMS2 term of a primal that has not: refuse rather than mix
    has_reynolds_stress(simcase) && throw(ArgumentError(
        "VA's Picard primal has no second VMS term (VMS(order; reynolds_stress = true)): use SVMS's, " *
        "solve_svms_primal or AdjSolver(primal = :svms)"))
    return solve_inc_primal_steady(am.problem, simcase, filename, uh0, ph0, solverp)
end

#############################################################################
# Spaces and measures
#############################################################################

"""
    create_primal_spaces(model, simcase) -> (V, Q)

The test spaces of the primal, with SVMS's boundary conditions for an
`Airfoil` (`create_boundary_conditions`): the whole velocity on `inlet`,
`limits` and `airfoil`, in this order, and the pressure on `outlet`.
"""
function create_primal_spaces(model, simcase::Airfoil)
    order = fe_order(simcase)
    D = space_dim(simcase)
    reffeᵤ = ReferenceFE(lagrangian, VectorValue{D,Float64}, order)
    V = TestFESpace(model, reffeᵤ, conformity=:H1, dirichlet_tags=["inlet", "limits", "airfoil"])
    reffeₚ = ReferenceFE(lagrangian, Float64, order)
    Q = TestFESpace(model, reffeₚ, conformity=:H1, dirichlet_tags=["outlet"])

    return V, Q
end

"""
    velocity_pressure_space(Vu, Qp, backend)

Product velocity/pressure space, block-assembled for the `:block` backend and
interleaved (Gridap's default) otherwise — see [`multifield_style`](@ref).
Works for both plain and transient component spaces, since
`TransientMultiFieldFESpace === MultiFieldFESpace`.
"""
velocity_pressure_space(Vu, Qp, backend::Symbol) =
    MultiFieldFESpace([Vu, Qp]; style=multifield_style(backend))

#############################################################################
# Steady solver
#############################################################################

"""
    picard_stalled(residuals, picard::PicardParameters)

Whether the Picard residuals (`max(rel Δu, rel Δp)` per sweep) have stalled: the
best of the last `picard.stall_window` sweeps is not below `picard.stall_ratio`
times the best of the sweeps before them. False until there are more sweeps than
the window.
"""
function picard_stalled(residuals::AbstractVector{<:Real}, picard::PicardParameters)
    n, k = length(residuals), picard.stall_window
    n > k || return false
    return minimum(@view residuals[n-k+1:n]) >= picard.stall_ratio * minimum(@view residuals[1:n-k])
end

"""
The relative change below which a stalled Picard loop has converged as far as the
arithmetic allows: with a tolerance under it, the increments stop decreasing at
round-off, which is convergence, not an unstable steady state.
"""
const PICARD_ROUNDOFF = 1e-8

"""
    picard_status(residuals, picard::PicardParameters) -> Symbol

How the Picard loop stands after the sweeps whose residuals (`max(rel Δu, rel Δp)`)
are `residuals`: `:converged` at the tolerance, or when it stalls (`picard_stalled`)
below [`PICARD_ROUNDOFF`](@ref); `:stalled` when it stalls above; `:running`
otherwise.
"""
function picard_status(residuals::AbstractVector{<:Real}, picard::PicardParameters)
    residuals[end] <= picard.tol && return :converged
    picard_stalled(residuals, picard) || return :running
    k = picard.stall_window
    return minimum(@view residuals[end-k+1:end]) <= PICARD_ROUNDOFF ? :converged : :stalled
end

"Log how the Picard loop of the steady primal ended."
function log_picard(report, picard::PicardParameters)
    (; status, iterations, rel_du, rel_dp) = report
    if status === :converged && max(rel_du, rel_dp) > picard.tol
        @info "Steady primal converged to round-off in $iterations Picard sweeps: the increments stopped " *
              "decreasing below $PICARD_ROUNDOFF (rel Δu = $rel_du, rel Δp = $rel_dp, tol $(picard.tol))"
    elseif status === :converged
        @info "Steady primal converged in $iterations Picard sweeps: rel Δu = $rel_du, rel Δp = $rel_dp (tol $(picard.tol))"
    elseif status === :stalled
        @warn "Steady primal: the Picard residual stalled after $iterations sweeps " *
              "(rel Δu = $rel_du, rel Δp = $rel_dp, tol $(picard.tol)): the best of the last " *
              "$(picard.stall_window) sweeps is not below $(picard.stall_ratio) times the best before. " *
              "The steady state is likely unstable at this operating point, and more sweeps will not reach it."
    else
        @warn "Steady primal did not reach the Picard tolerance $(picard.tol) in $iterations sweeps " *
              "(rel Δu = $rel_du, rel Δp = $rel_dp). Raise `PicardParameters(maxiter=...)` if this " *
              "run feeds a gradient comparison."
    end
end

function solve_inc_primal_steady(prob::AdjFEProblem, simcase::Airfoil, filename, uh00, ph00, solverp::AdjointSolverParameters)
    D = space_dim(simcase)
    (; order, Ω, dΩ) = prob
    (; u_in) = physical_params(simcase)
    (; linear_backend, picard) = solverp

    V, Q = create_primal_spaces(prob.model, simcase)

    u0 = VectorValue(u_in...)
    u_walls = VectorValue(zeros(D)...)

    U = TrialFESpace(V, [u0, u0, u_walls])
    P = TrialFESpace(Q, [0.0])

    Y = velocity_pressure_space(V, Q, linear_backend)
    X = velocity_pressure_space(U, P, linear_backend)

    # the :block backend assembles a pressure Schur approximation over dΩ
    ctx = solver_context(simcase, dΩ, P, Q; transient=false)
    solver = LinearFESolver(linear_solver(linear_backend, ctx))

    uh = interpolate(u0, U)
    ph = interpolate(0.0, P)

    set_free_values!(uh, uh00, "uh (steady init)")
    set_free_values!(ph, ph00, "ph (steady init)")

    # Picard iterations: the VMS operator is re-assembled around the last
    # iterate. The loop ends at the tolerance (the normal exit), when the
    # residual stalls, or at the cap `picard.maxiter`; the relative increments
    # are logged every sweep.
    rel_du, rel_dp = Inf, Inf
    residuals = Float64[]
    status = :maxiter
    for i in 1:picard.maxiter
        uh_prev, ph_prev = uh, ph
        @time uh, ph = solve_steady_primal(uh, ph, X, Y, simcase, prob, solver)

        rel_du = norm(get_free_dof_values(uh) .- get_free_dof_values(uh_prev)) / norm(get_free_dof_values(uh))
        rel_dp = norm(get_free_dof_values(ph) .- get_free_dof_values(ph_prev)) / norm(get_free_dof_values(ph))
        push!(residuals, max(rel_du, rel_dp))
        @info "Steady primal, Picard iteration $i/$(picard.maxiter): rel Δu = $rel_du, rel Δp = $rel_dp"

        s = picard_status(residuals, picard)
        if s !== :running
            status = s
            break
        end
    end
    report = (; status, iterations=length(residuals), rel_du, rel_dp, residuals)
    log_picard(report, picard)

    if !isnothing(filename)
        writevtk(Ω, filename; nsubcells=order, cellfields=["uh" => uh, "ph" => ph])
    end

    return (; uh, ph, picard=report)
end

function solve_steady_primal(uh, ph, X, Y, simcase, prob::AdjFEProblem, solver)
    xh = interpolate([uh, ph], X)

    res, rhs = equations_primal(simcase, prob, uh, :steady)

    op = AffineFEOperator(res, rhs, X, Y)
    Gridap.solve!(xh, solver, op)

    uh, ph = xh
    return uh, ph
end

#############################################################################
# Averages of snapshot series
#############################################################################

"""
    time_average_fields(UH, PH, time_window, dt, t0)

Average the snapshot vectors `UH`, `PH` over the steps whose time lies in
`time_window`, snapshot `k` being at `t0 + (k-1)·dt`. The unsteady adjoint averages
its own fields with it.
"""
function time_average_fields(UH, PH, time_window, dt::Float64, t0::Float64)
    t_lo, t_hi = time_window
    times = t0 .+ dt .* (0:length(UH)-1)
    indices = findall(t -> t_lo ≤ t ≤ t_hi, times)

    return Statistics.mean(UH[indices]), Statistics.mean(PH[indices])
end
