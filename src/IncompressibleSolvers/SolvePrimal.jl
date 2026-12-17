#############################################################################
# Primal incompressible Navier–Stokes solvers (steady / unsteady VMS)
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
    solve_inc_primal(am, simcase, [filename,] timed::Symbol; uh0=nothing, ph0=nothing,
                     solverp=AdjointSolverParameters())

Solve the primal incompressible flow problem, `timed ∈ (:steady, :unsteady)`, on
the mesh of `am` (its [`AdjFEProblem`](@ref)).
When `filename` is omitted it defaults to `"inc-primal-<timed>"`.
`solverp.linear_backend` selects the linear solver (see [`linear_solver`](@ref)).

`:steady` is a Picard loop, configured by `solverp.picard`
([`PicardParameters`](@ref)): it ends at the tolerance, when the residual
stalls, or at the cap. `:unsteady` rebuilds its operator every
`SolverParameters.matrix_freq_update` steps of the case, the primal's setting.

Returns a named tuple whose first two entries are the velocity and pressure,
so `uh, ph = solve_inc_primal(...)` works for both:
- `:steady`: `(; uh, ph, picard)`, with `picard` how the loop ended:
  `(; status, iterations, rel_du, rel_dp, residuals)`, `status ∈ (:converged,
  :stalled, :maxiter)` and `residuals` the `max(rel Δu, rel Δp)` of every sweep;
- `:unsteady`: `(; uh, ph, history)`, with `uh, ph` the time averages over
  `time_window` and `history = (; UH, PH)` the free values of every step, which
  the unsteady adjoint needs (`solve_inc_adj(...; history)`).
"""
function solve_inc_primal(am::AirfoilModel, simcase::Airfoil, timed::Symbol; uh0=nothing, ph0=nothing, solverp::AdjointSolverParameters=AdjointSolverParameters())
    solve_inc_primal(am, simcase, "inc-primal-$timed", timed; uh0=uh0, ph0=ph0, solverp=solverp)
end

function solve_inc_primal(am::AirfoilModel, simcase::Airfoil, filename::String, timed::Symbol; uh0=nothing, ph0=nothing, solverp::AdjointSolverParameters=AdjointSolverParameters())
    if timed === :steady
        solve_inc_primal_steady(am.problem, simcase, filename, uh0, ph0, solverp)
    elseif timed === :unsteady
        solve_inc_primal_unsteady(am.problem, simcase, filename, uh0, ph0, solverp.linear_backend)
    else
        throw(ArgumentError("timed must be :steady or :unsteady, got :$timed"))
    end
end

#############################################################################
# Spaces and measures
#############################################################################

function create_primal_spaces(model, simcase::Airfoil)
    order = fe_order(simcase)
    D = space_dim(simcase)
    reffeᵤ = ReferenceFE(lagrangian, VectorValue{D,Float64}, order)
    V = TestFESpace(model, reffeᵤ, conformity=:H1,
        dirichlet_tags=["inlet", "limits", "airfoil"],
        dirichlet_masks=[full_mask(D), wall_normal_mask(D), full_mask(D)])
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

"Log how the Picard loop of the steady primal ended."
function log_picard(report, picard::PicardParameters)
    (; status, iterations, rel_du, rel_dp) = report
    if status === :converged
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

        if residuals[end] <= picard.tol
            status = :converged
            break
        elseif picard_stalled(residuals, picard)
            status = :stalled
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
# Unsteady solver
#############################################################################

function solve_inc_primal_unsteady(prob::AdjFEProblem, simcase::Airfoil, filename, uh00, ph00, linear_backend::Symbol=:cpu)
    D = space_dim(simcase)
    (; order, Ω, dΩ) = prob
    (; t0, tF, dt, time_window) = time_params(simcase)
    (; θ) = solver_params(simcase)
    (; u_in) = physical_params(simcase)
    (; vtu_interval) = export_params(simcase) # a .vtu every vtu_interval steps; 0: only the initial one
    (; matrix_freq_update) = solver_params(simcase) # rebuild+refactorize the operator every N steps

    V, Q = create_primal_spaces(prob.model, simcase)

    u0 = ConstantInTime(VectorValue(u_in...))
    u_walls = ConstantInTime(VectorValue(zeros(D)...))
    p0 = ConstantInTime(0.0)

    U = TransientTrialFESpace(V, [u0, u0, u_walls])
    P = TransientTrialFESpace(Q, p0)

    Y = velocity_pressure_space(V, Q, linear_backend)
    X = velocity_pressure_space(U, P, linear_backend)

    uh0 = interpolate(u0(0.0), U(0.0))
    ph0 = interpolate(p0(0.0), P(0.0))

    # Impulsive start from the freestream interpolant: the start-up transient is
    # what seeds the wake instability. Initializing from the converged steady
    # solution (a Picard solve) instead would place the flow exactly on the
    # unstable equilibrium with no perturbation to grow, pinning it at steady
    # state and suppressing vortex shedding. A caller may still warm-start from a
    # supplied field by passing uh00/ph00.
    set_free_values!(uh0, uh00, "uh (unsteady init)")
    set_free_values!(ph0, ph00, "ph (unsteady init)")

    xh0 = interpolate([uh0, ph0], X(t0))

    # the velocity the operator is linearized about, advanced once per chunk
    uh_lin = FEFunction(U(t0), copy(get_free_dof_values(uh0)))

    UH = [copy(uh0.free_values)]
    PH = [copy(ph0.free_values)]

    res_path = "Results_unsteady_primal"
    # `filename` may carry a directory (iterate_fd passes "FD/FD_i")
    mkpath(joinpath(res_path, dirname(filename)))

    ctx = solver_context(simcase, dΩ, P, Q; transient=true)
    lsolver = linear_solver(linear_backend, ctx)

    # rebuilt once per chunk, around the current value of uh_lin;
    # `constant_forms` is what lets Gridap reuse the factorization for every
    # step inside the chunk
    make_operator = function ()
        m, res, rhs = equations_primal(simcase, prob, uh_lin, :unsteady)
        return TransientLinearFEOperator((res, m), rhs, X, Y; constant_forms=(true, true))
    end

    # advance the frozen linearization to the latest velocity state
    refresh! = function (_step, state)
        xh_state = FEFunction(X(t0), state)
        copyto!(get_free_dof_values(uh_lin), get_free_dof_values(first(xh_state)))
    end

    createpvd(filename) do pvd
        pvd[t0] = createvtk(Ω, joinpath(res_path, "$(filename)_0.vtu");
            nsubcells=order, cellfields=["uh" => uh0, "ph" => ph0])

        on_step! = function (idx, t, xhtn)
            uh, ph = xhtn
            push!(UH, copy(uh.free_values))
            push!(PH, copy(ph.free_values))

            if vtu_interval > 0 && mod(idx, vtu_interval) == 0
                pvd[t] = createvtk(Ω, joinpath(res_path, "$(filename)_$t.vtu");
                    nsubcells=order, cellfields=["uh" => uh, "ph" => ph])
            end
        end

        march_frozen_theta(make_operator, lsolver, X, xh0, t0, tF, dt, θ, matrix_freq_update;
            on_step! = on_step!, refresh! = refresh!, label = "Primal")
    end

    avg_UH, avg_PH = time_average_fields(UH, PH, time_window, dt, t0)
    uh0.free_values .= avg_UH
    ph0.free_values .= avg_PH

    return (; uh=uh0, ph=ph0, history=(; UH, PH))
end

"""
    time_average_fields(UH, PH, time_window, dt, t0)

Average the snapshot vectors `UH`, `PH` over the steps whose time lies in `time_window`.
"""
function time_average_fields(UH, PH, time_window, dt::Float64, t0::Float64)
    t_lo, t_hi = time_window
    times = t0 .+ dt .* (0:length(UH)-1)
    indices = findall(t -> t_lo ≤ t ≤ t_hi, times)

    return Statistics.mean(UH[indices]), Statistics.mean(PH[indices])
end
