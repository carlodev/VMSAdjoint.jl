#############################################################################
# Adjoint incompressible Navier–Stokes solvers (steady / unsteady VMS)
#############################################################################

"""
    solve_inc_adj(am, simcase, d_bc, [filename,] timed::Symbol, uh, ph;
                  solverp=AdjointSolverParameters(), history=nothing)

Solve the adjoint problem, `timed ∈ (:steady, :unsteady)`, on the mesh of `am`
(its [`AdjFEProblem`](@ref)), with airfoil Dirichlet value `d_bc = -dJ/d[CD,CL]`
and primal solution `(uh, ph)`.
When `filename` is omitted it defaults to `"inc-adj-<timed>"`.
`solverp` ([`AdjointSolverParameters`](@ref)) sets the linear solver, and for
`:unsteady` the chunk length `matrix_freq_update` and the start-up steps
`transient_steps` discarded from the averaging (see [`solve_inc_adj_unsteady`](@ref)).

Returns a named tuple whose first two entries are the adjoint velocity and
pressure, so `ϕu, ϕp = solve_inc_adj(...)` works for both:
- `:steady`: `(; ϕu, ϕp)`;
- `:unsteady`: `(; ϕu, ϕp, wall_shear_corr)`, with `ϕu, ϕp` time averages and
  `wall_shear_corr` the time-averaged wall-shear correlation per side tag, which
  the gradient needs (`compute_sensitivity(...; wall_shear_corr)`).

`:unsteady` needs `history`, the primal history that `solve_svms_primal(:unsteady)`
returns (the velocity at every time step, from SVMS's snapshots); the steady solver
ignores it.
"""
function solve_inc_adj(am::AirfoilModel, simcase::Airfoil, d_bc::Vector{Float64}, timed::Symbol, uh, ph; solverp::AdjointSolverParameters=AdjointSolverParameters(), history=nothing)
    solve_inc_adj(am, simcase, d_bc, "inc-adj-$timed", timed, uh, ph; solverp=solverp, history=history)
end

function solve_inc_adj(am::AirfoilModel, simcase::Airfoil, d_bc::Vector{Float64}, filename::String, timed::Symbol, uh, ph; solverp::AdjointSolverParameters=AdjointSolverParameters(), history=nothing)
    if timed === :steady
        solve_inc_adj_steady(am.problem, simcase, d_bc, filename, uh, ph, solverp.linear_backend)
    elseif timed === :unsteady
        isnothing(history) && throw(ArgumentError(
            "the unsteady adjoint needs the primal history: pass `history`, as returned " *
            "by solve_svms_primal(am, simcase, :unsteady; dir)"))
        solve_inc_adj_unsteady(am.problem, simcase, d_bc, filename, uh, ph, history, solverp)
    else
        throw(ArgumentError("timed must be :steady or :unsteady, got :$timed"))
    end
end

#############################################################################
# Steady solver
#############################################################################

function solve_inc_adj_steady(prob::AdjFEProblem, simcase::Airfoil, d_boundary::Vector{Float64}, filename, uh, ph, linear_backend::Symbol=:cpu)
    (; order, Ω, dΩ) = prob
    D = space_dim(simcase)

    V_adj, Q_adj = prob.V, prob.Q
    @info "Solving Steady Adjoint, airfoil boundary condition: $d_boundary"

    u_zero = VectorValue(zeros(D)...)
    # values in the order of the Dirichlet tags of prob.V: airfoil, outlet, limits
    U_adj = TrialFESpace(V_adj, [boundary_vector(d_boundary, D), u_zero, u_zero])
    P_adj = TrialFESpace(Q_adj, 0.0)

    Y_adj = velocity_pressure_space(V_adj, Q_adj, linear_backend)
    X_adj = velocity_pressure_space(U_adj, P_adj, linear_backend)

    res_adj, rhs_adj = equations_adjoint(simcase, prob, uh, :steady; ph)
    op_adj = AffineFEOperator(res_adj, rhs_adj, X_adj, Y_adj)

    ctx = solver_context(simcase, dΩ, P_adj, Q_adj; transient=false)
    solver = LinearFESolver(linear_solver(linear_backend, ctx))
    ϕu, ϕp = Gridap.solve(solver, op_adj)

    res_path = "Results_adj"
    # `filename` may carry a directory
    mkpath(isnothing(filename) ? res_path : joinpath(res_path, dirname(filename)))

    if !isnothing(filename)
        writevtk(Ω, joinpath(res_path, "$filename.vtu"); nsubcells=order,
            cellfields=["phi-u" => ϕu, "phi-p" => ϕp, "uh" => uh, "ph" => ph])
    end

    return (; ϕu, ϕp)
end

#############################################################################
# Unsteady solver
#############################################################################

"""
    solve_inc_adj_unsteady(prob, simcase, d_boundary, filename, uh, ph, history, solverp)

Unsteady adjoint solve. The adjoint marches BACKWARD in physical time, so its
start-up transient sits at the *end* of the physical record, in
`t ∈ (tF - adj_transient_steps·dt, tF]`, with `adj_transient_steps =
solverp.transient_steps`. Those steps are excluded both from the
time-average of the adjoint fields and from the wall-shear correlation, so that
the two are averaged over the same physical window.

`adj_transient_steps` is a convergence parameter, not a physical constant: how
long the adjoint takes to forget its terminal condition depends on the flow and
the discretization. Sweep it (together with the primal averaging window) before
trusting an unsteady gradient — a gradient that moves when it changes is
windowed rather than converged.

The operator is linearized, chunk by chunk, about primal snapshots of
`history.UH`, copied into a field of its own: `uh`, the primal mean, is not
modified. It is rebuilt every `solverp.matrix_freq_update` steps, the adjoint's
own chunk length; θ is the primal's (`SolverParameters`).
"""
function solve_inc_adj_unsteady(prob::AdjFEProblem, simcase::Airfoil, d_boundary::Vector{Float64}, filename, uh, ph, history, solverp::AdjointSolverParameters)
    (; linear_backend, matrix_freq_update) = solverp
    adj_transient_steps = solverp.transient_steps
    D = space_dim(simcase)
    (; order, Ω, dΩ) = prob
    (; t0, tF, dt, time_window) = time_params(simcase)
    (; θ) = solver_params(simcase)
    (; vtu_interval) = export_params(simcase) # a .vtu every vtu_interval steps; 0: only the initial one
    (; UH) = history

    V_adj, Q_adj = prob.V, prob.Q
    @info "Solving Unsteady Adjoint, airfoil boundary condition: $d_boundary"

    u0 = ConstantInTime(boundary_vector(d_boundary, D))
    u_walls = ConstantInTime(VectorValue(zeros(D)...))
    p0 = ConstantInTime(0.0)

    # values in the order of the Dirichlet tags of prob.V: airfoil, outlet, limits
    U_adj = TransientTrialFESpace(V_adj, [u0, u_walls, u_walls])
    P_adj = TransientTrialFESpace(Q_adj, p0)

    Y_adj = velocity_pressure_space(V_adj, Q_adj, linear_backend)
    X_adj = velocity_pressure_space(U_adj, P_adj, linear_backend)

    uh0_adj = interpolate(u0(t0), U_adj(t0))
    ph0_adj = interpolate(p0(t0), P_adj(t0))

    xh0_adj = interpolate([uh0_adj, ph0_adj], X_adj(t0))

    UH_ADJ = [copy(uh0_adj.free_values)]
    PH_ADJ = [copy(ph0_adj.free_values)]

    res_path = "Results_unsteady_adj"
    # `filename` may carry a directory
    mkpath(joinpath(res_path, dirname(filename)))

    time_vec = collect(t0:dt:tF)
    t_length = length(time_vec)

    # Frozen linearization for the adjoint.
    #
    # Adjoint pseudo-step `idx` corresponds to physical index `t_length - idx`.
    # Unlike the primal — which can only lag its linearization, being causal —
    # the adjoint has the whole primal history available, so the frozen state is
    # taken at the MIDPOINT of the chunk it will be used for rather than at its
    # start. That centres the O(freq·dt) linearization error instead of biasing
    # it to one side, at no cost.
    #
    # NOTE: freezing the primal state over a chunk is a physics approximation
    # that feeds straight into the sensitivity. Validate a production
    # `matrix_freq_update` against `matrix_freq_update = 1` on one design before
    # trusting the gradient (see `march_frozen_theta`).
    #
    # The linearization field is a copy on the primal's trial space: writing
    # the snapshots into `uh` itself would overwrite the primal mean the caller
    # holds.
    uh_lin = FEFunction(get_fe_space(uh), copy(get_free_dof_values(uh)))
    # with the primal's VMS2, the adjoint's needs the primal residual at the same
    # step: its pressure, and its velocity one step before (the snapshot before;
    # at t0, the same one: no time term)
    vms2 = has_reynolds_stress(simcase)
    vms2 && !hasproperty(history, :PH) && throw(ArgumentError(
        "the unsteady adjoint VMS2 term needs the primal pressure at every time step: `history.PH`"))
    ph_lin = vms2 ? FEFunction(get_fe_space(ph), copy(get_free_dof_values(ph))) : nothing
    uh_prev_lin = vms2 ? FEFunction(get_fe_space(uh), copy(get_free_dof_values(uh))) : nothing
    set_linearization! = function (steps_done::Int)
        nnext = min(matrix_freq_update, (t_length - 1) - steps_done)
        nnext <= 0 && return nothing
        idx_mid = t_length - (steps_done + (nnext + 1) ÷ 2)
        idx_mid = clamp(idx_mid, 1, length(UH))
        copyto!(get_free_dof_values(uh_lin), UH[idx_mid])
        if vms2
            copyto!(get_free_dof_values(ph_lin), history.PH[idx_mid])
            copyto!(get_free_dof_values(uh_prev_lin), UH[max(idx_mid - 1, 1)])
        end
        return nothing
    end
    set_linearization!(0)

    ctx = solver_context(simcase, dΩ, P_adj, Q_adj; transient=true)
    lsolver = linear_solver(linear_backend, ctx)

    make_operator = function ()
        m_adj, res_adj, rhs_adj = equations_adjoint(simcase, prob, uh_lin, :unsteady; ph=ph_lin, uh_prev=uh_prev_lin)
        return TransientLinearFEOperator((res_adj, m_adj), rhs_adj, X_adj, Y_adj;
            constant_forms=(true, true))
    end

    refresh! = function (steps_done, _state)
        set_linearization!(steps_done)
    end

    createpvd(filename) do pvd
        pvd[time_vec[end]] = createvtk(Ω, joinpath(res_path, "$(filename)_$tF.vtu");
            nsubcells=order, cellfields=["uh-adj" => uh0_adj, "ph-adj" => ph0_adj])

        on_step! = function (idx, _t, xhtn)
            ϕu, ϕp = xhtn

            push!(UH_ADJ, copy(ϕu.free_values))
            push!(PH_ADJ, copy(ϕp.free_values))

            if vtu_interval > 0 && mod(idx, vtu_interval) == 0
                # adjoint pseudo-step idx maps to physical time time_vec[t_length - idx]
                t_adj = time_vec[max(1, t_length - idx)]
                pvd[t_adj] = createvtk(Ω, joinpath(res_path, "$(filename)_$t_adj.vtu");
                    nsubcells=order, cellfields=["uh-adj" => ϕu, "ph-adj" => ϕp])
            end
        end

        march_frozen_theta(make_operator, lsolver, X_adj, xh0_adj, t0, tF, dt, θ, matrix_freq_update;
            on_step! = on_step!, refresh! = refresh!, label = "Adjoint")
    end

    # UH_ADJ is indexed by the adjoint pseudo-time τ ∈ [t0, tF]; physical time is
    # t = tF - (τ - t0). Average over the primal averaging window in physical time,
    # skipping the adjoint start-up transient (physical times in
    # (tF - adj_transient_steps·dt, tF], i.e. the first `adj_transient_steps`
    # pseudo-time steps) — same window as `store_wall_shear_correlation!`.
    t_hi_phys = min(time_window[2], tF - adj_transient_steps * dt)
    @assert t_hi_phys > time_window[1] "Adjoint Time Window Averaging not consistent: " *
                                       "time_window = $time_window, tF = $tF, adj_transient_steps = $adj_transient_steps"
    time_window_adj = (t0 + tF - t_hi_phys, t0 + tF - time_window[1])

    avg_UH_ADJ, avg_PH_ADJ = time_average_fields(UH_ADJ, PH_ADJ, time_window_adj, dt, t0)
    uh0_adj.free_values .= avg_UH_ADJ
    ph0_adj.free_values .= avg_PH_ADJ

    wall_shear_corr = wall_shear_correlation(prob, simcase, U_adj(0.0), UH, UH_ADJ, time_vec, adj_transient_steps)

    return (; ϕu=uh0_adj, ϕp=ph0_adj, wall_shear_corr)
end

"""
    wall_shear_correlation(prob, simcase, Uadj0, UH, UH_ADJ, time_vec, adj_transient_steps=10)

Covariance-correct unsteady sensitivity seed (Srinath & Mittal, JCP 2010).

Builds the time-AVERAGED wall-shear product `S = ⟨(∂v_t/∂n)(∂ψ_t/∂n)⟩` over the
physical averaging window, pairing primal `v(t)` and adjoint `ψ(t)` at the SAME
physical time, on each side of `prob.sides`, and returns it as a `Dict`
tag => `S`. Keeping `S` (rather than multiplying the two time-averaged fields)
keeps the primal–adjoint covariance term; the gradient then only needs
`∫_Γ ν S δβ dΓ` per design parameter.

The primal is rebuilt on the test space (airfoil no-slip ⇒ homogeneous Dirichlet),
the adjoint on the trial space at t=0 (airfoil Dirichlet constant in time).

`S` is accumulated as a Galerkin projection onto a discontinuous space on `Γ`,
NOT as `sum` over a vector of lazy `CellField`s. The latter builds an `N`-deep
nested `Operation` tree — every one of the `N-1` additions creates a deeper
parametric type that Julia specializes from scratch — and the tree is then
re-evaluated once per design parameter inside `sensitivity_loop`. At the window
lengths this paper uses (`N ≈ 500`) that does not terminate in practical time.
"""
function wall_shear_correlation(prob::AdjFEProblem, simcase::Airfoil, Uadj0, UH, UH_ADJ, time_vec, adj_transient_steps::Int=10)
    V_prim, _ = create_primal_spaces(prob.model, simcase)
    return Dict(tag => wall_shear_correlation(w, prob.order, simcase, V_prim, Uadj0, UH, UH_ADJ, time_vec, adj_transient_steps)
                for (tag, w) in prob.sides)
end

"`S` on the faces of one side (`w`, an SVMS `WallForce`)."
function wall_shear_correlation(w::WallForce, order::Int, simcase::Airfoil, V_prim, Uadj0, UH, UH_ADJ, time_vec, adj_transient_steps::Int)
    dΓ, nΓ = w.dΓ, w.n_Γ
    Γ = get_triangulation(dΓ.quad)   # a Measure reaches its faces through its quadrature
    (; tF, dt, time_window) = time_params(simcase)

    ∂ₙᵗ(u) = tangential_normal_derivative(u, nΓ)

    # skip the last adj_transient_steps*dt near tF: that is the adjoint start-up transient
    t_hi = min(time_window[2], tF - adj_transient_steps * dt)
    win = findall(t -> time_window[1] <= t <= t_hi, time_vec)
    @assert !isempty(win) "Sensitivity averaging window contains no time step"

    # physical index j: primal = UH[j], adjoint = UH_ADJ[t_length - j + 1]
    t_length = length(time_vec)
    S_snapshot(j) = ∂ₙᵗ(FEFunction(V_prim, UH[j])) ⋅
                    ∂ₙᵗ(FEFunction(Uadj0, UH_ADJ[t_length-j+1]))

    # On straight-sided faces ∂ₙᵗ of an order-`order` velocity is a polynomial of
    # degree `order-1`, so S has degree 2(order-1) per face and lies exactly in
    # `V_S`: the projection is an identity on S, not an approximation. `dΓ`
    # integrates with degree 2·order, so mass matrix and right-hand sides are
    # exact too. The result is a plain FEFunction — depth 1, one assembly per
    # snapshot, O(1) per design parameter afterwards.
    deg_S = max(2 * (order - 1), 0)
    V_S = FESpace(Γ, ReferenceFE(lagrangian, Float64, deg_S); conformity=:L2)
    M_fact = lu(assemble_matrix((u, v) -> ∫(u * v)dΓ, V_S, V_S))

    # Verify exactness on a few snapshots before spending the whole window on it:
    # if these are not at roundoff the degree argument is wrong for this mesh
    # (curved boundary faces) and every gradient built on S would be silently off.
    l2Γ(f) = sqrt(abs(sum(∫(f * f)dΓ)))
    for j in win[unique([1, cld(length(win), 2), length(win)])]
        Sx = S_snapshot(j)
        Sp = FEFunction(V_S, M_fact \ assemble_vector(v -> ∫(Sx * v)dΓ, V_S))
        err = l2Γ(Sp - Sx) / l2Γ(Sx)
        err < 1e-10 || error("wall-shear projection is not exact (relative L2 error " *
                             "$(err) at t = $(time_vec[j])): S is not in the " *
                             "degree-$(deg_S) space on this mesh.")
    end

    b_S = zeros(num_free_dofs(V_S))
    for j in win
        b_S .+= assemble_vector(v -> ∫(S_snapshot(j) * v)dΓ, V_S)
    end

    return FEFunction(V_S, M_fact \ (b_S ./ length(win)))
end
