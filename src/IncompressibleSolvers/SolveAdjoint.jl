#############################################################################
# Adjoint incompressible Navier–Stokes solvers (steady / unsteady VMS)
#############################################################################

"""
    solve_inc_adj(am, simcase, d_bc, [dir,] timed::Symbol, uh, ph;
                  solverp=AdjointSolverParameters(), exportp=AdjointExportParameters(),
                  history=nothing, sensitivity=nothing)

Solve the adjoint problem, `timed ∈ (:steady, :unsteady)`, on the mesh of `am`
(its [`AdjFEProblem`](@ref)), with airfoil Dirichlet value `d_bc = -dJ/d[CD,CL]`
and primal solution `(uh, ph)`. Collective.
The output goes to the folder `dir`, `"inc-adj-<timed>"` when omitted: the `.vtu`
files in `dir/vtu` (steady: `adjoint.pvtu`; unsteady: `adjoint_<t>.pvtu`, listed
in `dir/adjoint.pvd`).
The linear systems are solved by PETSc ([`CoupledPETScSolver`](@ref)), in the PETSc
session already open (the design's) or in one of its own, with the options of
`solverp` ([`AdjointSolverParameters`](@ref)), which for `:unsteady` also sets the
start-up steps `transient_steps` discarded from the averaging (see
[`solve_inc_adj_unsteady`](@ref)) and θ (by default the primal's). The unsteady
chunk length is the primal's, from SVMS's `SolverParameters`. `exportp`
([`AdjointExportParameters`](@ref)) sets the fields and interval of the `.vtu` files.

Returns a named tuple whose first two entries are the adjoint velocity and
pressure, so `ϕu, ϕp = solve_inc_adj(...)` works for both:
- `:steady`: `(; ϕu, ϕp)`;
- `:unsteady`: `(; ϕu, ϕp, gradient)`, with `ϕu, ϕp` time averages and `gradient`
  the time average of `sensitivity` over the window (`nothing` without it).

`:unsteady` needs `history`, the [`PrimalHistory`](@ref) that
`solve_svms_primal(:unsteady)` returns (the primal at every time step, read from
SVMS's snapshots when needed), and takes `sensitivity`, the shape sensitivity of
the design (`shape_sensitivity(am, d, simcase)`): a function `(u, ψ) -> Vector`
of the primal and adjoint velocities at one time step, this rank's part of the
gradient integrals. The steady solver ignores both: its gradient comes from `ϕu`
(`compute_gradient`).
"""
function solve_inc_adj(am::AirfoilModel, simcase::Airfoil, d_bc::Vector{Float64}, timed::Symbol, uh, ph; kwargs...)
    solve_inc_adj(am, simcase, d_bc, "inc-adj-$timed", timed, uh, ph; kwargs...)
end

function solve_inc_adj(am::AirfoilModel, simcase::Airfoil, d_bc::Vector{Float64}, dir::String, timed::Symbol, uh, ph;
                       solverp::AdjointSolverParameters=AdjointSolverParameters(),
                       exportp::AdjointExportParameters=AdjointExportParameters(), history=nothing, sensitivity=nothing)
    timed in (:steady, :unsteady) || throw(ArgumentError("timed must be :steady or :unsteady, got :$timed"))
    timed === :unsteady && isnothing(history) && throw(ArgumentError(
        "the unsteady adjoint needs the primal history: pass `history`, as returned " *
        "by solve_svms_primal(am, simcase, :unsteady; dir)"))
    return in_petsc_session(solverp; stage="the $timed adjoint") do
        timed === :steady ? solve_inc_adj_steady(am.problem, simcase, d_bc, dir, uh, ph, exportp) :
        solve_inc_adj_unsteady(am.problem, simcase, d_bc, dir, uh, ph, history, solverp, exportp, sensitivity)
    end
end

"""
    adjoint_vtu_fields(exportp, primal, uhadj, phadj) -> Vector{Pair{String,Any}}

The fields of one `.vtu` file of the adjoint, named and chosen by
`exportp.vtu_export`. `primal()` returns `(uh, ph)`: it is called only when one of
them is written, because the unsteady adjoint reads them from SVMS's files.
Collective.
"""
function adjoint_vtu_fields(exportp::AdjointExportParameters, primal::Function, uhadj, phadj)
    names = exportp.vtu_export
    fields = Dict{String,Any}("uhadj" => uhadj, "phadj" => phadj)
    if "uh" in names || "ph" in names
        fields["uh"], fields["ph"] = primal()
    end
    return Pair{String,Any}[name => fields[name] for name in names]
end

#############################################################################
# Steady solver
#############################################################################

function solve_inc_adj_steady(prob::AdjFEProblem, simcase::Airfoil, d_boundary::Vector{Float64}, dir, uh, ph,
                              exportp::AdjointExportParameters)
    (; order, Ω) = prob
    D = space_dim(simcase)

    V_adj, Q_adj = prob.V, prob.Q
    @info_main "Solving Steady Adjoint, airfoil boundary condition: $d_boundary"

    u_zero = VectorValue(zeros(D)...)
    # values in the order of the Dirichlet tags of prob.V: airfoil, outlet, limits
    U_adj = TrialFESpace(V_adj, [boundary_vector(d_boundary, D), u_zero, u_zero])
    P_adj = TrialFESpace(Q_adj, 0.0)

    Y_adj = MultiFieldFESpace([V_adj, Q_adj])
    X_adj = MultiFieldFESpace([U_adj, P_adj])

    res_adj, rhs_adj = equations_adjoint(simcase, prob, uh, :steady; ph)
    op_adj = AffineFEOperator(res_adj, rhs_adj, X_adj, Y_adj)

    solver = coupled_solver(Y_adj, D)
    ϕu, ϕp = Gridap.solve(LinearFESolver(solver), op_adj)
    release!(solver)

    if !isempty(exportp.vtu_export)
        vtu_dir = joinpath(dir, "vtu")
        # the folder on MAIN, then every rank writes its .vtu
        on_main(() -> mkpath(vtu_dir))
        writevtk(Ω, joinpath(vtu_dir, "adjoint"); nsubcells=order, cellfields=adjoint_vtu_fields(exportp, () -> (uh, ph), ϕu, ϕp))
    end

    return (; ϕu, ϕp)
end

#############################################################################
# Unsteady solver
#############################################################################

"""
    solve_inc_adj_unsteady(prob, simcase, d_boundary, dir, uh, ph, history, solverp, exportp, sensitivity)

Unsteady adjoint solve. The adjoint marches BACKWARD in physical time, so its
start-up transient sits at the *end* of the physical record, in
`t ∈ (tF - adj_transient_steps·dt, tF]`, with `adj_transient_steps =
solverp.transient_steps`. Those steps are excluded both from the
time-average of the adjoint fields and from the gradient, so that
the two are averaged over the same physical window. The march starts from
ψ = 0 in the domain, with the force direction on the airfoil
([`adjoint_terminal_velocity`](@ref)).

`adj_transient_steps` is a convergence parameter, not a physical constant: how
long the adjoint takes to forget its terminal condition depends on the flow and
the discretization. Sweep it (together with the primal averaging window) before
trusting an unsteady gradient — a gradient that moves when it changes is
windowed rather than converged.

The operator is linearized, chunk by chunk, about the primal snapshot at the
chunk's midpoint, read from `history` ([`PrimalHistory`](@ref)); `uh`, the primal
mean, is not modified. It is rebuilt every `matrix_freq_update` steps, from SVMS's
`SolverParameters`, as SVMS's own time loop updates its matrices (owner, 2026-12-20).
θ is `solverp.θ`, or the primal's when that is `nothing`. Every chunk copies its
matrix into the same PETSc matrix ([`CoupledPETScSolver`](@ref)), so PETSc keeps its
symbolic setup for the whole march.

Nothing of the march is kept in memory: the adjoint fields are averaged as they
come (a running sum of their own free values), and at each step of the window
`sensitivity(u, ψ)` adds this rank's part of the gradient integrals of the primal
velocity `u` and the adjoint velocity `ψ` at the same physical time, which
keeps the primal–adjoint covariance that a product of time averages drops
(Srinath & Mittal, JCP 2010). One reduction over the ranks at the end gives the
`gradient`, the average over the window's steps.
"""
function solve_inc_adj_unsteady(prob::AdjFEProblem, simcase::Airfoil, d_boundary::Vector{Float64}, dir, uh, ph,
                                history, solverp::AdjointSolverParameters, exportp::AdjointExportParameters,
                                sensitivity=nothing)
    adj_transient_steps = solverp.transient_steps
    D = space_dim(simcase)
    (; order, Ω) = prob
    (; t0, tF, dt, time_window) = time_params(simcase)
    (; matrix_freq_update) = solver_params(simcase)
    θ = something(solverp.θ, solver_params(simcase).θ)
    # a .vtu every vtu_interval steps; 0: only the initial one
    vtu_interval = something(exportp.vtu_interval, export_params(simcase).vtu_interval)

    V_adj, Q_adj = prob.V, prob.Q
    @info_main "Solving Unsteady Adjoint, airfoil boundary condition: $d_boundary, θ = $θ"

    u0 = ConstantInTime(boundary_vector(d_boundary, D))
    u_walls = ConstantInTime(VectorValue(zeros(D)...))
    p0 = ConstantInTime(0.0)

    # values in the order of the Dirichlet tags of prob.V: airfoil, outlet, limits
    U_adj = TransientTrialFESpace(V_adj, [u0, u_walls, u_walls])
    P_adj = TransientTrialFESpace(Q_adj, p0)

    Y_adj = MultiFieldFESpace([V_adj, Q_adj])
    X_adj = MultiFieldFESpace([U_adj, P_adj])

    uh0_adj = adjoint_terminal_velocity(U_adj(t0), D)
    ph0_adj = interpolate(p0(t0), P_adj(t0))

    xh0_adj = interpolate([uh0_adj, ph0_adj], X_adj(t0))

    time_vec = collect(t0:dt:tF)
    t_length = length(time_vec)
    length(history) == t_length || error("the primal history has $(length(history)) time steps, the adjoint " *
                                         "marches over $t_length (t0:dt:tF)")

    # Adjoint pseudo-step `idx` (0 the terminal condition) is at physical index
    # `t_length - idx`, at pseudo-time `t0 + idx·dt`.
    #
    # The window of the averages, in physical time: the primal's averaging
    # window, without the adjoint start-up transient (physical times in
    # (tF - adj_transient_steps·dt, tF], the first `adj_transient_steps`
    # pseudo-steps). The adjoint fields are averaged over the same window in
    # pseudo-time, the gradient over its physical steps.
    t_hi_phys = min(time_window[2], tF - adj_transient_steps * dt)
    t_hi_phys > time_window[1] || error("Adjoint Time Window Averaging not consistent: time_window = $time_window, " *
                                        "tF = $tF, adj_transient_steps = $adj_transient_steps")
    t_lo_adj, t_hi_adj = t0 + tF - t_hi_phys, t0 + tF - time_window[1]
    in_average(idx) = t_lo_adj ≤ t0 + dt * idx ≤ t_hi_adj
    in_gradient(idx) = time_window[1] <= time_vec[t_length-idx] <= t_hi_phys
    n_average = count(in_average, 0:t_length-1)
    n_gradient = count(in_gradient, 0:t_length-1)
    n_average > 0 && n_gradient > 0 || error("the averaging window $time_window contains no time step of the adjoint")

    # Running sums: of the own free values of the adjoint fields (the averages'
    # FE functions take their ghost values from the owners), and of this rank's
    # part of the gradient integrals.
    sum_u, sum_p = zero_free_values(U_adj(t0)), zero_free_values(P_adj(t0))
    g_local = nothing
    accumulate! = function (idx, ϕu, ϕp)
        if in_average(idx)
            add_own_values!(sum_u, get_free_dof_values(ϕu))
            add_own_values!(sum_p, get_free_dof_values(ϕp))
        end
        if !isnothing(sensitivity) && in_gradient(idx)
            u_primal, _ = history[t_length-idx]
            g = sensitivity(u_primal, ϕu)
            g_local = isnothing(g_local) ? copy(g) : (g_local .+= g)
        end
        return nothing
    end

    # Frozen linearization for the adjoint.
    #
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
    # The linearization fields are the snapshots themselves, read from the
    # files: `uh`, the primal mean the caller holds, is not touched.
    #
    # With the primal's VMS2, the adjoint's needs the primal residual at the same
    # step: its pressure, and its velocity one step before (the snapshot before;
    # at t0, the same one: no time term).
    vms2 = has_reynolds_stress(simcase)
    lin = Ref{Any}(nothing)
    set_linearization! = function (steps_done::Int)
        nnext = min(matrix_freq_update, (t_length - 1) - steps_done)
        nnext <= 0 && return nothing
        idx_mid = clamp(t_length - (steps_done + (nnext + 1) ÷ 2), 1, length(history))
        u_lin, p_lin = history[idx_mid]
        lin[] = vms2 ? (; uh=u_lin, ph=p_lin, uh_prev=history[max(idx_mid - 1, 1)][1]) :
                (; uh=u_lin, ph=nothing, uh_prev=nothing)
        return nothing
    end
    set_linearization!(0)

    lsolver = coupled_solver(Y_adj, D)

    make_operator = function ()
        (; uh, ph, uh_prev) = lin[]
        m_adj, res_adj, rhs_adj = equations_adjoint(simcase, prob, uh, :unsteady; ph, uh_prev)
        return TransientLinearFEOperator((res_adj, m_adj), rhs_adj, X_adj, Y_adj;
            constant_forms=(true, true))
    end

    refresh! = (steps_done, _state) -> set_linearization!(steps_done)

    write_vtu = !isempty(exportp.vtu_export)
    vtu_dir = joinpath(dir, "vtu")
    # the folder on MAIN, then every rank writes its .vtu
    write_vtu && on_main(() -> mkpath(vtu_dir))
    # the adjoint of pseudo-step idx, with the primal at the same physical time
    vtu(idx, t, ϕu, ϕp) = createvtk(Ω, joinpath(vtu_dir, "adjoint_$t"); nsubcells=order,
        cellfields=adjoint_vtu_fields(exportp, () -> history[t_length-idx], ϕu, ϕp))

    accumulate!(0, uh0_adj, ph0_adj)
    march = function (pvd)
        write_vtu && (pvd[time_vec[end]] = vtu(0, tF, uh0_adj, ph0_adj))

        on_step! = function (idx, _t, xhtn)
            ϕu, ϕp = xhtn
            accumulate!(idx, ϕu, ϕp)

            if write_vtu && vtu_interval > 0 && mod(idx, vtu_interval) == 0
                # adjoint pseudo-step idx maps to physical time time_vec[t_length - idx]
                t_adj = time_vec[max(1, t_length - idx)]
                pvd[t_adj] = vtu(idx, t_adj, ϕu, ϕp)
            end
        end

        march_frozen_theta(make_operator, lsolver, X_adj, xh0_adj, t0, tF, dt, θ, matrix_freq_update;
            on_step! = on_step!, refresh! = refresh!, label = "Adjoint")
    end
    write_vtu ? createpvd(march, va_parts(), joinpath(dir, "adjoint")) : march(nothing)
    @info_main "Adjoint: one PETSc matrix for the march, $(lsolver.setups) numerical setups " *
               "(one per $matrix_freq_update steps, SolverParameters.matrix_freq_update)"
    release!(lsolver)

    scale_own_values!(sum_u, 1 / n_average)
    scale_own_values!(sum_p, 1 / n_average)
    ϕu, ϕp = FEFunction(U_adj(t0), sum_u), FEFunction(P_adj(t0), sum_p)

    gradient = isnothing(sensitivity) ? nothing : global_sum(g_local) ./ n_gradient

    return (; ϕu, ϕp, gradient)
end

"""
    adjoint_terminal_velocity(U, D) -> FEFunction

The adjoint velocity where the backward march starts (physical time `tF`):
zero at every free DOF, and the Dirichlet values of `U` on the boundary (the
force direction on `airfoil`, zero on `outlet` and `limits`).

The objective is averaged in time and has no term at `tF`, so the adjoint's
terminal condition is ψ(tF) = 0 in the domain; the force direction on the
airfoil is its boundary condition at every step. Until 2026-12-19 the march
started from the airfoil's value everywhere in the domain, a field that only
the discarded start-up steps (`transient_steps`) kept out of the averages.
"""
adjoint_terminal_velocity(U, D::Integer) = interpolate(VectorValue(zeros(D)...), U)

"`a += b` on the values each rank owns (a PartitionedArrays `PVector`, or a plain vector on one part)."
add_own_values!(a::PVector, b::PVector) = (map((x, y) -> x .+= y, own_values(a), own_values(b)); a)
add_own_values!(a::AbstractVector, b::AbstractVector) = (a .+= b)

"`a *= s` on the values each rank owns."
scale_own_values!(a::PVector, s::Real) = (map(x -> x .*= s, own_values(a)); a)
scale_own_values!(a::AbstractVector, s::Real) = (a .*= s)
