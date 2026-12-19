"""
    finite_difference_analysis(adjoint_airfoil_problem::AdjointProblem; idxs = all) -> (dJ, [dCD, dCL])

One-sided finite differences of the objective and of `[CD, CL]` for the design
parameters `idxs`, with the signed steps `perturbation_steps(adesign, solver.δ)`.
Every primal is `solver.primal`'s, as in the optimization (`solve_primal`), each in
a PETSc session of its own; the perturbed ones start from the baseline's.
The design is meshed once with the case's `AirfoilMesh` (`MeshFiles/baseline...`),
and every perturbed design deforms that mesh, as the adjoint gradient does
(`perturbed_airfoil_model`), in the perturbed primal's PETSc session. MAIN writes
`FD/FD_gradient.csv`. Collective.
"""
function finite_difference_analysis(adjoint_airfoil_problem::AdjointProblem; idxs::Vector{Int64}=Int64[])
    @unpack timesol, adesign, J, vbcase, solver= adjoint_airfoil_problem
    @unpack thick_penalty = solver

    tsol = timesol[1]

    fddir = "FD"
    on_main(() -> mkpath(fddir))

    airfoil_case = vbcase
    Ndes = length(design_parameters(adesign)) #number of design parameters

    if isempty(idxs)
        idxs = collect(1:1:Ndes)
    else
        @assert maximum(idxs) <= Ndes "The IDX of Finite Difference has to be in the range of tha maximum number of design parameters; maximum(idxs) = $(maximum(idxs)), Number of design parameters: $Ndes"
    end

    shiftv = perturbation_steps(adesign, solver.δ)   # outward: +δ on the upper surface, -δ on the lower

    am = AirfoilModel(adesign, airfoil_case; name="baseline")
    writevtk(am.problem.model, joinpath(fddir,"model_FD_0"))

    fval0, CLCD0, warm = with_petsc(solver.solverp; stage="the baseline primal of the finite differences") do
        p = solve_primal(am, airfoil_case, tsol; primal=solver.primal, dir=joinpath(fddir, "FD_0"), solverp=solver.solverp)
        obj_fun(am, airfoil_case, p.uh, p.ph, thick_penalty, J)..., p.warm
    end
    fval_fd, CLCD_fd = iterate_fd(shiftv,idxs, adesign, am, airfoil_case,tsol,thick_penalty, J, solver; warm_start=warm)

    fval_grad = (fval_fd .- fval0)./shiftv
    CLCD_grad= map(CLCDi-> CLCDi .- CLCD0, CLCD_fd) ./shiftv   # [dCD, dCL] per parameter

    on_main(() -> write_fd_csv(joinpath(fddir, "FD_gradient.csv"), idxs, shiftv, fval_grad, CLCD_grad))


    return fval_grad, CLCD_grad

end

"""
    write_fd_csv(file, idxs, shift, fval_grad, CDCL_grad)

One-sided finite-difference gradient, one row per perturbed parameter:
`i, delta, dJ, dCD, dCL`.
"""
function write_fd_csv(file, idxs, shift, fval_grad, CDCL_grad)
    open(file, "w") do io
        println(io, "i,delta,dJ,dCD,dCL")
        for i in idxs
            println(io, join((i, repr(shift[i]), repr(fval_grad[i]), repr(CDCL_grad[i][1]), repr(CDCL_grad[i][2])), ","))
        end
    end
end

"""
    iterate_fd(shift, idxs, adesign, am0, airfoil_case, tsol, thick_penalty, J, solver; warm_start = nothing)

Re-solve the primal flow on each perturbed geometry, for the finite-difference
gradient: `solver.primal`'s primal (`solve_primal`), started from `warm_start` (the
baseline's, whose mesh every perturbed one deforms), in a PETSc session per
perturbation (its mesh motion and its primal). Collective.

The perturbed geometries come from [`perturbed_airfoil_model`](@ref), i.e. from
the *same* code path the adjoint sensitivity uses: both sides of an
FD-vs-adjoint comparison see meshes with identical topology, differing only by
the node displacement being differentiated. Remeshing each perturbation instead
would inject a mesh-dependent difference into `ΔJ` that is unrelated to the
shape derivative and that, at the small `δ` an FD check needs, can be the same
order as the signal (Gmsh's unstructured meshes are not even deterministic).
"""
function iterate_fd(shift::Vector{Float64}, idxs::Vector{Int64}, adesign::AirfoilDesign, am0::AirfoilModel, airfoil_case::Airfoil,tsol::Symbol,thick_penalty, J::Function, solver::AdjSolver;
                    warm_start=nothing)
    fddir = "FD"
    on_main(() -> mkpath(fddir))

    # sized by the TOTAL number of design parameters: the loop indexes by the
    # design index i ∈ idxs, which may be a non-contiguous subset
    Ndes = length(shift)
    fval_fd = zeros(Ndes)
    CLCD_fd = [zeros(2) for _ in 1:Ndes]


    for i in idxs

        ss = shift[i]

        @info_main "Perturbation Domain $i"

        fval_fd[i], CLCD_fd[i] = with_petsc(solver.solverp; stage="the primal of perturbation $i") do
            am_tmp, _ = perturbed_airfoil_model(adesign, i, ss, am0, airfoil_case, solver)
            p = solve_primal(am_tmp, airfoil_case, tsol; primal=solver.primal, dir=joinpath(fddir, "FD_$i"),
                warm_start, solverp=solver.solverp)
            obj_fun(am_tmp, airfoil_case, p.uh, p.ph, thick_penalty, J)
        end

    end

    return fval_fd, CLCD_fd
end

