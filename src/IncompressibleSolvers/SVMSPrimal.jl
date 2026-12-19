#############################################################################
# SVMS as the primal (phase 4)
#############################################################################
#
# Per design, the model of the design (the baseline mesh deformed to it) is
# distributed on one part and given to SVMS (`GivenModel`). SVMS marches the
# flow and writes its field files; its fields come back on VA's serial spaces,
# cell by cell, with no interpolation (`serial_fe_function`). VA stays serial
# until phase 5: one part, on PartitionedArrays' MPI backend with one process.
# Not the debug backend: it sleeps 0.2 s in every exchange on purpose
# (PartitionedArrays 0.3.5, debug_array.jl), five of them per SVMS right-hand
# side, which made a coarse 20-step run take 8 minutes (2026-12-18).
#
# SVMS fixes the whole velocity on `limits` (`create_boundary_conditions` of an
# `Airfoil`); VA's adjoint and its steady verification primal do the same.
#############################################################################

"""
    svms_petsc_options() -> String

PETSc options of SVMS's velocity and pressure solves that work on VA's airfoil
meshes, for `SolverParameters(petsc_options = svms_petsc_options())`: GMRES
preconditioned by block Jacobi, with an LU factorization of each block. On one
process (VA until phase 5) the block is the whole matrix, so each solve is direct,
in one iteration. SVMS's default options (GMRES with GAMG, rtol 1e-10) do not
converge on these meshes: every velocity solve stopped at 10 000 iterations on the
coarse case of the tests (2026-12-18). The local PETSc build has no parallel LU,
so a plain `-pc_type lu` fails on the MPI backend's matrices.
"""
svms_petsc_options() =
    "-vel_ksp_type gmres -vel_ksp_rtol 1e-10 -vel_pc_type bjacobi -vel_sub_pc_type lu " *
    "-pres_ksp_type gmres -pres_ksp_rtol 1e-10 -pres_pc_type bjacobi -pres_sub_pc_type lu -ksp_atol 0.0"

"""
    svms_case(simcase, dmodel; dir, warm_start = "", snapshots = false) -> Airfoil

The SVMS case of a design: `simcase` on the distributed model `dmodel`
(`GivenModel`), with every output of SVMS in the folder `dir`: the field files in
`dir/fields`, the logs, the `.vtu` files, the surface export and the checkpoints
in their own subfolders. The time, physical, turbulence and solver parameters and
the stabilization are those of `simcase`.

- `warm_start`: the field files of the previous design, on the same partition
  (`InitialParameters(fields = warm_start)`). Empty: the run starts from the free
  stream `u_in` everywhere but the walls, as VA's own primal did.
- `snapshots`: a snapshot of the fields at every time step from `t0` to `tF`, for
  the unsteady adjoint.

The surface export (HDF5, every time step, in `dir/surface`) always includes what
the per-design summary reads (`surface_coefficients`): `ph`, `friction` and
`force` on `airfoil`, and the side tags of the mesh (`airfoil_top`,
`airfoil_bottom`) for the split of the sides (`airfoil_surface_export`).
"""
function svms_case(simcase::Airfoil, dmodel; dir::AbstractString, warm_start::AbstractString="",
                   snapshots::Bool=false)
    D = space_dim(simcase)
    sp = simcase.simulationp
    (; t0, tF) = sp.timep
    name_tags, fieldexport = airfoil_surface_export(sp.exportp, side_tags_of(dmodel))
    exportp = ExportParameters(sp.exportp;
        log_dir=joinpath(dir, "Log"), save_sim_dir=joinpath(dir, "vtu"), surface_dir=joinpath(dir, "surface"),
        checkpoint_dir=joinpath(dir, "checkpoint"), fields_dir=joinpath(dir, "fields"),
        snapshot_interval=snapshots ? 1 : 0, snapshot_window=snapshots ? (t0, tF) : nothing,
        # export_field is not recomputed from name_tags by the keyword constructor
        name_tags, fieldexport, export_field=true, surface_format=:hdf5)
    u_in = sp.physicalp.u_in
    initialp = isempty(warm_start) ? InitialParameters(u0=[u_in; zeros(3 - length(u_in))]) :
               InitialParameters(fields=String(warm_start))
    meshp = MeshParameters(ntuple(_ -> 1, D), D, GivenModel(dmodel))
    simulationp = SimulationParameters(sp.timep, sp.physicalp, sp.turbulencep, sp.solverp, exportp, initialp)
    return Airfoil(meshp, simulationp, simcase.sprob)
end

"The side tags of the airfoil in the distributed model `dmodel` (`side_tags`, from its face labeling)."
side_tags_of(dmodel) = side_tags(getany(local_views(dmodel)))

"""
    airfoil_surface_export(exportp, sides) -> (name_tags, fieldexport)

The surface export of `exportp` (`ExportParameters`), with what the per-design
summary needs added: the fields `ph`, `friction` and `force` on `airfoil`, and
`airfoil_top` and `airfoil_bottom` when `sides` has them, with `ph` at least, for
`airfoil_surface`, which uses only their nodes. The tags and fields the case asks
for are kept.
"""
function airfoil_surface_export(exportp, sides)
    tags, fields = String[], Vector{String}[]
    for (tag, f) in zip(exportp.name_tags, exportp.fieldexport)
        isempty(tag) && continue   # ExportParameters' default, [""]: no export
        push!(tags, tag)
        push!(fields, String[x for x in f if !isempty(x)])
    end
    function require!(tag, needed)
        i = findfirst(==(tag), tags)
        i === nothing ? (push!(tags, tag); push!(fields, copy(needed))) : union!(fields[i], needed)
    end
    require!("airfoil", ["ph", "friction", "force"])
    foreach(s -> require!(s, ["ph"]), filter(in(("airfoil_top", "airfoil_bottom")), sides))
    return tags, fields
end

"""
    check_serial_cells(dmodel, smodel)

Error unless the one-part model `dmodel` has the cells of the serial model `smodel`
in the same order, which `serial_fe_function` relies on. `distribute_serial_model`
on one part keeps them: its local cells are all the cells, in their order.
"""
function check_serial_cells(dmodel, smodel)
    cells = getany(map(local_to_global, partition(get_cell_gids(dmodel))))
    length(local_views(dmodel)) == 1 && cells == 1:num_cells(smodel) ||
        error("the distributed model is not the serial model on one part, in the same cell order")
    return nothing
end

"""
    serial_fe_function(fh, U) -> FEFunction of U

The FE function `fh` of a one-part distributed FE space, on the serial space `U` of
the same mesh (in the same cell order, `check_serial_cells`) and of the same
reference element. The cell values of `fh` are gathered into the free and the
Dirichlet values of `U`: exact, with no interpolation, and the Dirichlet values are
those of `fh`.
"""
function serial_fe_function(fh, U)
    cell_vals = getany(map(get_cell_dof_values, local_views(fh)))
    length(cell_vals) == num_cells(get_triangulation(U)) ||
        error("serial_fe_function: $(length(cell_vals)) cells against $(num_cells(get_triangulation(U)))")
    fv, dv = Gridap.FESpaces.gather_free_and_dirichlet_values(U, cell_vals)
    return FEFunction(U, fv, dv)
end

"""
    primal_trial_spaces(model, simcase) -> (U, P)

VA's serial trial spaces of the primal on `model`, with SVMS's boundary values of an
`Airfoil` without synthetic eddies: `u_in` on `inlet` and `limits`, 0 on `airfoil`,
and the pressure 0 on `outlet`.
"""
function primal_trial_spaces(model, simcase::Airfoil)
    D = space_dim(simcase)
    V, Q = create_primal_spaces(model, simcase)
    u_in = VectorValue(physical_params(simcase).u_in...)
    return TrialFESpace(V, [u_in, u_in, zero(VectorValue{D,Float64})]), TrialFESpace(Q, [0.0])
end

"""
    solve_svms_primal(am, simcase, mode; dir, warm_start = "") -> (; uh, ph, fields_dir, history)

The primal of the design `am`, solved by SVMS (phase 4): `simcase` on the model of
`am`, distributed on one part, marched from `t0` to `tF`. Every output of SVMS is in
the folder `dir` (see [`svms_case`](@ref)); its field files, `fields_dir`, can
warm-start the next design (`warm_start`), whose mesh is this one deformed: the
same partition.

- `mode = :steady`: `uh`, `ph` are the time averages over `time_window` when the
  case has one, otherwise the fields at `tF`: the flow the steady adjoint is
  linearized about. `history` is `nothing`.
- `mode = :unsteady`: `uh`, `ph` are the time averages over `time_window`, and
  `history = (; UH, PH)` the free values of the velocity and the pressure at every
  time step `t0:dt:tF`, the initial state first: the in-RAM snapshots of the
  unsteady adjoint (`solve_inc_adj`), read from SVMS's snapshot files. The adjoint
  needs `PH` only with the primal's VMS2 term.

The fields are on VA's serial spaces of the mesh of `am` (`primal_trial_spaces`),
transferred cell by cell from SVMS's (`serial_fe_function`).

The run uses the PETSc session open around it (one per design, `with_petsc`); with
none, SVMS opens and finalizes its own.
"""
function solve_svms_primal(am::AirfoilModel, simcase::Airfoil, mode::Symbol; dir::AbstractString,
                           warm_start::AbstractString="")
    return svms_primal_on_one_part(am, simcase, mode; dir, warm_start) do problem, case
        _, _, fields = solve_case(problem, case)
        time_params(simcase).time_average ? (fields.uh_avg, fields.ph_avg) : (fields.uh, fields.ph)
    end
end

"""
    read_svms_primal(am, simcase, mode; dir, warm_start = "") -> (; uh, ph, fields_dir, history)

The primal of the design `am` that SVMS already solved, in an earlier job, with
`solve_svms_primal(am, simcase, mode; dir, warm_start)`: the same result, read from
SVMS's field files in `dir` instead of computed. The model of `am` must be the
mesh of that run (the separate-job mode recomputes it, `adjoint_job`), and
`warm_start` the same folder, which must still exist for `mode = :unsteady` (the
history starts from its final fields).

The files must be of `simcase` (`check_fields_case`) and on the same partition
(SVMS's `read_fields`); the steady fields are the time averages when the case has a
`time_window` (`/mean`), otherwise the final fields (`/final`).
"""
function read_svms_primal(am::AirfoilModel, simcase::Airfoil, mode::Symbol; dir::AbstractString,
                          warm_start::AbstractString="")
    return svms_primal_on_one_part(am, simcase, mode; dir, warm_start) do problem, case
        fields_dir = export_params(case).fields_dir
        info = read_fields_info(fields_dir)
        check_fields_case(info, simcase, fields_dir)
        mode === :unsteady && info["snapshot_interval"] != 1 &&
            error("the field files in $fields_dir have no snapshot at every time step: not an unsteady primal")
        read_fields(fields_dir, problem; which=time_params(simcase).time_average ? :mean : :final)
    end
end

# The common part of solve_svms_primal and read_svms_primal: the SVMS case of the
# design on one part, `fields(problem, case) -> (uh, ph)` on SVMS's spaces, then
# those fields and, unsteady, the snapshot history, on VA's serial spaces.
function svms_primal_on_one_part(fields::Function, am::AirfoilModel, simcase::Airfoil, mode::Symbol;
                                 dir::AbstractString, warm_start::AbstractString)
    mode in (:steady, :unsteady) || throw(ArgumentError("mode must be :steady or :unsteady, got :$mode"))
    mode === :unsteady && !time_params(simcase).time_average &&
        throw(ArgumentError("the unsteady primal needs a time_window (TimeParameters) to average over"))
    MPI.Initialized() && MPI.Comm_size(MPI.COMM_WORLD) > 1 &&
        error("VMSAdjoint is serial until phase 5: run it on one process, not $(MPI.Comm_size(MPI.COMM_WORLD))")
    smodel = am.problem.model
    U, P = primal_trial_spaces(smodel, simcase)
    return with_mpi() do distribute
        parts = distribute(LinearIndices((1,)))
        dmodel = distribute_serial_model(parts, smodel)
        check_serial_cells(dmodel, smodel)
        case = svms_case(simcase, dmodel; dir, warm_start, snapshots=mode === :unsteady)
        problem = setup_case(case, distribute)
        uh_d, ph_d = fields(problem, case)
        uh, ph = serial_fe_function(uh_d, U), serial_fe_function(ph_d, P)
        fields_dir = export_params(case).fields_dir
        history = mode === :unsteady ? snapshot_history(fields_dir, problem, U, P, simcase; warm_start) : nothing
        (; uh, ph, fields_dir, history)
    end
end

"""
    check_fields_case(info, simcase, dir)

Error unless the field files in `dir`, whose `info.h5` attributes are `info`
(SVMS's `read_fields_info`), were written by a run of `simcase`: the same Reynolds
number, inflow, time steps, averaging window and stabilization. SVMS itself checks
only the partition.
"""
function check_fields_case(info::AbstractDict, simcase::Airfoil, dir::AbstractString)
    (; Re, u_in) = physical_params(simcase)
    (; t0, dt, tF, time_average, time_window) = time_params(simcase)
    expected = Any[("Re", Re), ("u_in", Float64.(u_in)), ("t0", t0), ("dt", dt), ("tF", tF),
                   ("has_mean", Int(time_average)), ("method", string(nameof(typeof(simcase.sprob.method))))]
    time_average && push!(expected, ("time_window", collect(Float64, time_window)))
    for (key, value) in expected
        haskey(info, key) || error("the field files in $dir have no attribute $key")
        same = value isa AbstractString || value isa Integer ? info[key] == value :
               isapprox(info[key], value; rtol=1e-12, atol=1e-12)
        same || error("the field files in $dir are of another case: $key = $(info[key]) there, $value in this case")
    end
    return nothing
end

"""
    snapshot_history(fields_dir, problem, U, P, simcase; warm_start) -> (; UH, PH)

The velocity and the pressure at every time step `t0:dt:tF` of the SVMS run whose
field files are in `fields_dir`, as free values of VA's serial spaces `U` and `P`:
the initial state (the free stream and a zero pressure, or the final fields of
`warm_start`), then SVMS's snapshots. Checks that the snapshots are at those times.
"""
function snapshot_history(fields_dir, problem, U, P, simcase::Airfoil; warm_start::AbstractString)
    (; t0, dt, tF) = time_params(simcase)
    series = FieldSeries(fields_dir, problem)
    times = t0 .+ dt .* (1:length(series))
    length(series) == length(t0+dt:dt:tF) && isapprox(series.times, times; rtol=0, atol=1e-9 * max(1.0, abs(tF))) ||
        error("the snapshots in $fields_dir are not at every time step from t0 + dt to tF")
    u0, p0 = if isempty(warm_start)
        interpolate(VectorValue(physical_params(simcase).u_in...), U), interpolate(0.0, P)
    else
        uw, pw = read_fields(warm_start, problem; which=:final, t=t0)
        serial_fe_function(uw, U), serial_fe_function(pw, P)
    end
    UH, PH = [copy(get_free_dof_values(u0))], [copy(get_free_dof_values(p0))]
    for k in eachindex(series.times)
        uk, pk = series[k]
        push!(UH, copy(get_free_dof_values(serial_fe_function(uk, U))))
        push!(PH, copy(get_free_dof_values(serial_fe_function(pk, P))))
    end
    return (; UH, PH)
end

"""
    solve_primal(am, simcase, mode; primal = :svms, dir, warm_start = nothing,
                 solverp = AdjointSolverParameters()) -> (; uh, ph, history, warm)

The primal of the design `am`, by the solver `primal`:
- `:svms`, the production primal (phase 4): [`solve_svms_primal`](@ref), steady or
  unsteady, with its output in the folder `dir`. `warm_start` is the field-file
  folder of the previous design (or `nothing`).
- `:picard`, VA's steady coupled primal, to verify gradients
  ([`solve_inc_primal`](@ref)); steady only. Its `.vtu` file is written to `dir`.
  `warm_start` is the previous `(uh, ph)` (or `nothing`).

`history` is the snapshot history the unsteady adjoint needs (`nothing` when
steady), and `warm` what warm-starts the next design's primal of the same solver:
pass it as its `warm_start`.
"""
function solve_primal(am::AirfoilModel, simcase::Airfoil, mode::Symbol; primal::Symbol=:svms, dir::AbstractString,
                      warm_start=nothing, solverp::AdjointSolverParameters=AdjointSolverParameters())
    if primal === :svms
        p = solve_svms_primal(am, simcase, mode; dir, warm_start=something(warm_start, ""))
        return (; p.uh, p.ph, p.history, warm=p.fields_dir)
    elseif primal === :picard
        mode === :steady || throw(ArgumentError(
            "VA's Picard primal is steady only; the unsteady primal is SVMS's (primal = :svms)"))
        uh0, ph0 = something(warm_start, (nothing, nothing))
        mkpath(dir)
        p = solve_inc_primal(am, simcase, joinpath(dir, "primal"), :steady; uh0, ph0, solverp)
        return (; p.uh, p.ph, history=nothing,
                warm=(copy(get_free_dof_values(p.uh)), copy(get_free_dof_values(p.ph))))
    else
        throw(ArgumentError("primal must be :svms or :picard, got :$primal"))
    end
end
