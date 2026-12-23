#############################################################################
# SVMS as the primal (phase 4; distributed since phase 5)
#############################################################################
#
# Per design, the distributed model of the design (the baseline mesh deformed
# to it, on VA's parts, one per MPI process) is given to SVMS (`GivenModel`).
# SVMS marches the flow and writes its per-rank field files; its fields come
# back on its own spaces of that model, which VA's adjoint uses as they are.
# The unsteady adjoint reads the snapshots from the files, one at a time
# (`PrimalHistory`).
#
# Always PartitionedArrays' MPI backend, never the debug one: it sleeps 0.2 s
# in every exchange on purpose (PartitionedArrays 0.3.5, debug_array.jl), five
# of them per SVMS right-hand side, which made a coarse 20-step run take 8
# minutes (2026-12-18).
#
# SVMS fixes the whole velocity on `limits` (`create_boundary_conditions` of an
# `Airfoil`); VA's adjoint and its steady verification primal do the same.
#############################################################################

"""
    svms_petsc_options() -> String

PETSc options of SVMS's velocity and pressure solves that work on VA's airfoil
meshes, for `SolverParameters(petsc_options = svms_petsc_options())`: GMRES
preconditioned by additive Schwarz (overlap 1), with an LU factorization of each
rank's block. On one process the block is the whole matrix, so each solve is
direct, in one iteration; on several, the LU factorizations stay local (no
parallel direct solver, owner 2026-12-19). SVMS's default options (GMRES with GAMG,
rtol 1e-10) do not converge on these meshes: every velocity solve stopped at
10 000 iterations on the coarse case of the tests (2026-12-18).

On several processes the result depends on the process count through rtol: CD
and CL of the coarse steady case (10 steps) differed from one process by 5.5e-7
on two and 1.0e-6 on four; rtol 1e-12 took that to 1.7e-7 on four, for 40 % more
time (2026-12-19), so rtol stays 1e-10.
"""
svms_petsc_options() =
    "-vel_ksp_type gmres -vel_ksp_rtol 1e-10 -vel_ksp_atol 0.0 -vel_pc_type asm -vel_pc_asm_overlap 1 " *
    "-vel_sub_pc_type lu " *
    "-pres_ksp_type gmres -pres_ksp_rtol 1e-10 -pres_ksp_atol 0.0 -pres_pc_type asm -pres_pc_asm_overlap 1 " *
    "-pres_sub_pc_type lu"

"""
    svms_case(simcase, dmodel; dir, warm_start = "", snapshots = false) -> Airfoil

The SVMS case of a design: `simcase` on the distributed model `dmodel`
(`GivenModel`, one part per MPI process), with every output of SVMS in the folder `dir`: the field files in
`dir/fields`, the logs, the `.vtu` files, the surface export and the checkpoints
in their own subfolders. The time, physical, turbulence, solver and initial
parameters and the stabilization are those of `simcase`: the primal is the one SVMS
would run for this case.

- `warm_start`: the field files of the previous design, on the same partition: the run
  starts from their final fields (`InitialParameters(fields = warm_start)`). Empty:
  it starts as the case's `InitialParameters` say (SVMS's default: at rest).
- `snapshots`: a snapshot of the fields at every time step from `t0` to `tF`, for
  the unsteady adjoint. In 3D they are stored in single precision (`Float32`), half
  the size (owner, 2026-12-22); in 2D, as the case's `snapshot_eltype` says. The
  final fields and the averages are always `Float64`.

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
    name_tags, fieldexport = airfoil_surface_export(sp.exportp, side_tags(dmodel))
    exportp = ExportParameters(sp.exportp;
        log_dir=joinpath(dir, "Log"), save_sim_dir=joinpath(dir, "vtu"), surface_dir=joinpath(dir, "surface"),
        checkpoint_dir=joinpath(dir, "checkpoint"), fields_dir=joinpath(dir, "fields"),
        snapshot_interval=snapshots ? 1 : 0, snapshot_window=snapshots ? (t0, tF) : nothing,
        snapshot_eltype=D == 3 ? Float32 : sp.exportp.snapshot_eltype,
        # export_field is not recomputed from name_tags by the keyword constructor
        name_tags, fieldexport, export_field=true, surface_format=:hdf5)
    initialp = isempty(warm_start) ? initial_params(simcase) : InitialParameters(fields=String(warm_start))
    meshp = MeshParameters(length(local_views(dmodel)), D, GivenModel(dmodel))
    simulationp = SimulationParameters(sp.timep, sp.physicalp, sp.turbulencep, sp.solverp, exportp, initialp)
    return Airfoil(meshp, simulationp, simcase.sprob)
end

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
    solve_svms_primal(am, simcase, mode; dir, warm_start = "") -> (; uh, ph, fields_dir, history)

The primal of the design `am`, solved by SVMS: `simcase` on the distributed model of
`am` (`GivenModel`, VA's parts), marched from `t0` to `tF`. Every output of SVMS is
in the folder `dir` (see [`svms_case`](@ref)); its field files, `fields_dir`, can
warm-start the next design (`warm_start`), whose mesh is this one deformed: the
same partition. Collective.

- `mode = :steady`: `uh`, `ph` are the time averages over `time_window` when the
  case has one, otherwise the fields at `tF`: the flow the steady adjoint is
  linearized about. `history` is `nothing`.
- `mode = :unsteady`: `uh`, `ph` are the time averages over `time_window`, and
  `history` the [`PrimalHistory`](@ref) of the run: the velocity and the pressure at
  every time step `t0:dt:tF`, read from SVMS's snapshot files when the unsteady
  adjoint asks for them (`solve_inc_adj`), never all in memory.

The fields are SVMS's own, on its spaces of the model of `am`: the adjoint, on the
same model, uses them as they are.

The run uses the PETSc session open around it (one per design, `with_petsc`); with
none, SVMS opens and finalizes its own.
"""
function solve_svms_primal(am::AirfoilModel, simcase::Airfoil, mode::Symbol; dir::AbstractString,
                           warm_start::AbstractString="")
    return svms_primal(am, simcase, mode; dir, warm_start) do problem, case
        _, _, fields = solve_case(problem, case)
        time_params(simcase).time_average ? (fields.uh_avg, fields.ph_avg) : (fields.uh, fields.ph)
    end
end

"""
    read_svms_primal(am, simcase, mode; dir, warm_start = "") -> (; uh, ph, fields_dir, history)

The primal of the design `am` that SVMS already solved, in an earlier job, with
`solve_svms_primal(am, simcase, mode; dir, warm_start)`: the same result, read from
SVMS's field files in `dir` instead of computed. The model of `am` must be the
mesh of that run (the separate-job mode recomputes it, `adjoint_job`), on the same
number of ranks, and `warm_start` the same folder, which must still exist for
`mode = :unsteady` (the history starts from its final fields). Collective.

The files must be of `simcase` (`check_fields_case`) and on the same partition
(SVMS's `read_fields`); the steady fields are the time averages when the case has a
`time_window` (`/mean`), otherwise the final fields (`/final`).
"""
function read_svms_primal(am::AirfoilModel, simcase::Airfoil, mode::Symbol; dir::AbstractString,
                          warm_start::AbstractString="")
    return svms_primal(am, simcase, mode; dir, warm_start) do problem, case
        fields_dir = export_params(case).fields_dir
        info = read_fields_info(fields_dir)
        check_fields_case(info, simcase, fields_dir)
        mode === :unsteady && info["snapshot_interval"] != 1 &&
            error("the field files in $fields_dir have no snapshot at every time step: not an unsteady primal")
        read_fields(fields_dir, problem; which=time_params(simcase).time_average ? :mean : :final)
    end
end

# The common part of solve_svms_primal and read_svms_primal: the SVMS case of the
# design on VA's parts, `fields(problem, case) -> (uh, ph)` on SVMS's spaces, and,
# unsteady, the snapshot history.
function svms_primal(fields::Function, am::AirfoilModel, simcase::Airfoil, mode::Symbol;
                     dir::AbstractString, warm_start::AbstractString)
    mode in (:steady, :unsteady) || throw(ArgumentError("mode must be :steady or :unsteady, got :$mode"))
    mode === :unsteady && !time_params(simcase).time_average &&
        throw(ArgumentError("the unsteady primal needs a time_window (TimeParameters) to average over"))
    model = am.problem.model
    parts = va_parts()
    case = svms_case(simcase, model; dir, warm_start, snapshots=mode === :unsteady)
    # SVMS's distribute(LinearIndices((nparts,))): VA's parts, those of the model
    # SVMS's own `solve` mutes the other ranks; VA calls setup_case and solve_case directly, so it does
    problem, (uh, ph) = quiet_off_main() do
        problem = setup_case(case, _ -> parts)
        problem, fields(problem, case)
    end
    fields_dir = export_params(case).fields_dir
    # `case`, not `simcase`: it writes the initial state under `dir`, as the run does
    history = mode === :unsteady ? PrimalHistory(fields_dir, problem, case; warm_start) : nothing
    return (; uh, ph, fields_dir, history)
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
    PrimalHistory(fields_dir, problem, simcase; warm_start = "")

The velocity and the pressure of an unsteady SVMS run at every time step
`t0:dt:tF`, for the unsteady adjoint: `h[j]` (collective) is `(uh, ph)` at
`t0 + (j - 1)·dt`, on SVMS's spaces of `problem`, read when asked for. `h[1]` is the
initial state: the one SVMS starts from, by the `InitialParameters` of `simcase`, or
the final fields of `warm_start`; `h[j]`, `j ≥ 2`, is SVMS's snapshot `j - 1` (`FieldSeries`), from its
per-rank files. `length(h)` time steps. Nothing is kept in memory but the initial
state: the adjoint reads a snapshot per step and drops it.

Checks that the snapshots are at every time step from `t0 + dt` to `tF`.
"""
struct PrimalHistory{S,U,P}
    series::S
    u0::U
    p0::P
end

function PrimalHistory(fields_dir::AbstractString, problem, simcase::Airfoil; warm_start::AbstractString="")
    (; t0, dt, tF) = time_params(simcase)
    series = FieldSeries(fields_dir, problem)
    times = t0 .+ dt .* (1:length(series))
    length(series) == length(t0+dt:dt:tF) && isapprox(series.times, times; rtol=0, atol=1e-9 * max(1.0, abs(tF))) ||
        error("the snapshots in $fields_dir are not at every time step from t0 + dt to tF")
    u0, p0 = if isempty(warm_start)
        # SVMS's own initial state, on the spaces at t0 (it takes them from the problem)
        problem.Utn, problem.Ptn = problem.U(t0), problem.P(t0)
        quiet_off_main(() -> create_initial_conditions(simcase, problem))
    else
        read_fields(warm_start, problem; which=:final, t=t0)
    end
    return PrimalHistory(series, u0, p0)
end

Base.length(h::PrimalHistory) = length(h.series) + 1
Base.firstindex(::PrimalHistory) = 1
Base.lastindex(h::PrimalHistory) = length(h)
Base.show(io::IO, h::PrimalHistory) = print(io, "PrimalHistory($(length(h)) time steps, snapshots in $(h.series.dir))")

function Base.getindex(h::PrimalHistory, j::Integer)
    1 <= j <= length(h) || throw(BoundsError(h, j))
    return j == 1 ? (h.u0, h.p0) : h.series[j-1]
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
        on_main(() -> mkpath(dir))
        p = solve_inc_primal(am, simcase, joinpath(dir, "primal"), :steady; uh0, ph0, solverp)
        return (; p.uh, p.ph, history=nothing,
                warm=(copy(get_free_dof_values(p.uh)), copy(get_free_dof_values(p.ph))))
    else
        throw(ArgumentError("primal must be :svms or :picard, got :$primal"))
    end
end
