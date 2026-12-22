#############################################################################
# The separate-job mode: SVMS's primal and VA's adjoint as two jobs
#############################################################################
#
# One design, in two runs that share only files:
#
#   primal_job(adjp, w, baseline_mesh; dir)    the design's mesh (the baseline
#       mesh deformed to the design of w), SVMS's primal into dir/primal, and
#       last dir/design.h5: the record the adjoint job rebuilds the design from.
#   adjoint_job(adjp, dir)                     the design rebuilt from
#       design.h5 (the deformation is recomputed, and checked against the
#       primal job's within a tolerance), SVMS's fields read back (read_svms_primal), then the
#       objective, the adjoint and the gradient of the optimization
#       (evaluate_design).
#
# Both jobs take the same AdjointProblem (the same case script); design.h5
# holds what changes per design. Each job is one PETSc session, as a design of
# the optimization is.
#
#   <dir>/design.h5    written by MAIN, last: a folder with design.h5 holds a
#                      complete primal. Plain values only.
#     attributes  format_version, iter, primal_mode ("steady" or "unsteady"),
#                 baseline_mesh (absolute path of the .msh the design deforms),
#                 baseline_mesh_sha1 (SHA-1 of that file), nparts (the number
#                 of ranks of the primal), warm_start (absolute path of
#                 the field files the primal started from, or ""),
#                 julia_version, version_<package>
#     /w                              the design parameters
#     /mesh_fingerprint               the fingerprint of the mesh motion from the
#                                     baseline to the design (mesh_fingerprint)
#     /baseline_airfoil/xu yu xl yl   the airfoil of the baseline mesh (attribute name)
#     /airfoil/xu yu xl yl            the design's airfoil (attribute name)
#   <dir>/primal/                     SVMS's output, its field files in primal/fields
#   <dir>/model/                      the design's mesh, for viewing
#   <dir>/adjoint/                    the adjoint's .vtu, written by the adjoint job
#   <dir>/summary.jld2                the design's summary, by the adjoint job (DesignSummary.jl)
#
# Both jobs are collective; MAIN reads and writes design.h5 and hashes the
# files, and its values are broadcast. The adjoint job runs on as many ranks as
# the primal job: SVMS's field files are per rank.
#
# Format 2 (phase 5): mesh_sha1 hashes the distributed model, and nparts is
# recorded. Format 3 (phase 5, owner 2026-12-19): mesh_fingerprint replaces
# mesh_sha1. The mesh motion's GAMG is not bitwise reproducible on several
# processes, so the two jobs' meshes are compared within a tolerance instead
# of to the last bit.
#############################################################################

const DESIGN_FILE = "design.h5"
const DESIGN_FORMAT_VERSION = 3

"SHA-1 of the file `path`, in hexadecimal."
file_sha1(path::AbstractString) = bytes2hex(open(sha1, path))

"Number of weighted sums in a mesh fingerprint (`mesh_fingerprint`)."
const MESH_FINGERPRINT_SUMS = 8

"""
Tolerance of `fingerprints_match`, relative to the fingerprint's scale. Measured on
the coarse case of the tests (2026-12-19): the mesh motion recomputed on one process
differs by 0, computed on two and four processes from one process's by 1.7e-12 and
6.0e-12; another design (one weight changed by 1e-6) by 5.0e-5.
"""
const MESH_FINGERPRINT_RTOL = 1e-8

"""
    fingerprint_weight(g, j, i, k) -> Float64

A weight in [-1, 1) fixed by its integer arguments (SplitMix64 of their mix): the
same on every rank, run and machine, with no random state.
"""
function fingerprint_weight(g::Integer, j::Integer, i::Integer, k::Integer)
    z = UInt64(g) + 0x9e3779b97f4a7c15 * (UInt64(j) + 0x100 * (UInt64(i) + 0x10 * UInt64(k)))
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    z = z ⊻ (z >> 31)
    return Float64(z >> 11) * 2.0^-52 - 1.0
end

"""
    mesh_fingerprint(model0, model1) -> Vector{Float64}

Collective. A fingerprint of the mesh motion from the distributed `model0` to
`model1`, a deformation of it (the same cells on the same parts), the same on every
rank: `[s; p_1, …, p_8]`, where, over every component d of every node displacement
of every cell (each cell counted once, by its owner),

    s = Σ |d|,   p_k = Σ r_k d,

with weights r_k in [-1, 1) fixed by the global cell id, the node and the component
([`fingerprint_weight`](@ref)). Independent of the partition but for the order of
the sums. Two mesh motions agree within a tolerance when their fingerprints do
([`fingerprints_match`](@ref)): one recomputed with other round-off (another GAMG
setup, another number of ranks) does, another deformation does not. Zero when
`model1` is `model0`. Any dimension.
"""
function mesh_fingerprint(model0::DistributedDiscreteModel, model1::DistributedDiscreteModel)
    K = MESH_FINGERPRINT_SUMS
    f = getany(map(local_views(model0), local_views(model1), partition(get_cell_gids(model1))) do m0, m1, ids
        X0 = Gridap.Geometry.get_cell_coordinates(Gridap.Geometry.get_grid(m0))
        X1 = Gridap.Geometry.get_cell_coordinates(Gridap.Geometry.get_grid(m1))
        gids = local_to_global(ids)
        sums = zeros(K + 1)
        for c in own_to_local(ids)
            x0, x1 = collect(X0[c]), collect(X1[c])
            length(x0) == length(x1) || error("mesh_fingerprint: model1 is not a deformation of model0 (cell $(gids[c]))")
            for j in eachindex(x1), i in 1:length(x1[j])
                d = x1[j][i] - x0[j][i]
                sums[1] += abs(d)
                for k in 1:K
                    sums[k+1] += fingerprint_weight(gids[c], j, i, k) * d
                end
            end
        end
        sums
    end)
    return global_sum(f)
end

"""
    fingerprints_match(a, b; rtol = MESH_FINGERPRINT_RTOL) -> Bool

Whether two mesh fingerprints ([`mesh_fingerprint`](@ref)) agree: every entry within
`rtol` times the larger of their scales `s` (the first entry). Two zero fingerprints
(no motion) match; a zero and a nonzero one do not.
"""
function fingerprints_match(a::AbstractVector, b::AbstractVector; rtol::Real=MESH_FINGERPRINT_RTOL)
    length(a) == length(b) || return false
    scale = max(abs(a[1]), abs(b[1]))
    return all(abs(x - y) <= rtol * scale for (x, y) in zip(a, b))
end

function write_airfoil_points(g, ap::AirfoilPoints)
    g["xu"], g["yu"], g["xl"], g["yl"] = ap.xu, ap.yu, ap.xl, ap.yl
    HDF5.attributes(g)["name"] = ap.name
    return nothing
end

read_airfoil_points(g) =
    AirfoilPoints(read(g["xu"]), read(g["yu"]), read(g["xl"]), read(g["yl"]); name=read(HDF5.attributes(g)["name"]))

"""
    write_design_file(file; w, iter, primal_mode, baseline_mesh, baseline_airfoil, airfoil, mesh_fingerprint,
                      nparts, warm_start)

On MAIN only. Write the record of one design, `design.h5` (layout in
`IteratorTools/DesignJobs.jl`), through a temporary file renamed at the end: the
file exists only once complete.
"""
function write_design_file(file::AbstractString; w::AbstractVector{<:Real}, iter::Integer, primal_mode::Symbol,
                           baseline_mesh::AbstractString, baseline_airfoil::AirfoilPoints, airfoil::AirfoilPoints,
                           mesh_fingerprint::AbstractVector{<:Real}, nparts::Integer, warm_start::AbstractString)
    tmp = file * ".tmp"
    h5open(tmp, "w") do f
        a = HDF5.attributes(f)
        a["format_version"] = DESIGN_FORMAT_VERSION
        a["iter"] = Int(iter)
        a["primal_mode"] = String(primal_mode)
        a["baseline_mesh"] = abspath(baseline_mesh)
        a["baseline_mesh_sha1"] = file_sha1(baseline_mesh)
        a["nparts"] = Int(nparts)
        a["warm_start"] = isempty(warm_start) ? "" : abspath(warm_start)
        for (name, version) in package_versions()
            a[name == "julia" ? "julia_version" : "version_$name"] = version
        end
        f["w"] = collect(Float64, w)
        f["mesh_fingerprint"] = collect(Float64, mesh_fingerprint)
        write_airfoil_points(create_group(f, "baseline_airfoil"), baseline_airfoil)
        write_airfoil_points(create_group(f, "airfoil"), airfoil)
    end
    mv(tmp, file; force=true)
    return file
end

"""
    read_design_file(file) -> NamedTuple

The record of one design written by `primal_job` (`design.h5`): `w`, `iter`,
`primal_mode`, `baseline_mesh`, `baseline_mesh_sha1`, `mesh_fingerprint`, `nparts`,
`warm_start`, `baseline_airfoil` and `airfoil` (`AirfoilPoints`), and `versions`,
the package versions of the primal job. Reads the file where it is called: the jobs
call it on MAIN.
"""
function read_design_file(file::AbstractString)
    isfile(file) || error("no $DESIGN_FILE in $(dirname(file)): not the folder of a primal job, or a job that did not end")
    return h5open(file, "r") do f
        a = HDF5.attributes(f)
        version = read(a["format_version"])
        version == DESIGN_FORMAT_VERSION ||
            error("$file has format version $version; this VMSAdjoint reads version $DESIGN_FORMAT_VERSION")
        versions = Dict(k => read(a[k]) for k in keys(a) if startswith(k, "version_") || k == "julia_version")
        (; w=read(f["w"]), iter=Int(read(a["iter"])), primal_mode=Symbol(read(a["primal_mode"])),
           baseline_mesh=read(a["baseline_mesh"]), baseline_mesh_sha1=read(a["baseline_mesh_sha1"]),
           mesh_fingerprint=read(f["mesh_fingerprint"]), nparts=Int(read(a["nparts"])), warm_start=read(a["warm_start"]),
           baseline_airfoil=read_airfoil_points(f["baseline_airfoil"]), airfoil=read_airfoil_points(f["airfoil"]),
           versions)
    end
end

function check_separate_jobs(adjp::AdjointProblem)
    adjp.solver.primal === :svms || throw(ArgumentError(
        "the separate-job mode needs SVMS's primal (AdjSolver(primal = :svms)): VA's Picard primal writes no field files"))
    return nothing
end

# The design of the weights w at iteration iter, on the baseline mesh deformed
# to it, and the fingerprint of that mesh motion: what both jobs compute, from
# the same inputs.
function job_design_model(adjp::AdjointProblem, w, iter, baseline_mesh, baseline_airfoil)
    (; vbcase, solver) = adjp
    baseline = AirfoilModel(baseline_airfoil, baseline_mesh, vbcase)
    d = design_at(adjp, w, iter)
    am, _ = design_model(d, baseline, vbcase, solver; name="design_$iter", remesh=false)
    return am, d, mesh_fingerprint(baseline.problem.model, am.problem.model)
end

"""
    primal_job(adjp, w, baseline_mesh; dir, iter = 1, baseline_airfoil = airfoil_points(adjp.adesign),
               warm_start = "") -> (; design_file, fields_dir)

The first job of a design in the separate-job mode: the design of the weights `w` at
iteration `iter` (`design_at`), on the mesh `baseline_mesh` (a `.msh` file of
`baseline_airfoil`) deformed to it, and its primal, solved by SVMS
(`solve_svms_primal`, mode `adjp.timesol[1]`) into `dir/primal`, warm-started from
the field files `warm_start` when given. Then `dir/design.h5`, the record from which
[`adjoint_job`](@ref) rebuilds the design: written last, so a folder with it holds a
complete primal.

The design is not remeshed: if the baseline mesh does not deform to it
(`MeshQualityError`), mesh the design and use that `.msh` as the baseline of the next
designs. Needs `AdjSolver(primal = :svms)`. One PETSc session. Collective; MAIN
writes `design.h5`.
"""
function primal_job(adjp::AdjointProblem, w::AbstractVector{<:Real}, baseline_mesh::AbstractString;
                    dir::AbstractString, iter::Integer=1, baseline_airfoil::AirfoilPoints=airfoil_points(adjp.adesign),
                    warm_start::AbstractString="")
    check_separate_jobs(adjp)
    (; vbcase, timesol, solver) = adjp
    design_file = joinpath(dir, DESIGN_FILE)
    on_main() do
        isfile(baseline_mesh) || throw(ArgumentError("no such mesh file: $baseline_mesh"))
        isempty(warm_start) || isdir(warm_start) || throw(ArgumentError("no such folder of field files: $warm_start"))
        mkpath(joinpath(dir, "model"))
        rm(design_file; force=true)   # until this job ends, the folder holds no complete primal
    end
    label = "design $iter (primal job)"
    return with_petsc(solver.solverp; stage=label) do
        am, _, mesh_fingerprint = job_design_model(adjp, w, iter, baseline_mesh, baseline_airfoil)
        writevtk(am.problem.model, joinpath(dir, "model", "model"))
        check_petsc_objects("the mesh of $label")
        primal = solve_svms_primal(am, vbcase, timesol[1]; dir=joinpath(dir, "primal"), warm_start)
        check_petsc_objects("the primal of $label")
        on_main(() -> write_design_file(design_file; w, iter, primal_mode=timesol[1], baseline_mesh, baseline_airfoil,
                                        airfoil=am.airfoil, mesh_fingerprint, nparts=num_ranks(), warm_start))
        (; design_file, primal.fields_dir)
    end
end

"""
    adjoint_job(adjp, dir) -> AdjSolution

The second job of a design in the separate-job mode, after [`primal_job`](@ref) in
`dir`: the design rebuilt from `dir/design.h5`, its mesh recomputed from the baseline
mesh, SVMS's primal read from `dir/primal` (`read_svms_primal`), then the objective,
the adjoint (`adjp.timesol[2]`, written to `dir/adjoint`) and the gradient, as in the
optimization (`evaluate_design`), and the design's summary, `dir/summary.jld2`
([`load_design`](@ref)). Returns the design's [`AdjSolution`](@ref), as one
iteration of the optimization makes.

`adjp` must be the problem of the primal job. Errors, before any solve, if:
- the primal job did not end (no `design.h5`) or was of another primal mode;
- the baseline mesh file changed (its SHA-1);
- the design rebuilt from `w` has another airfoil (another design, bounds or
  regularization in `adjp`);
- the recomputed mesh motion differs from the primal job's beyond round-off
  (`mesh_fingerprint`, `fingerprints_match`): the fields would not belong to it;
- the field files are of another case (`check_fields_case`) or partition.

For an unsteady primal, the warm-start folder of the primal job must still exist.
One PETSc session. Collective, on as many ranks as the primal job; MAIN reads
`design.h5`, checks the files and writes the summary.
"""
function adjoint_job(adjp::AdjointProblem, dir::AbstractString)
    check_separate_jobs(adjp)
    (; vbcase, timesol, solver) = adjp
    rec = on_main() do
        r = read_design_file(joinpath(dir, DESIGN_FILE))
        r.primal_mode === timesol[1] ||
            error("the primal job in $dir was $(r.primal_mode), this problem's primal is $(timesol[1]) (timesol)")
        r.nparts == num_ranks() || error("the primal job in $dir ran on $(r.nparts) ranks, this job on " *
                                           "$(num_ranks()): SVMS's field files are per rank")
        isfile(r.baseline_mesh) || error("the baseline mesh of the primal job in $dir is gone: $(r.baseline_mesh)")
        file_sha1(r.baseline_mesh) == r.baseline_mesh_sha1 ||
            error("the baseline mesh $(r.baseline_mesh) changed since the primal job in $dir (another SHA-1)")
        r.primal_mode === :unsteady && !isempty(r.warm_start) && !isdir(r.warm_start) &&
            error("the unsteady history starts from the warm start of the primal job, which is gone: $(r.warm_start)")
        r
    end
    label = "design $(rec.iter) (adjoint job)"
    sol, d, Ju, Jt = with_petsc(solver.solverp; stage=label) do
        am, d, fingerprint = job_design_model(adjp, rec.w, rec.iter, rec.baseline_mesh, rec.baseline_airfoil)
        am.airfoil == rec.airfoil || error(
            "the design rebuilt from the w of $dir is not the primal job's: run the adjoint job with the problem " *
            "(design, regularization) of the primal job")
        # decided on MAIN: an error on some ranks only would hang the others
        bcast_main(fingerprints_match(fingerprint, rec.mesh_fingerprint)) || error(
            "the mesh recomputed for $dir differs from the primal job's beyond round-off (mesh fingerprints " *
            "$(fingerprint) and $(rec.mesh_fingerprint)): the mesh motion did not reproduce it (other package " *
            "versions, solver options or machine? the primal job's: $(rec.versions))")
        check_petsc_objects("the mesh of $label")
        primal = read_svms_primal(am, vbcase, timesol[1]; dir=joinpath(dir, "primal"), warm_start=rec.warm_start)
        e = evaluate_design(am, d, adjp, primal; dir, label)
        AdjSolution(rec.iter, e.fval, e.CDCL, copy(rec.w), e.g, am, e.adj_bc, primal.uh, primal.ph, e.uhadj, e.phadj),
            d, e.Ju, e.Jt
    end
    on_main(() -> save_design_summary(joinpath(dir, SUMMARY_FILE), adjp, d; surface_dir=joinpath(dir, "primal", "surface"),
                                      iter=rec.iter, w=rec.w, fval=sol.fitnessval, sol.CDCL, Ju, Jt))
    return sol
end
