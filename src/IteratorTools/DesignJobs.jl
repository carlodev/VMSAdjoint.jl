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
#       design.h5 (the deformation is recomputed, deterministically, and
#       checked), SVMS's fields read back (read_svms_primal), then the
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
#                 baseline_mesh_sha1 (SHA-1 of that file), mesh_sha1 (SHA-1 of
#                 the deformed node coordinates), warm_start (absolute path of
#                 the field files the primal started from, or ""),
#                 julia_version, version_<package>
#     /w                              the design parameters
#     /baseline_airfoil/xu yu xl yl   the airfoil of the baseline mesh (attribute name)
#     /airfoil/xu yu xl yl            the design's airfoil (attribute name)
#   <dir>/primal/                     SVMS's output, its field files in primal/fields
#   <dir>/model.vtu                   the design's mesh, for viewing
#   <dir>/adjoint...                  the adjoint's .vtu, written by the adjoint job
#   <dir>/summary.jld2                the design's summary, by the adjoint job (DesignSummary.jl)
#
# Serial until phase 5, which puts the writes of design.h5 on MAIN.
#############################################################################

const DESIGN_FILE = "design.h5"
const DESIGN_FORMAT_VERSION = 1

"SHA-1 of the file `path`, in hexadecimal."
file_sha1(path::AbstractString) = bytes2hex(open(sha1, path))

"""
    model_sha1(model) -> String

SHA-1 of the node coordinates of `model`, in hexadecimal: two meshes of one
topology (a baseline and its deformations) have the same hash only if every node is
at the same place, to the last bit. Any dimension.
"""
function model_sha1(model)
    x = collect(Gridap.Geometry.get_node_coordinates(Gridap.Geometry.get_grid(model)))
    return bytes2hex(sha1(collect(reinterpret(UInt8, x))))
end

function write_airfoil_points(g, ap::AirfoilPoints)
    g["xu"], g["yu"], g["xl"], g["yl"] = ap.xu, ap.yu, ap.xl, ap.yl
    HDF5.attributes(g)["name"] = ap.name
    return nothing
end

read_airfoil_points(g) =
    AirfoilPoints(read(g["xu"]), read(g["yu"]), read(g["xl"]), read(g["yl"]); name=read(HDF5.attributes(g)["name"]))

"""
    write_design_file(file; w, iter, primal_mode, baseline_mesh, baseline_airfoil, airfoil, mesh_sha1, warm_start)

Write the record of one design, `design.h5` (layout in `IteratorTools/DesignJobs.jl`),
through a temporary file renamed at the end: the file exists only once complete.
"""
function write_design_file(file::AbstractString; w::AbstractVector{<:Real}, iter::Integer, primal_mode::Symbol,
                           baseline_mesh::AbstractString, baseline_airfoil::AirfoilPoints, airfoil::AirfoilPoints,
                           mesh_sha1::AbstractString, warm_start::AbstractString)
    tmp = file * ".tmp"
    h5open(tmp, "w") do f
        a = HDF5.attributes(f)
        a["format_version"] = DESIGN_FORMAT_VERSION
        a["iter"] = Int(iter)
        a["primal_mode"] = String(primal_mode)
        a["baseline_mesh"] = abspath(baseline_mesh)
        a["baseline_mesh_sha1"] = file_sha1(baseline_mesh)
        a["mesh_sha1"] = String(mesh_sha1)
        a["warm_start"] = isempty(warm_start) ? "" : abspath(warm_start)
        for (name, version) in package_versions()
            a[name == "julia" ? "julia_version" : "version_$name"] = version
        end
        f["w"] = collect(Float64, w)
        write_airfoil_points(create_group(f, "baseline_airfoil"), baseline_airfoil)
        write_airfoil_points(create_group(f, "airfoil"), airfoil)
    end
    mv(tmp, file; force=true)
    return file
end

"""
    read_design_file(file) -> NamedTuple

The record of one design written by `primal_job` (`design.h5`): `w`, `iter`,
`primal_mode`, `baseline_mesh`, `baseline_mesh_sha1`, `mesh_sha1`, `warm_start`,
`baseline_airfoil` and `airfoil` (`AirfoilPoints`), and `versions`, the package
versions of the primal job.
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
           mesh_sha1=read(a["mesh_sha1"]), warm_start=read(a["warm_start"]),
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
# to it: what both jobs compute, from the same inputs.
function job_design_model(adjp::AdjointProblem, w, iter, baseline_mesh, baseline_airfoil)
    (; vbcase, solver) = adjp
    baseline = AirfoilModel(baseline_airfoil, baseline_mesh, vbcase)
    d = design_at(adjp, w, iter)
    am, _ = design_model(d, baseline, vbcase, solver; name="design_$iter", remesh=false)
    return am, d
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
designs. Needs `AdjSolver(primal = :svms)`. One PETSc session.
"""
function primal_job(adjp::AdjointProblem, w::AbstractVector{<:Real}, baseline_mesh::AbstractString;
                    dir::AbstractString, iter::Integer=1, baseline_airfoil::AirfoilPoints=airfoil_points(adjp.adesign),
                    warm_start::AbstractString="")
    check_separate_jobs(adjp)
    isfile(baseline_mesh) || throw(ArgumentError("no such mesh file: $baseline_mesh"))
    isempty(warm_start) || isdir(warm_start) || throw(ArgumentError("no such folder of field files: $warm_start"))
    (; vbcase, timesol, solver) = adjp
    mkpath(dir)
    design_file = joinpath(dir, DESIGN_FILE)
    rm(design_file; force=true)   # until this job ends, the folder holds no complete primal
    label = "design $iter (primal job)"
    return with_petsc(solver.solverp; stage=label) do
        am, _ = job_design_model(adjp, w, iter, baseline_mesh, baseline_airfoil)
        writevtk(am.problem.model, joinpath(dir, "model"))
        check_petsc_objects("the mesh of $label")
        primal = solve_svms_primal(am, vbcase, timesol[1]; dir=joinpath(dir, "primal"), warm_start)
        check_petsc_objects("the primal of $label")
        write_design_file(design_file; w, iter, primal_mode=timesol[1], baseline_mesh, baseline_airfoil,
                          airfoil=am.airfoil, mesh_sha1=model_sha1(am.problem.model), warm_start)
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
- the recomputed mesh differs from the primal's in any node (`model_sha1`): the
  fields would not belong to it;
- the field files are of another case (`check_fields_case`) or partition.

For an unsteady primal, the warm-start folder of the primal job must still exist.
One PETSc session.
"""
function adjoint_job(adjp::AdjointProblem, dir::AbstractString)
    check_separate_jobs(adjp)
    (; vbcase, timesol, solver) = adjp
    rec = read_design_file(joinpath(dir, DESIGN_FILE))
    rec.primal_mode === timesol[1] ||
        error("the primal job in $dir was $(rec.primal_mode), this problem's primal is $(timesol[1]) (timesol)")
    isfile(rec.baseline_mesh) || error("the baseline mesh of the primal job in $dir is gone: $(rec.baseline_mesh)")
    file_sha1(rec.baseline_mesh) == rec.baseline_mesh_sha1 ||
        error("the baseline mesh $(rec.baseline_mesh) changed since the primal job in $dir (another SHA-1)")
    rec.primal_mode === :unsteady && !isempty(rec.warm_start) && !isdir(rec.warm_start) &&
        error("the unsteady history starts from the warm start of the primal job, which is gone: $(rec.warm_start)")
    label = "design $(rec.iter) (adjoint job)"
    sol, d, Ju, Jt = with_petsc(solver.solverp; stage=label) do
        am, d = job_design_model(adjp, rec.w, rec.iter, rec.baseline_mesh, rec.baseline_airfoil)
        am.airfoil == rec.airfoil || error(
            "the design rebuilt from the w of $dir is not the primal job's: run the adjoint job with the problem " *
            "(design, regularization) of the primal job")
        model_sha1(am.problem.model) == rec.mesh_sha1 || error(
            "the mesh recomputed for $dir differs from the primal job's: the mesh motion did not reproduce it " *
            "(other package versions or machine? the primal job's: $(rec.versions))")
        check_petsc_objects("the mesh of $label")
        primal = read_svms_primal(am, vbcase, timesol[1]; dir=joinpath(dir, "primal"), warm_start=rec.warm_start)
        e = evaluate_design(am, d, adjp, primal; dir, label)
        AdjSolution(rec.iter, e.fval, e.CDCL, copy(rec.w), e.g, am, e.adj_bc, primal.uh, primal.ph, e.uhadj, e.phadj),
            d, e.Ju, e.Jt
    end
    save_design_summary(joinpath(dir, SUMMARY_FILE), adjp, d; surface_dir=joinpath(dir, "primal", "surface"),
                        iter=rec.iter, w=rec.w, fval=sol.fitnessval, sol.CDCL, Ju, Jt)
    return sol
end
