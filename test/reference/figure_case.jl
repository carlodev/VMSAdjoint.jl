# The acceptance test of VMSAdjoint (README.md): the CD and CL gradient of a
# NACA 0012 at AoA 2.5°, Re 1000, for 20 + 20 RBF control points, against the
# owner's reference figure. Setup of examples/EX_Sensitivity_MeshTypes_Robustness.jl;
# the gradient takes the figure's parameter (SingleBumpRBF: a single RBF bump
# moving the surface along the mesh y axis, δβ = ±φᵢ), given on its side tag and
# integrated per side like AirfoilTools' surface velocities (phase 3).
#
#   julia +1.12.6 --startup-file=no --project=. test/reference/figure_case.jl [steady] [unsteady] [--mesh=ag|va] [--out=DIR] [--update]
#
# With no mode it runs both. Each run is checked at two levels (check_figure):
# - the baseline: the stored run of the same mesh, which the code must
#   reproduce to round-off. A change that moves the gradient on purpose
#   rebaselines it with --update, and says why in README.md;
# - the reference (reference_csv), never rebaselined to make a run pass. Every
#   gradient component keeps its sign, and the gradient stays within
#   REFERENCE_TOL of it. Steady: the owner's figure (figure_steady.csv, VA's
#   mesh). Unsteady (owner, 2026-12-19): the steady baseline of the run's mesh
#   (figure_ag_steady.csv), with the same tolerances. The figure's unsteady
#   curve (figure_unsteady.csv) was made with the adjoint's former u_y-only
#   condition on `limits`, which kept the unsteady adjoint from relaxing
#   (README.md, Results); with the corrected condition the unsteady gradient is
#   within a few % of the steady one.
#
# Pkg.test() runs the steady mode on the AirfoilGmsh mesh (test/figure_test.jl);
# CI does too, on every push. At the end of every phase both modes are run here
# and the picture is looked at.
#
# Two stored meshes (Gmsh's unstructured meshes differ slightly from one
# generation to the next, INTEGRATION.md, phase 0 notes):
# - ag (default): figure_mesh_ag.msh, the mesh made with AirfoilGmsh
#   (README.md, "The AirfoilGmsh mesh"), with the side groups. Baseline
#   figure_ag_<mode>.csv. Delete the mesh to remesh, then rebaseline.
# - va: figure_mesh.msh, made by VA's own Gmsh code before AirfoilGmsh, the
#   mesh of the reference figure. It has the one airfoil group `airfoil`, no
#   sides, so the per-side gradient cannot run on it (phase 3): --mesh=va
#   stops with an error. VA can no longer make it: do not delete it. Its CSV,
#   figure_<mode>.csv, is the reference.
#
# Each run is written to DIR (default: a new temporary folder) as
# run_<mesh>_<mode>.csv, never over the stored CSVs; then plot_figure.jl draws
# DIR/figure_check.png: the reference, the baseline and this run. --update
# also writes the baseline and redraws figure.png. The drawing runs in the
# default environment: VMSAdjoint's has no Plots.

using VMSAdjoint
using AirfoilTools
using LinearAlgebra: norm
using Test
using SegregatedVMSSolver.ParametersDef

const FIGURE_DIR = @__DIR__
const FIGURE_MESH = Dict(:va => joinpath(FIGURE_DIR, "figure_mesh.msh"),
                         :ag => joinpath(FIGURE_DIR, "figure_mesh_ag.msh"))

# Steady: dt enters only the stabilization. Unsteady: the primal settles by
# t ≈ 10, so the window starts there; with tF = 19 the adjoint has had
# τ = tF - t ∈ [6, 9] over it. With the adjoint's full Dirichlet on `limits`
# (phase 4) and its zero start (2026-12-19) that is enough: on the steady flow
# frozen in time, the CD and CL gradients over that window are within 0.5 % and
# 1.4 % of the steady ones (1.9 % and 5.5 % with the former start).
# Until phase 3 (u_y only on limits) it was 28 % off and needed τ ≳ 20.
# README.md, "Time window of the unsteady run" and its phase 4 correction.
time_parameters(mode::Symbol) =
    mode === :unsteady ? TimeParameters(dt=0.05, tF=19.0, time_window=(10.0, 13.0)) :
    TimeParameters(dt=0.05, tF=10.0)

"""
    figure_mesh_options(ap) -> AirfoilMesh

VA's former unstructured mesh of the figure with AirfoilGmsh: triangles with a
boundary layer inside an unstructured far field, `H = Lback = 3`, at
`meshref = 1` (AirfoilGmsh's README, "The meshes of VMSAdjoint"). The figure's
boundary layer is 0.01 thick with a first cell of 1e-4 (growth 1.12): 24 nodes
give a first cell of 9.6e-5. The surface spacing is 0.005 beyond x = 0.07.
"""
function figure_mesh_options(ap::AirfoilPoints)
    h = 0.005
    surface_nodes(x, y) = (k = findall(≥(0.07), x); round(Int, sum(hypot.(diff(x[k]), diff(y[k]))) / h) + 1)
    return AirfoilMesh(DomainInfo(dimension=2, AoA=2.5, C=3.0, L=3.0, elements=:tri, hybrid=true),
        DomainMeshDivisions(airfoil_top=DomainDivision(surface_nodes(ap.xu, ap.yu), 1.0),
            airfoil_bottom=DomainDivision(surface_nodes(ap.xl, ap.yl), 1.0)),
        BoundaryLayer(H_levels=0.01, N_levels=24, G=1.12),
        HybridSizes(farfield=0.5, wake=0.03, wake_length=2.0, wake_width=0.3, curv_turn_deg=5.0))
end

function figure_case(mode::Symbol=:steady)
    # closing_tol = 0 keeps the blunt trailing edge of the file open: the mesh has an airfoil_base
    ap0 = AirfoilPoints(read_airfoil(joinpath(FIGURE_DIR, "..", "..", "examples", "n0012.csv"))...;
        closing_tol=0)
    control_px = collect(LinRange(0.05, 0.95, 20))
    rbfd = RBFDesign(RBFGeometry(ControlPoints(control_px, control_px),
            RBFFunctionLocalSupport(RBF_CP4, 0.15)), ap0)
    physicalp = PhysicalParameters(Re=1000, u_in=[1.0, 0.0])
    meshinfo = figure_mesh_options(ap0)
    case = Airfoil(MeshParameters((1, 1), 2, meshinfo),
        SimulationParameters(time_parameters(mode), physicalp,
            SolverParameters(θ=1.0, matrix_freq_update=4, petsc_options=svms_petsc_options()),
            ExportParameters(vtu_interval=0, printinitial=false, printmodel=false, name_tags=["airfoil"],
                fieldexport=[["uh", "ph"]]),
            InitialParameters(u0=[1.0, 0.0, 0.0])),   # the free stream, not at rest
        StabilizedProblem(VMS(2)))
    return (; rbfd, case, control_px)
end

"""
    figure_mesh(mesh, rbfd, case) -> path

The stored mesh `mesh` (`:va` or `:ag`). The AirfoilGmsh mesh is generated
first if it is missing; VA's own cannot be.
"""
function figure_mesh(mesh::Symbol, rbfd, case)
    file = FIGURE_MESH[mesh]
    isfile(file) && return file
    mesh === :ag || error("$file is missing: it was made by VA's own Gmsh code, which AirfoilGmsh replaced. " *
                          "Restore it from git, or use --mesh=ag")
    cp(mesh_airfoil(rbfd, airfoil_mesh(case); name="figure_ag"), file)
    return file
end

"""
    run_figure_case(mode, workdir; mesh = :ag) -> (; CD, CL, dCD, dCL)

Primal, adjoints for CD and CL (boundary values [-1, 0] and [0, -1]) and the
gradient per design parameter, all `mode` (`:steady` or `:unsteady`), on the
stored mesh `mesh`. The steady primal is VA's, run to its Picard tolerance; the
unsteady one is SVMS's (phase 4), averaged over the window, with every time step
kept for the adjoint.
"""
function run_figure_case(mode::Symbol, workdir; mesh::Symbol=:ag)
    mesh === :va && error("figure_mesh.msh has only the group `airfoil`, no side tags: the per-side gradient " *
                          "(phase 3) cannot run on it, and sides never come from coordinates. Run on the " *
                          "AirfoilGmsh mesh (--mesh=ag); figure_<mode>.csv stays the reference")
    (; rbfd, case) = figure_case(mode)
    cd(workdir) do
        am = AirfoilModel(rbfd, figure_mesh(mesh, rbfd, case), case)
        primal = mode === :steady ? solve_inc_primal(am, case, mode) :   # Picard to its tolerance
                 solve_svms_primal(am, case, mode; dir=joinpath(pwd(), "svms_primal"))
        (; uh, ph) = primal
        _, (CD, CL) = obj_fun(am, case, uh, ph, ThickPenalty(active=false), first)

        # the figure's parameter: a single bump along the mesh y axis, ±φᵢ on its side tag
        param = SingleBumpRBF(rbfd)
        gradient(bc) = if mode === :steady
            adjoint = solve_inc_adj(am, case, bc, mode, uh, ph)
            compute_gradient(am, param, case, uh, adjoint.ϕu)
        else
            # unsteady: the adjoint reads the primal history from SVMS's snapshots and
            # accumulates the gradient at each step of the window, which keeps the
            # primal-adjoint covariance that a product of time averages drops
            adjoint = solve_inc_adj(am, case, bc, mode, uh, ph; history=primal.history,
                                    sensitivity=shape_sensitivity(am, param, case))
            adjoint.gradient
        end
        (; CD, CL, dCD=gradient([-1.0, 0.0]), dCL=gradient([0.0, -1.0]))
    end
end

"The stored CSV of `mode` on `mesh`: the baseline, which for VA's mesh is the reference figure."
figure_csv(mode, mesh::Symbol) = joinpath(FIGURE_DIR, mesh === :va ? "figure_$mode.csv" : "figure_$(mesh)_$mode.csv")

"The CSV of a run of `mode` on `mesh`, written to `dir`."
run_csv(dir, mode, mesh::Symbol) = joinpath(dir, "run_$(mesh)_$mode.csv")

function write_figure_csv(file, mode, res, control_px)
    open(file, "w") do io
        println(io, "# $mode primal and adjoint: CD = $(res.CD), CL = $(res.CL)")
        println(io, "i,side,x,dCD,dCL")
        for i in eachindex(res.dCD)
            side, x = i <= 20 ? ("upper", control_px[i]) : ("lower", control_px[i-20])
            println(io, join((i, side, x, repr(res.dCD[i]), repr(res.dCL[i])), ","))
        end
    end
end

"`(; CD, CL, dCD, dCL)` from a CSV written by `write_figure_csv`."
function read_figure_csv(file)
    lines = readlines(file)
    CD, CL = parse.(Float64, match(r"CD = (\S+), CL = (\S+)$", lines[1]).captures)
    rows = split.(lines[3:end], ",")
    return (; CD, CL, dCD=parse.(Float64, getindex.(rows, 4)), dCL=parse.(Float64, getindex.(rows, 5)))
end

# Same mesh, same code: the run reproduces its baseline. Runs from the stored
# mesh are deterministic (two on one machine agree bit for bit, 2026-12-17);
# 1e-5 leaves room for another machine's round-off. Any change to the method
# moves the gradient far more.
const BASELINE_RTOL = 1e-5

# Against the reference (reference_csv). Measured on the AirfoilGmsh mesh,
# 2026-12-18 (phase 4): steady against the figure, CD and CL within 0.8 %,
# gradient 2.49 % (CD) and 8.66 % (CL) in relative L2, no sign change;
# unsteady against the steady baseline, CD +0.3 %, CL +1.6 %, gradient 1.9 %
# and 5.5 %; 0.58 % and 1.44 % since the zero terminal condition (2026-12-19,
# CD and CL unchanged). The limits leave room for the meshes' noise
# (README.md) and the changes the phases make to the method.
const REFERENCE_TOL = (coefficients=0.02, gradient=0.10)

"""
    reference_csv(mode, mesh) -> String

The reference of a run of `mode` on `mesh`: the owner's steady figure for the
steady mode; the steady baseline of `mesh` for the unsteady mode (owner,
2026-12-19; see the header of this file).
"""
reference_csv(mode::Symbol, mesh::Symbol) = mode === :steady ? figure_csv(:steady, :va) : figure_csv(:steady, mesh)
# Signs are checked where the reference is above this fraction of its largest
# component (the smallest is 1 % of it, for CL)
const SIGN_FLOOR = 0.05

relative_l2(a, b) = norm(a - b) / norm(b)

"""
    check_figure(res, mode; mesh = :ag, baseline = true)

The tests of a run `res` of `mode` on `mesh`: against the stored baseline of
the mesh (skipped with `baseline = false`, when rebaselining), and against its
reference (`reference_csv`).
"""
function check_figure(res, mode::Symbol; mesh::Symbol=:ag, baseline::Bool=true)
    ref_file = reference_csv(mode, mesh)
    ref = read_figure_csv(ref_file)
    pct(a, b) = round(100relative_l2(a, b), digits=2)
    @info "figure, $mode, $mesh mesh: CD = $(round(res.CD, sigdigits=6)), CL = $(round(res.CL, sigdigits=6)); " *
          "gradient vs reference ($(basename(ref_file))) $(pct(res.dCD, ref.dCD)) % (CD), $(pct(res.dCL, ref.dCL)) % (CL)"
    @testset "figure, $mode, $mesh mesh" begin
        if baseline
            @testset "baseline ($(basename(figure_csv(mode, mesh))))" begin
                base = read_figure_csv(figure_csv(mode, mesh))
                @test res.CD ≈ base.CD rtol = BASELINE_RTOL
                @test res.CL ≈ base.CL rtol = BASELINE_RTOL
                @test res.dCD ≈ base.dCD rtol = BASELINE_RTOL
                @test res.dCL ≈ base.dCL rtol = BASELINE_RTOL
            end
        end
        @testset "reference ($(basename(ref_file)))" begin
            @test res.CD ≈ ref.CD rtol = REFERENCE_TOL.coefficients
            @test res.CL ≈ ref.CL rtol = REFERENCE_TOL.coefficients
            for (g, gref) in ((res.dCD, ref.dCD), (res.dCL, ref.dCL))
                k = findall(abs.(gref) .≥ SIGN_FLOOR * maximum(abs, gref))
                @test k[sign.(g[k]) .!= sign.(gref[k])] == Int[]   # the parameters whose sign changed
                @test relative_l2(g, gref) ≤ REFERENCE_TOL.gradient
            end
        end
    end
end

"""
    plot_figure(args...)

Run plot_figure.jl with `args` in a separate process on the default
environment (it has Plots): no argument draws figure.png from the stored
CSVs, `--check=DIR` draws DIR/figure_check.png.
"""
function plot_figure(args::AbstractString...)
    script = joinpath(FIGURE_DIR, "plot_figure.jl")
    # julia_cmd() carries no --project: the child process uses the default environment
    success(run(ignorestatus(`$(Base.julia_cmd()) --startup-file=no $script $args`))) ||
        @warn "Not drawn; the CSVs are written. Draw it with: julia --startup-file=no $script $(join(args, ' '))"
end

"The value of the command-line option `--name=value`, or `default`."
cli_option(name, default) = (a = filter(startswith("--$name="), ARGS); isempty(a) ? default : split(last(a), "="; limit=2)[2])

if abspath(PROGRAM_FILE) == @__FILE__
    mesh = Symbol(cli_option("mesh", "ag"))
    mesh in keys(FIGURE_MESH) || error("--mesh is ag or va, got $mesh")
    update = "--update" in ARGS
    mesh === :va && error("figure_mesh.msh has no side tags: the per-side gradient cannot run on it (phase 3); " *
                          "run on the AirfoilGmsh mesh, --mesh=ag")
    out = mkpath(cli_option("out", mktempdir(; cleanup=false)))
    modes = Symbol.(filter(!startswith("--"), ARGS))
    isempty(modes) && (modes = [:steady, :unsteady])
    (; control_px) = figure_case()
    results = Dict{Symbol,Any}()
    for m in modes
        results[m] = run_figure_case(m, mktempdir(); mesh)
        write_figure_csv(run_csv(out, m, mesh), m, results[m], control_px)   # written as soon as the mode is done
        flush(stdout)
    end
    plot_figure("--check=$out")
    println("Run CSVs and figure_check.png in $out")
    @testset "acceptance test" begin
        for m in modes
            check_figure(results[m], m; mesh, baseline=!update)
        end
    end
    if update   # reached only when the reference tests pass
        foreach(m -> write_figure_csv(figure_csv(m, mesh), m, results[m], control_px), modes)
        plot_figure()
    end
end
