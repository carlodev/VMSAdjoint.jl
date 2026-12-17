# Integration plan: SegregatedVMSSolver · VMSAdjoint · AirfoilGmsh · AirfoilTools

Paths are relative to `~/.julia/dev/`. Abbreviations: **SVMS** = SegregatedVMSSolver.jl (branch `profiling`, unreleased 4.0), **VA** = VMSAdjoint (branch `parallel`), **AG** = AGmsh (module AirfoilGmsh, branch `refactor-v0.2`), **AT** = AirfoilTools (`master`).

## Context

These four packages grew separately. As a result:
- the same geometry and meshing code is written two or three times;
- VA runs only in serial, solves its own primal, and keeps every snapshot in RAM;
- **VA no longer loads against the local SVMS.** SVMS removed `@sunpack` (VA uses it about 20 times) and replaced `params::Dict` with `FEProblem` in `segregated_equations` and `compute_stab_coeff`.

The goal is an MPI pipeline:
1. AG meshes the baseline.
2. AT parametrizes the shape.
3. SVMS solves the primal and writes per-rank results.
4. VA runs a coupled adjoint, the shape gradient and the optimization loop, in parallel.

This document gives each repo a work list to finish before integration, so each package can be rewritten on its own.

## Decisions taken
- **Package roles (revised 2026-12-10).** **AG depends on AT, never the other way round.**
  - AT becomes the light geometry core (LinearAlgebra and Downloads, both standard libraries). It holds the airfoil points, coordinate I/O, NACA, LE/TE detection, CST, Hicks-Henne, RBF and the design interface; `AirfoilCore` stays an AT submodule.
  - AG keeps only meshing and BL sizing, and meshes directly from an AT `AirfoilPoints` or design.
  - Cost: AT must be registered before AG can be published (until then, use `[sources]` paths).
  - AT must never depend on AG: Gmsh brings a large binary, and AT runs on every rank inside VA's design layer.
- **Upper/lower sides are topological, not geometric.** There is one definition of the LE split: the LE point of AT's `AirfoilPoints`.
  - AG emits `airfoil_top`, `airfoil_bottom` and `airfoil_base` (blunt TE) in addition to the union `airfoil`.
  - Gridap carries these tags, and mesh motion keeps them.
  - Nothing classifies sides from coordinates or normals (§4b).
- **Cp/Cf are computed only in SVMS.** VA stops computing them.
- **Primal.** SVMS is the production primal. VA keeps only its steady coupled primal, to verify gradients. Its unsteady primal is deleted.
- **Adjoint.** A steady adjoint on the mean flow, **and** the windowed unsteady adjoint. So SVMS must also write a series of primal snapshots per rank.
- **Mesh update.** Deform the baseline mesh in parallel, and remesh only when the quality check fails. This keeps the same topology, so the same METIS partition, so the previous design's per-rank files can warm-start the next primal.
- **Julia version (decided 2026-12-10).** All four packages target **Julia 1.12.6**, the version on the cluster (`module load julia/1.12.6`, SVMS `README.md:75`).
  - `[compat]`: `julia = "1.12"`.
  - CI on 1.12.6 (Ubuntu, plus Windows where the package supports it); local development and Manifests on 1.12.6.

## Target architecture

```
AirfoilTools (LinearAlgebra, Downloads)          the geometry core
  AirfoilPoints (LE split), read/write/dat/url, naca4, LE/TE features,
  CST, Hicks-Henne, RBF, design interface v2, thickness/frames
        │
        ▼
AirfoilGmsh (Gmsh + AirfoilTools)                meshing only
  AirfoilPoints/design → .geo/.msh, groups airfoil + airfoil_top/_bottom/_base, BL sizing
        │
        │        SegregatedVMSSolver (Gridap/GridapDistributed/PETSc/HDF5)
        │          primal; model-from-object; per-rank HDF5 fields; Cp/Cf per side tag
        ▼                 │
VMSAdjoint: distributed mesh motion, coupled adjoint (steady + windowed),
            per-side surface gradient, NLopt driver, rank-aware I/O
```

## Duplicates: what goes where

| Duplicate | Copies today | Keep | Action |
|---|---|---|---|
| `AirfoilPoints` (two unrelated types) | AG `AirfoilUtils.jl:14` (Selig matrix with LE/TE indices), AT `AirfoilCore.jl:28` (upper/lower vectors) | **AT**, made parametric `{T}` and extended with what AG needs: LE index, blunt-TE base, `selig(ap)` | AG deletes its type and `AirfoilParams` and uses AT's |
| CST kernels and fit | AG `CST.jl` (binomial basis, exact least squares, AD-generic) and AT `AirfoilCST` (copy of the old AG code: factorial overflow at ≥22 weights, BBO fit, dz bug) | **AG's code, moved into AT** | AG deletes `CST.jl`; AT replaces its kernels and fit with it |
| Coordinate I/O, NACA, LE/TE features | AG `AirfoilIO.jl` (`read_airfoil`, `write_airfoil_csv`, `dat_to_csv`, `from_url_to_csv`, `naca4`) and `AirfoilUtils.jl` (`findLE`/`findTE`, `is_sharp`, chord, name); AT `get_airfoil_coordinates` (CSV/DataFrames), `NACA00`, `CST_NACA0012` | **AG's code, moved into AT** | AG deletes both files. AT deletes its CSV/DataFrames reader and the NACA tables. |
| Upper/lower split | SVMS `airfoil_surface` (normals by default, `is_above` cubic in `:threshold`); VA `get_nodes_idx` (`n_y ≷ ±0.1`) and `airfoil_surface_displacement` (nearest baseline surface) | **mesh tags from AG** (§4b) | All geometric rules are removed from the new pipeline; SVMS keeps `:normal` only for meshes without side tags |
| Gmsh meshing | VA `GmshInterfaceUnified/GmshStructured/GmshUnstructured.jl` (hard-coded TE (1,0), unit chord, magic entity IDs, `with_gmsh` that kills other sessions) | **AG** (`create_geofile` + `create_msh`) | Delete the three VA files, plus `MeshSize` and `AirfoilMesh{S}` |
| AoA rotation | VA `rotate_points`, AG `rot_x/rot_y` (inside the `.geo`) | AT (`rotate`, design↔mesh frame) for Julia-side use | AG keeps its `.geo` expressions |
| Curvature and BL fields | VA `set_curvature_sizing!` and BL field, AG `HybridMesh.jl` | AG | |
| Wall forces | VA `compute_airfoil_forces` (`ObjectiveFunctions.jl:12`), SVMS `wall_force` (`SurfaceExport.jl`, same formula) | **SVMS** (export it) | VA calls SVMS |
| Cp/Cf | VA `get_aerodynamic_features` (`GridapInterface.jl:158-212`, private `_prepare_pdata`; divides by q = ½·c·u², so it is wrong when c ≠ 1), SVMS `SurfaceExporter` + `ReadAirfoilResults` | **SVMS only** | Delete VA's. SVMS is correct: it exports `(∇uᵀ·n)·t`, `friction_coefficient(friction, μ)` multiplies by μ, and Cp uses ½ρu₀². On the no-slip wall this equals the tangential traction t·μ(∇u+∇uᵀ)·n. |
| Airfoil points recovered from the mesh | VA `get_nodes_idx` / `uniqueidx` / `remove_outliers_from_curve` (drops nodes with \|n_y\| < 0.1; rotated frame, so the thickness is wrong when AoA ≠ 0) | none | Use the design's own points (AT) |
| Time averaging | VA `time_average_fields`, SVMS `update_time_average` | SVMS | |
| Serial `G_params` | VA pirates it (`VMSInterface.jl:8`); SVMS commented it out (`StabilizationParameters.jl:45-50`) | nobody: dropped 2026-12-16, VA is distributed-only and uses SVMS's distributed method | VA deletes the piracy |
| BL height | SVMS `WallDistance.boundary_layer_height`, AG `bl_height` | both (trivial) | leave |
| chord frame | SVMS `ProfileLines.chord_vectors` and `ReadAirfoilResults.chord_frame` | SVMS internal cleanup | low priority |

The pure-maths airfoil post-processing in SVMS (`ReadAirfoilResults`: `pressure_coefficient`, `lift_drag`, …) **stays in SVMS**: it is tied to SVMS's HDF5 surface format, and moving it would add a dependency to SVMS.

---

## 1. AirfoilTools: the geometry core (largest cleanup; depends on none of the others)

1. **Tests and CI.**
   - `test/runtests.jl` does `using AirfoilCST`, which is not a package, and the testset is empty: fix both.
   - CI on Julia 1.12.6; add a README.
   - Fix or delete the broken examples (`CST/EX2.jl`, `RBF/EX1.jl`, `EX3.jl`).
2. **Dependencies.**
   - Drop Revise, Plots, XLSX, FileIO, Dierckx, CSV, DataFrames, IterativeSolvers, Parameters, Optimization and OptimizationBBO.
   - Keep LinearAlgebra; add Downloads (a standard library, for `from_url_to_csv`); set `julia = "1.12"`.
   - Use `Base.@kwdef` and `(; a) = x` instead of `@with_kw` / `@unpack`.
   - **Rule:** AT never depends on Gmsh, Gridap or AG.
3. **`AirfoilPoints{T<:Real}`: the single airfoil type,** used by AG, VA and the designs.
   - Upper and lower vectors, **both from the LE to the TE, sharing the LE point**. That shared LE point is *the* upper/lower split for the whole pipeline (§4b).
   - A blunt trailing edge has `upper[end] ≠ lower[end]`; the base is the segment between them.
   - Constructors: `AirfoilPoints(x, y)` from Selig arrays, which finds the LE as the point of minimum x, with an option to give its index.
   - `selig(ap) -> (x, y, i_le)` for AG.
   - Accessors: `chord`, `is_sharp`, `leading_edge`, `trailing_edge`, `name`. Their code comes from AG `AirfoilUtils.jl` (`findLE`/`findTE`, `get_airfoil_features`), with tolerances, not exact comparisons.
   - Remove the constructors that set `y = x` (`AirfoilCore.jl:36,40`), the piracy `Base.ones/zeros(::Vector)` (`SpaceCST.jl:99-107`) and the broken `similar`.
3b. **Coordinate I/O and NACA, moved from AG `AirfoilIO.jl`:** `read_airfoil`, `write_airfoil_csv`, `dat_to_csv`, `from_url_to_csv`, `naca4`, plus the network-guarded tests.
   - Delete AT's `get_airfoil_coordinates` (it needs CSV/DataFrames), `NACA00` and `CST_NACA0012`.
4. **CST.**
   - Port AG `CST.jl`: `bernstein_basis` with `binomial`, `cst_fit` by least squares, any element type.
   - Delete the factorial loop, the BBO fit and the `CST_NACA0012` lookup tables.
   - Fix these bugs:
     - `dz` is set to the full trailing-edge gap (`ComputeCST.jl:88`), so the fitted trailing edge is twice as thick;
     - `airfoil_from_cst` overwrites the caller's `x` (`SpaceCST.jl:208-211`);
     - the upper/lower split by `count(w0 .> 0)`;
     - the even-N assert in `perturb`.
5. **Design interface v2** (`AirfoilCore`). Keep the old names as deprecated aliases for one release.
   ```julia
   design_parameters(d)::Vector                  # was get_DesignParameters
   with_design_parameters(d, w)::AirfoilDesign   # was create_AirfoilDesign; MUST be a pure function of w
   airfoil_points(d)::AirfoilPoints              # replaces direct d.ap access
   default_bounds(d) -> (lb, ub)                 # moved from VA bounds_w
   surface_velocity(d, i) -> (xd, side) -> ∂y/∂w_i   # design velocity, design frame, at fixed x
   ```
   - The fallback of `surface_velocity` is a finite difference of `with_design_parameters`, on points only, so it is cheap.
   - Analytic methods: CST gives `C(x)·Bᵢ(x)`; Hicks-Henne gives `bᵢ(x)`; RBF gives `Φ(x)ᵀA⁻¹eᵢ`.
   - Fix the fallback arity bug (`perturb_DesignParameter(x)` takes one argument).
6. **RBF design.**
   - **Make it history-free**: today `create` applies `w − w0` to the *current* design, so the geometry depends on the path. Always morph from the baseline instead.
   - Avoid the singular matrix from duplicate (0,0)/(1,0) nodes, and the `RBF_CTPS1(0)` NaN.
   - Replace `gmres` with `\` or `cholesky`; make `fRBF` type-stable and export what VA needs.
7. **Hicks-Henne** (`AirfoilHH` submodule, `HicksHenneDesign <: AirfoilDesign`):
   - `y_s(x) = y0_s(x) + Σ a_{s,i} · sin^t(π x^{m_i})`, with `m_i = ln 0.5 / ln h_i`.
   - Separate amplitudes for the upper and lower sides; peaks `h_i` on a 1−cos distribution; width `t` around 3–4.
   - It is linear in `a`, so `surface_velocity` is exactly `b_i` and does not depend on the design.
   - The bumps vanish at x = 0 and x = 1, so the LE and TE stay fixed.
   - Answer to "Hicks-Henne in morphing?": it is a *surface parametrization*, a sibling of CST and RBF. The volume mesh follows through VA's mesh motion, unchanged.
8. **Geometry utilities moved from VA:**
   - `chordwise_interpolant`, as a small linear interpolation to avoid an Interpolations dependency;
   - thickness and camber, plus `thickness_penalty` (from VA `ParamsCore.jl:81` and `ObjectiveFunctions.jl:89`);
   - `rotate` and design↔mesh frame transforms.

   There is **no** geometric side lookup: VA's nearest-surface rule (`MeshMotion.jl:86-101`) is deleted, and the side comes from the mesh tag (§4b).

   Keep them generic in element type, so ForwardDiff can differentiate a penalty with respect to `w`.
9. **Naming:** one airfoil type, AT's `AirfoilPoints`, re-exported by AG; AG's internal airfoil-for-the-.geo is `GeoAirfoil`, distinct from VA's `AirfoilMesh` (VA's mesh recipe, deleted in VA phase 2). Duplicated names to delete from VA in its phase 2: `chordwise_interpolant`, the stale `thickness_penalty` export, `create_msh` (decided 2026-12-11). The design interface has its v2 names (`design_parameters`, `with_design_parameters`; the v1 names are deprecated). No cosmetic renames otherwise (decided 2026-12-10): the RBF kernels keep the names of de Boer, van der Schoot and Bijl (2007), `RBF_CP4` etc., which the docstrings cite; `AirfoilPoints2vv`, `RBFGeometry`, `ControlPoints` and the fields `rbfg`, `cy`, `ap` stay, so VA's RBF code keeps working.
10. **A generic conformance testset** that runs for every design type (CST, RBF, HH):
    - `with_design_parameters(d, design_parameters(d)) ≈ d`;
    - `surface_velocity` agrees with the finite difference;
    - the LE and TE stay fixed;
    - the LE index of `airfoil_points(d)` stays the same.
11. **`surface_velocity(d, i, side)`** with `side ∈ (:top, :bottom, :base)`, so that VA can impose it per mesh tag.
    - On `:base` (blunt TE), the velocity is the interpolation between the two TE points. It is nonzero only for parameters that move the TE. CST keeps `dz` (the TE thickness) fixed: it is chosen when the design is built (sharp or blunt) and is not a design parameter, so the CST base does not move.

## 2. AirfoilGmsh: meshing only, on top of AT (after AT §1.3–1.4)

1. **Depend on AirfoilTools.** Delete `CST.jl`, `AirfoilIO.jl` and `AirfoilUtils.jl` once AT has their code.
   - AG may re-export AT's `read_airfoil` and `naca4` for convenience.
   - Drop LinearAlgebra (unused) and Downloads (moves to AT). AG's deps become Gmsh and AirfoilTools.
   - Raise `julia = "1.10"` to `"1.12"`, and the CI matrix (`'1.10'`, `'1'`) to 1.12.6.
   - This is a breaking change, but AG is not registered yet, so now is the time.
   - Register AT before AG.
2. **Mesh from AT objects:** `create_geofile(ap::AirfoilPoints, …; name, dir)` and `create_geofile(d::AirfoilDesign, …)`; the file-path method reads through AT.
   - VA remeshes from design points on rank 0 without writing CSV files next to the inputs.
   - `create_geofile` should return the path, not a closed `IOStream`.
   - The LE and TE come from AT's `AirfoilPoints`, with tolerances. This removes the exact `P[1,1] == chord` check (`AirfoilUtils.jl:96`), which morphed coordinates break.
3. **Side groups** (§4b). Split the LE spline (`lec`, `Domain.jl:202`, which today spans x < 0.07 on both sides) at AT's LE point.
   - Emit `airfoil_top` (top spline + upper half of `lec`), `airfoil_bottom` (lower half of `lec` + bottom spline) and, for a blunt TE, `airfoil_base`. Keep the union `airfoil`, which SVMS's BCs use.
   - The LE point belongs to both side groups; the TE corners of a blunt base belong to their side and to `airfoil_base`.
   - GridapGmsh supports a curve in several groups: each tag is just a list of entities (`_setup_dim_to_group_to_entities`). The test "every boundary vertex in exactly one group" (`Boundaries.jl`) then applies to the far-field groups and to `airfoil`.
   - **Structured mesh:** the LE block side becomes two curves. Either give the transfinite corners explicitly, or split the LE block (and its far-field arc) into an upper and a lower block. Check which one keeps the node counts of the current C-mesh.
   - **Hybrid mesh:** two LE splines instead of one; the curvature sizing applies to both.
4. **Feature parity with VA's meshes,** checked before VA deletes its Gmsh files:
   - structured C-mesh and triangular hybrid with a BL field;
   - the same physical groups `airfoil/inlet/outlet/limits/fluid`, plus the side groups;
   - check whether VA uses its point groups `trailing` and `top_e_le_point`, and drop them if not.
5. **Distributed read test:** read an AG mesh with SVMS-style partitioning (`with_debug`, 4 parts) as a test-only dependency.
   - Check that `airfoil`, `airfoil_top`, `airfoil_bottom` (and `airfoil_base`) exist on the parts that touch the wall, and that top ∪ bottom ∪ base = airfoil face by face.
   - Document that hybrid `bl_mesh=:field` with QUAD leaves stray triangles that GridapGmsh cannot read.
6. **Gmsh version:** AG was tuned on Gmsh 4.15, VA pins `gmsh_jll = "=4.13.1"`. Choose one, put it in compat, and regenerate VA's baseline meshes once.
7. **Before publishing:** clean up the option API.
   - Field names: `Airfoil_Top`, `N_levels::Float64`, `Reynolds::Int64 = 1e6`.
   - Make the option structs immutable, keeping the `T(x; changes...)` copy constructor.
   - Delete the stray `recombine_*.msh` files at the repo root.

## 3. SegregatedVMSSolver: minimal and additive

None of these changes touches the numerics, so `benchmark/check.jl --level exact` must pass after every commit, following the ROADMAP rules.

1. **Return the results.**
   - `solve_case` also returns `(uh, ph, uh_avg, ph_avg)`; code that unpacks `_, vectors = …` keeps working.
   - `solve` returns them (or the problem) instead of `true`.
   - Make `setup_case`, `solve_case`, `FEProblem` and the accessors public (export them, or use `public` on Julia ≥ 1.11).
2. **Start from a model object.**
   - Split `distributed_gmsh_model` into "read the file" and `distribute_serial_model(parts, smodel)` (`ModelCreation.jl:38-115`).
   - Add `struct GivenModel <: MeshInfo; model; end` with `create_model(parts, ::GivenModel, D, rp) = m.model`, so VA can pass its deformed `DistributedDiscreteModel`.
   - `InputChecks.jl:181` already skips the file check for non-file `MeshInfo` types.
3. **Per-rank HDF5 fields writer and reader** (new `Export/FieldsHDF5.jl`, on the model of `SurfaceExporter`; contract below).
   - New `ExportParameters` options: `fields_dir`, `snapshot_interval` (default 0 = off), `snapshot_window` (default: the averaging window).
   - It is called at the output point of the loop (`SolveProblem.jl:315-322`) and once at the end.
   - Readers: `read_fields(dir, problem; which=:mean|:final)` and `FieldSeries(dir, problem)` for indexed snapshot access.
   - `InitialParameters(fields=dir)` warm-starts from the files when the partition matches; this is not the checkpoint.
   - The checkpoint itself (Serialization `part_<p>.jls`) is left as it is.
4. **PETSc context guard.** In GridapPETSc 0.5.3, `with` calls `Finalize()` first. So `solve_case` (`SolveProblem.jl:162`) must skip its own `GridapPETSc.with` when PETSc is already initialized; then VA can run the whole optimization inside one PETSc context. **Done 2026-12-16 (`4d5b70b`):** `with_petsc` adds SVMS's `petsc_options` to the caller's options database (`PetscOptionsInsertString`; an option given twice takes the last value), runs, destroys its PETSc objects, and leaves PETSc initialized.
5. ~~Restore the serial `G_params`~~ (dropped 2026-12-16: VA is distributed-only), and add overloads that need no `FEProblem`: `compute_stab_coeff(simcase, Ω, D)` and `segregated_equations(u_adv, dΩ, stab_coeff, simcase)`. VA can then drop its piracy and build its own spaces. **Done (`16524ab`);** `compute_stab_coeff`, `momentum_stabilization` and `continuity_stabilization` are public (`5714261`).
6. **Export `wall_force`** for VA's objective. **Done (`5714261`):** `wall_force` and `WallForce` exported; `rotation` stays internal (decided 2026-12-16).
6b. **Sides from tags.** Cp/Cf stay in SVMS. On AG meshes, export the surface per side tag: `airfoil_top` and `airfoil_bottom` each get their own HDF5 series, which `SurfaceExporter` already supports, being per tag. This only changes the configuration.
   - Give `airfoil_surface` a method that takes the two side files and orders each by ξ. Then `:normal` and `:threshold`/`is_above` are needed only for older meshes without side tags.
   - The forces per side come from `wall_force` on each tag; their sum is the force on `airfoil`.
7. **Dependency hygiene:**
   - remove LiveServer;
   - add `julia = "1.12"` to `[compat]`, and move the CI and documentation workflows from 1.11.1 to 1.12.6. First run `check.jl --level exact` on 1.12.6: if it is not exact, stop and explain (never regenerate the baselines);
   - `[sources]` for SyntheticEddyMethod is ignored when SVMS is used as a dependency, so register SEM 0.5 or document the `[sources]` line every downstream project needs.
8. **Known caveat, listed, not fixed now:** the averages take the *last step's* Dirichlet values (`FEFunction(Utn, avg)`). With SEM inflow the inlet values are instantaneous. The writer stores free values only, and the reader rebuilds with the mean-inflow BC.

**Not moved out of SVMS:** `WallDistance.jl` (serial BL initialization), the `ReadAirfoilResults` post-processing, and `AddNewTags`.

## 4. Per-rank results contract (HDF5, owned by SVMS)

**HDF5 or JLD2?**
- Both write contiguous `Float64` arrays at disk speed: a few MB per field per rank, so milliseconds to about 0.1 s.
- At scale the cost is file-system metadata and the total volume of snapshots, not the format.
- **Choose HDF5**, for four reasons:
  - SVMS already depends on it and uses it for the surface and profile exports;
  - Python, ParaView and MATLAB can read it;
  - the format is stable across Julia versions;
  - per-rank files need no MPI-enabled libhdf5, which matters on Windows.
- JLD2's risk is what VA does today: `jldsave(am)` serializes Gridap models, spaces and closures, and those files break on any version change. **Store only plain arrays and attributes, never Julia objects.**
- Remove JLD2 from VA.

```
<fields_dir>/
  info.h5        rank 0. attrs: format_version, nparts, D, order, mesh_file, mesh_sha1, design_sha1,
                 Re, nu, u_in, AoA, dt, theta, t_window, field names, package versions
                 /series/t[nt]
  part_0001.h5   one per rank. attrs: part, nparts
    /check/cells_own        serial cell ids of the own cells (partition check)
    /check/u_gids_own, /check/p_gids_own
    /final/uh, /final/ph    own free values at tF
    /mean/uh,  /mean/ph     own free values of the time averages
    /series/uh [n_own_u, nt], /series/ph [n_own_p, nt]
                            extendible, chunked one column per snapshot, appended in the loop
```

**Load:**
1. Check `nparts` and `/check/cells_own` against the current model; fail collectively if they differ.
2. Fill `own_values(zero_free_values(U))`, call `consistent!`, then build `FEFunction(U, x)`.

**Why this is valid across designs:** a deformed mesh has the same topology, so the same partition, so the files stay valid.

**Other cases:**
- Running the primal and the adjoint as two separate jobs: VA writes `design.h5` with `w` and the baseline mesh hash, and the deformation is recomputed deterministically.
- Loading on a different partition or mesh: use SVMS's existing nearest-neighbour CSV restart. A partition-independent layout keyed by cell id can be added later if it is needed.

**Snapshot volume and knobs:**
- `snapshot_interval` defaults to `matrix_freq_update`, which is what the windowed adjoint linearizes on: one snapshot per chunk.
- With `snapshot_interval = 1` the wall-shear correlation is sampled at every step, at more disk cost.
- Optional `Float32` storage for the series.
- No compression.

## 4b. Upper/lower sides: one topological definition

**Why.** Every geometric rule fails somewhere:
- `is_above` (SVMS `:threshold`) places a cubic line, which crosses the surface near the TE;
- the normal rule (SVMS `:normal`, VA `n_y ≷ ±0.1`) is ambiguous at the LE and on a blunt base;
- the nearest-baseline-surface rule (VA mesh motion) breaks where the two surfaces are closer than the interpolation error, which happens at the TE.

**Definition.** The side is fixed **once, at geometry construction**:
1. AT's `AirfoilPoints` splits upper and lower at its LE point.
2. AG builds `airfoil_top`, `airfoil_bottom` and `airfoil_base` from exactly those points.
3. Gridap face labels carry the tags.
4. `deform_model` reuses `get_face_labeling(model)` (`MeshMotion.jl:334`), so the sides never drift during the optimization.
5. A remesh rebuilds the tags from the same definition.

**Users:**
- VA mesh motion: per-tag Dirichlet data.
- VA gradient: one integral per side.
- SVMS surface export: one series per side.

The LE node belongs to both sides: correct for nodal output, and harmless for face integrals.

## 5. VMSAdjoint: parallel refactor (do it last; needs items 1–4)

**Step 0: make it load and pin the environment.**
- Replace `@sunpack` with the SVMS accessors, and the `Dict` with the overloads from §3.5.
- `[sources]` with path entries for SVMS, AT, AG and SEM; `julia = "1.12"`. Also move the CI, which runs Julia 1.6 and cannot load extensions, to 1.12.6.

**Step 1: typed state and dead weight.**
- Replace `AirfoilModel.params::Dict{Symbol,Any}` (keys `:Ω, :dΩ, :Γ, :dΓ, :nΓ, :VV0, :reffe, :uh, :UH, :wall_shear_corr`) with an immutable, typed `AdjFEProblem` (adjoint spaces, Ω, dΩ, degree, Γ/dΓ/n per wall tag, τ coefficients; no solution fields), valid for serial and distributed models. It can share SVMS's model, Ω and dΩ once VA builds it from SVMS's `FEProblem` (Step 4). Details in `INTEGRATION.md`, phase 1.
- Add `AdjointSolverParameters` for VA's solver settings; SVMS's `SolverParameters` goes to the primal only (`M` and `matrix_freq_update` mean other things in VA). Details in `INTEGRATION.md`, phase 1.
- Type the fields of `AdjSolution` and `SharedCache`.
- **Delete:**
  - deps: Measures, Trapz, FillArrays, Printf, Optimization, OptimizationBBO, Optim, LineSearches, Revise, Plots, KissSmoothing, gmsh_jll, Gmsh;
  - the CUDSS extension (it fails to load: `SparseArrays` is only in `[extras]`);
  - `verifykey`/`updatekey`; the stale examples; the root clutter (`n0012.csv` duplicate, the brief `.md`).
- **Add:** GridapDistributed, PartitionedArrays, MPI, HDF5, AirfoilGmsh.

**Step 2: geometry goes to AG and AT.**
- Delete the files and helpers listed in the duplicates table.
  - This includes `get_aerodynamic_features` (Cp/Cf), `AirfoilScalar`, `AirfoilNormals` and the mesh-extracted `am.ap`.
  - Cp/Cf come from the SVMS surface export (§3.6b).
- Initial mesh: `AirfoilGmsh.create_geofile(design)` + `create_msh` on rank 0, then SVMS `distribute_serial_model`.
- The design is AT interface v2. **The `CSTweights(Int(Ndes/2), δ)` shift hack goes away** (`NLOptLoop.jl:131`, `FDTools.jl:31`).

**Step 3: analytic gradient.** This is the biggest simplification.
- The gradient is `dJ/dw_i = (1/C∞) Σ_s ∫_{Γ_s} ν S (V_i^s·n) dΓ`, with s ∈ {top, bottom, base}.
  - Each Γ_s is `BoundaryTriangulation(model, tags="airfoil_$s")`.
  - `V_i^s` is AT's `surface_velocity(d, i, s)`, rotated by AoA into the mesh frame, as a `CellField` on Γ_s.
  - **No side classification at all** (§4b). Every rank holds the small design object.
- **Mesh motion data:** Dirichlet data per tag (`airfoil_top` → `V^top`, `airfoil_bottom` → `V^bottom`, `airfoil_base` → `V^base`, far field → 0). This replaces `airfoil_surface_displacement`'s nearest-surface lookup.
- This replaces `iterate_perturbation`, which does one mesh motion or one remesh **per design variable**, and the CST/RBF `deformation_normal_field` methods (`Sensitivity.jl:55-99`). One mesh motion per design update is enough.
- On Γ the result is identical to the current `(dh·n)/δ`, because the mesh displacement on Γ *is* the prescribed surface displacement.
- Thickness penalty: compute it in design space with ForwardDiff through AT, not by finite differences between meshes (`compute_∇penalty`). This also fixes the rotated-frame thickness bug.
- Later: use NLopt constraints (MMA/SLSQP) for the thickness instead of a penalty.

**Step 4: connect to SVMS.**
- Per design, VA deforms the model and runs SVMS through `GivenModel`, warm-started from the previous design's fields files.
- It takes `(uh_avg, ph_avg)` in memory and the series from `FieldSeries`.
- **Adjoint BCs must match the SVMS primal:** SVMS imposes full Dirichlet on `limits`, but VA masks only u_y today.
- τ comes from SVMS's `momentum_stabilization`, so both packages use the same formula. Note that the SVMS baselines use `(2/Δt)²`.
- Add the adjoint counterpart of SVMS's optional VMS2 term, `2∫ τ_M² R_m^a · [∇(v^a)·R_m] dΩ`, explicit on the right-hand side, active only when the primal runs with `VMS(order; reynolds_stress = true)`. Details and open points in `INTEGRATION.md`, phase 4.

**Step 5: parallelize.**
- **Mesh motion.** Assemble and solve the stiffened Laplacian on the distributed model with PETSc (`-mesh_` prefix, CG+GAMG).
  - `deform_model` becomes a `map` over `local_views`: new local `UnstructuredDiscreteModel`s, with ghost nodes taken from the consistent displacement, wrapped in `GenericDistributedDiscreteModel(models, get_cell_gids(model))`.
  - `maximum(vols)` and the quality `extrema` become global reductions; failures are raised collectively, never by one rank alone.
  - Delete `node_ordered_dofs_check`, which assumes free DOFs equal global nodes.
- **Field access.** No `.free_values`. Use `get_free_dof_values`, `copy!` and `consistent!`.
- **Windowed adjoint.** March backward over the chunks, reading primal snapshot k from `FieldSeries`, with no in-RAM `UH`/`PH`.
  - Fix the bug where `copyto!(params[:uh].free_values, …)` (`SolveAdjoint.jl:164`) overwrites the primal mean.
- **Wall-shear correlation.** Delete `store_wall_shear_correlation!` (serial L2 projection with `lu`). Accumulate the N gradient integrals at each adjoint step: one local `sum` per design variable, then **one** allreduce of the N-vector.
- **I/O and logs.** Gmsh, `mkpath`, VTK/HDF5 headers and logs only where `i_am_main`.
- **Optimizer.** NLopt runs on every rank on identical allreduced values, and rank 0 broadcasts `w` at each evaluation as a guard.
  - Add stopping criteria and return the result; today it is discarded and the function returns `true`.
- **Fixes:** the `(:steady, :unsteady)` KeyError; the stale docstrings for `linear_backend`.

**Step 6: verification tools.**
- Keep the steady coupled primal (Picard) as a small test case; it works distributed through `AffineFEOperator` and PETSc.
- Keep the finite-difference tools (`FDTools.jl`) for gradient checks.

**Very long term (not part of this plan's work):** inverse design with a target Cp distribution. See `INTEGRATION.md`, "Long term".

## 6. Coupled adjoint in PETSc (start simple, keep the knobs)

1. **Stage 1: direct, now.**
   - Options: `-adj_ksp_type preonly -adj_pc_type lu -adj_pc_factor_mat_solver_type mumps`.
   - In the windowed adjoint the matrix is frozen over each chunk, so **one factorization serves `matrix_freq_update` solves**. This is very cheap in 2D.
   - Check that the PETSc build has MUMPS: GridapPETSc's own Darcy test skips when it is missing. On the cluster, use the system PETSc with MUMPS and hypre through `JULIA_PETSC_LIBRARY`, as the SVMS ROADMAP Phase 4 already plans.
2. **Stage 2: iterative.** Use VA's existing `:block` backend (GridapSolvers FGMRES plus `BlockTriangularSolver`, with the Schur approximation `τ∫∇p∇q + (1/ν)∫pq` in `LinearSolverBackends.jl:131-172`), replacing its LU blocks with PETSc solvers:
   - velocity: `-adjvel_pc_type asm -adjvel_sub_pc_type ilu`; at 4 ranks SVMS measured ASM 4× faster than GAMG;
   - Schur: `-adjpres_pc_type gamg`, or hypre on the cluster.
   - Set the preconditioner up once per chunk.
3. **Stage 3: native PCFIELDSPLIT (optional).**
   - Options: `-pc_fieldsplit_type schur -pc_fieldsplit_schur_fact_type upper -pc_fieldsplit_schur_precondition selfp`.
   - It needs explicit index sets: PSPG makes the pressure block nonzero, so `detect_saddle_point` cannot be used.
   - GridapPETSc wraps `KSPSolveTranspose` but **not** `PCFieldSplitSetIS`, so this needs a small `ccall` wrapper.
4. **All prefixes in one options string:** `vel_`/`pres_` (SVMS), `adj_`/`adjvel_`/`adjpres_`/`mesh_` (VA), inside a single `GridapPETSc.with` (needs §3.4). Since 2026-12-16 SVMS also adds its own case's `petsc_options` when it runs inside VA's PETSc, so VA's string needs only VA's prefixes; an option VA sets for `vel_`/`pres_` is overridden by the case's value when both set it.
5. **Future verification:** build the exact discrete Jacobian with GridapDistributed's `Autodiff.jl` and solve its transpose with `KSPSolveTranspose`, to measure on small cases how far the hand-derived adjoint is from the discrete transpose. It is known **not** to be the exact transpose of the stabilized primal.

## 7. Existing packages: adopt or not

| Need | Package | Verdict |
|---|---|---|
| Rank-0 work, gathers, tests in one process | PartitionedArrays (`i_am_main`, `map_main`, `gather`, `with_debug`) | adopt in VA |
| Block preconditioners in parallel | GridapSolvers | keep (already a VA dependency) |
| Optimizer | NLopt (MMA/SLSQP with constraints) | keep. Drop Optim, LineSearches, Optimization, BBO. Ipopt only if many constraints appear. |
| CST, NACA, foil tools | AeroFuse.jl | do not depend on it (heavy aircraft stack); at most cross-check CST in AT's tests |
| RBF interpolation | ScatteredInterpolation.jl | not needed: AT's compact Wendland RBF is small and specialized |
| Chordwise interpolation | Interpolations.jl | VA uses it today; AT gets a 10-line linear interpolation instead |
| Discrete adjoint framework | GridapTopOpt.jl (state maps with automatic adjoints, distributed + PETSc) | study its API design; do not depend on it (level-set oriented; VA's adjoint is hand-derived with frozen τ) |
| Hicks-Henne | none found in Julia | implement in AT (§1.7) |
| Single-file parallel HDF5 | HDF5.jl with MPI-IO | not needed with per-rank files |

## 8. Order of work

1. **AT** (§1) and **SVMS** (§3) are independent and can run in parallel.
2. **AG** (§2) comes after AT has `AirfoilPoints`, I/O and CST (§1.3–1.4); register AT first, then publish AG.
3. **VA** (§5–6) comes last, in the order Step 0 → 6.
4. Each step keeps its own tests green before the next one starts.
5. **Advertising (draft, 2026-12-11):** SVMS's README is the hub, with an "Ecosystem" section listing the four packages (not "Plugins": only VA is built on SVMS). The others have a short "Related packages" section linking to it. Added at release time; the draft is in `../SegregatedVMSSolver.jl/INTEGRATION.md`, phase 6.

## Briefs per repo

Each repo has two files that a new session there finds on its own:
- `INTEGRATION.md`: that package's phases, the contracts it must satisfy or consume, file:line references and exit checks.
- `CLAUDE.md`: the hard rules, loaded automatically at the start of every session in that repo.

| Repo | Brief |
|---|---|
| AirfoilTools | `../AirfoilTools/INTEGRATION.md` (phases 1–6) |
| AirfoilGmsh | `../AGmsh/INTEGRATION.md` (phases 1–7; release 0.2.0 first, then 0.3.0 on top of AT) |
| SegregatedVMSSolver | `../SegregatedVMSSolver.jl/INTEGRATION.md` (phases 1–6, all [=]) |
| VMSAdjoint | `INTEGRATION.md` (phases 0–6) |

**To start a package:** open its folder, switch to plan mode, and say "Read INTEGRATION.md and plan phase N". Do one phase per session.

## Verification (per package, when the briefs are executed)

**AT**
- The conformance testset passes for CST, RBF and HH.
- A CST fit of NACA0012 has a maximum error below 1e-4.
- Hicks-Henne `surface_velocity` matches the finite difference to 1e-8.
- No NaN in any RBF kernel.
- `AirfoilPoints(x, y)` finds the LE of NACA0012, a cambered airfoil and a rotated one; Selig → AirfoilPoints → Selig is a round trip.
- AG's moved I/O tests pass in AT.

**AG**
- The existing tests pass, now on AT's `AirfoilPoints`, plus a meshing test from a design in memory.
- Side groups, on sharp and blunt TEs, structured and hybrid:
  - every airfoil face is in exactly one of top/bottom/base;
  - their union is `airfoil`;
  - the LE vertex is in top and bottom;
  - each group's length matches the AT polyline length of its side to 0.5%.
- An AG mesh read on 4 parts with `with_debug` carries all the groups.
- AG meshes for VA's two configurations have element counts and quality comparable to VA's current meshes.

**SVMS**
- `benchmark/check.jl --level exact` passes on all 7 cases after every commit.
- New `FieldsTests` on 4 parts (`with_debug` and `mpiexec -n 4`):
  - write, then read back own values bitwise;
  - append a series and read snapshot k;
  - a partition mismatch is detected;
  - `solve_case` runs inside an outer `GridapPETSc.with`.
- On an AG mesh, the forces on `airfoil_top` + `airfoil_bottom` (+ `airfoil_base`) equal the force on `airfoil` to round-off.
- The tag-based `airfoil_surface` gives the same Cp/Cf curves as `:normal` away from the LE and TE.

**VA**
1. Taylor or finite-difference test of the adjoint gradient on the steady coupled case (serial).
2. The same gradient on `with_debug` with 4 parts and on `mpiexec -n 4`, within 1e-10 relative with MUMPS.
3. Serial and distributed mesh motion give identical node coordinates.
4. Before deleting the old in-RAM path, the windowed adjoint with `snapshot_interval = 1` must reproduce it on the same case.
5. Running SVMS and then VA as separate jobs, through the files, gives the same gradient as running them in-process.
6. The per-side analytic gradient equals the current `(dh·n)/δ` mesh-motion gradient on the baseline (same S), parameter by parameter.
7. The same steady case differentiated for CST, Hicks-Henne and RBF designs, each checked against central FD on a few parameters; the figure goes in the docs (VA brief, phase 3 and "At release").
