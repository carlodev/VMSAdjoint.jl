# VMSAdjoint: integration brief

Written 2026-12-10, from a cross-package review. The master plan for all four packages is `INTEGRATION_PLAN.md`
(in this repo); this brief covers its §5 and §6 in detail. The briefs of the other packages are
`../AirfoilTools/INTEGRATION.md`, `../AGmsh/INTEGRATION.md` and `../SegregatedVMSSolver.jl/INTEGRATION.md`.

## Goal

A fully MPI-parallel adjoint shape optimizer:
1. AirfoilTools (AT) parametrizes the airfoil (CST, Hicks-Henne, RBF).
2. AirfoilGmsh (AG) meshes the baseline.
3. VA deforms the mesh in parallel; it remeshes on rank 0 only when the quality check fails.
4. SegregatedVMSSolver (SVMS) solves the primal and writes per-rank HDF5 results.
5. VA solves a **coupled** (monolithic u–p) adjoint with PETSc, both steady on the mean flow and windowed unsteady.
6. VA computes the gradient as one surface integral per design parameter, and drives NLopt.

VA is done **last**:

| VA phase | Needs |
|---|---|
| 2–3 | AT phases 2–5, AG phases 1–3 |
| 4–5 | SVMS phases 1–4 |

Phases 0–1 can start at any time.

## Decisions (made with the owner, 2026-12-10)

- SVMS is the production primal.
  - VA keeps only its **steady coupled primal** (Picard), as a small verification case for gradients.
  - VA's unsteady primal and its in-RAM snapshot history are deleted.
- **Adjoints:** steady on the time-averaged primal, **and** the windowed unsteady adjoint (backward march, re-linearized per chunk of `matrix_freq_update` steps), fed by SVMS's per-rank snapshot series.
- **Mesh update:** deform the baseline mesh in parallel, and remesh only on a quality failure.
  - The topology is the same, so the METIS partition is the same, so the previous design's per-rank files warm-start the next primal.
- **Upper and lower sides come from mesh tags** (`airfoil_top`, `airfoil_bottom`, `airfoil_base`, built by AG from AT's LE point). VA never classifies sides geometrically.
- **Cp and Cf are computed only in SVMS.**
- HDF5 per rank, through SVMS's reader. **No JLD2 and no serialized Julia objects.**
- **Julia 1.12.6** for all four packages, the version on the cluster: `julia = "1.12"` in `[compat]`, CI and local development on 1.12.6.
- Not to be claimed anywhere: VA's adjoint SUPG/PSPG/VMS1 terms are **not** the exact transpose of the stabilized primal, even with frozen τ (`papers/review/Corrections_main.md`).

## State found (2026-12-10, branch `parallel`)

**It does not load against the local SVMS (`profiling`, 4.0).**
- SVMS removed `@sunpack`, which VA uses about 20 times.
- SVMS replaced `params::Dict` with `FEProblem`. VA still calls `segregated_equations(uh, params::Dict, simcase)` (`src/Equations/PrimalEquations.jl:15,28`) and `compute_stab_coeff(simcase, params)` (`src/Equations/AdjointEquations.jl:30,66`).
- There is no Manifest, and the compat `SegregatedVMSSolver = "^3.0.1"` cannot tell 3.x from 4.0.

**Serial-only constructs, with file:line**
- **Types**
  - `AirfoilModel.model::Gridap.Geometry.DiscreteModel` (`src/ParametersAdj/ParamsCore.jl:23-25`), plus `params::Dict{Symbol,Any}` holding `:Ω, :dΩ, :Γ, :dΓ, :nΓ, :VV0, :reffe, :uh, :UH, :wall_shear_corr`.
  - `compute_airfoil_forces` / `compute_airfoil_coefficients` are typed on serial Gridap types (`src/IteratorTools/ObjectiveFunctions.jl:12,23`).
- **Gmsh and models**
  - Gmsh runs on every rank and writes the same path (`src/Interfaces/GmshInterfaceUnified.jl:38-67`).
  - `GmshDiscreteModel(modelname)` takes no parts (`src/IteratorTools/RegularizationTools.jl:47`).
- **Surface extraction** uses the private `Gridap.Visualization._prepare_pdata` and `visgrid.sub_grid.node_coordinates` (`src/Interfaces/GridapInterface.jl:11-30, 96-124, 158-212`).
- **Mesh motion** (`src/Interfaces/MeshMotion.jl`):
  - `node_ordered_dofs_check` (:144) assumes the free DOFs are the global nodes;
  - `maximum(vols)` (:170) and `extrema` (:358) are local, not global;
  - the solver is LU (:182, :201);
  - `deform_model` reshapes the free values and rewrites the global coordinates (:310-335).
- **Direct `.free_values` access:** `src/IncompressibleSolvers/SolvePrimal.jl:81-83, 310-311, 330, 339-340, 358-359`; `src/IncompressibleSolvers/SolveAdjoint.jl:137-138, 164, 189-190, 217-218`.
- **Snapshots in RAM:** `UH`/`PH`/`UH_ADJ` are `Vector{Vector{Float64}}` of every step.
- **Serial `lu` / `\`:** `src/IncompressibleSolvers/SolveAdjoint.jl:273-293` (`store_wall_shear_correlation!`) and `src/IncompressibleSolvers/LinearSolverBackends.jl:160,192`.
- **File I/O on every rank:**
  - `mkpath`: `SolvePrimal.jl:314`, `SolveAdjoint.jl:80,141`, `NLOptLoop.jl:144`, `FDTools.jl:13,80`;
  - `jldsave`: `SolvePrimal.jl:355` (the whole `AirfoilModel`, with the Gridap model and closures), `SolveAdjoint.jl:204`, `NLOptLoop.jl:145`, `FDTools.jl:56`;
  - `writevtk(model, "model_$iter")`: `NLOptLoop.jl:106`.

**Already fine in parallel**
- `sum(∫…)` reductions.
- ForwardDiff applied only to `[CD, CL]`.
- The `:petsc` and `:block` backends.

**Bugs**
- **The unsteady adjoint overwrites the primal mean:** `copyto!(params[:uh].free_values, UH[idx_mid])` (`SolveAdjoint.jl:164`) writes into the object the primal returned as its average (`SolvePrimal.jl:307,361`).
- `(:steady, :unsteady)` raises a KeyError, because `params[:UH]` is never set (`SolveAdjoint.jl:117`).
- NLopt has no stopping criteria, and its result is discarded: the function returns `true` (`src/IteratorTools/NLOptLoop.jl:29-32`).
- `CSTweights(Int(Ndes/2), δ)` is used as a `[+δ…, −δ…]` shift for **every** design type (`NLOptLoop.jl:131`, `FDTools.jl:31`). An odd `Ndes` throws `InexactError`.
- The thickness penalty is computed on mesh nodes rotated by AoA (`ObjectiveFunctions.jl:89-110`), so it is wrong when AoA ≠ 0.
- Cp and Cf divide by `q = 0.5·c·u²` (`GridapInterface.jl:158-212`), which is wrong when c ≠ 1. They move to SVMS anyway.
- **Boundary conditions differ from SVMS:**
  - VA's primal constrains only u_y on `limits` (`wall_normal_mask`, `SolvePrimal.jl:58`), and the adjoint does the same;
  - SVMS imposes full Dirichlet on `limits`;
  - so the adjoint must match SVMS once SVMS is the primal.
- The CUDSS extension cannot load: `SparseArrays` is only in `[extras]`.
- Stale docstrings: `linear_backend ∈ (:cpu, :gpu)` (`SolvePrimal.jl:99`, `SolveAdjoint.jl:12`), but there are 4 backends.

**Dependencies**
- Unused: Measures, Trapz, FillArrays, Printf, Optimization, OptimizationBBO.
- Imported but unused: Optim, LineSearches (`src/ParametersAdj/ParametersAdj.jl:12-13`, `src/IteratorTools/IteratorTools.jl:17`).
- Used in examples only: Revise, Plots, KissSmoothing.
- `gmsh_jll = "=4.13.1"` is a direct dependency only to pin the version.
- Missing: GridapDistributed, PartitionedArrays, MPI, HDF5, and a `julia` compat entry.
- CI runs Julia 1.6, which cannot load extensions.

**Stale examples.** These still use an old API:
- `AirfoilMesh(AoA=…, meshref=…)`: `examples/CYL.jl:45`, `examples/EX_Circle.jl:9`, `examples/TestSensitivity.jl:35`, `README.md:53`;
- `AirfoilMesh` without its type parameter: `examples/EX_M.jl:38`, `examples/EX_FD.jl:37`;
- `AdjSolver(αg=…)`: `examples/CYL.jl:70`;
- undefined variables: `examples/EX_Mesh.jl:78`, `examples/TestSensitivity2.jl:100`.

## Phases (one session each; tests green at every exit)

### Phase 0: load, pin, and record reference numbers
- `Project.toml`:
  - `[sources]` with path entries `SegregatedVMSSolver = {path = "../SegregatedVMSSolver.jl"}`, the same for AirfoilTools and AirfoilGmsh, and SyntheticEddyMethod (git `refactor` branch, as in SVMS's `Project.toml`);
  - `julia = "1.12"`;
  - compat aligned with SVMS: Gridap 0.18.12, GridapDistributed 0.4.7, GridapPETSc 0.5.3, GridapSolvers 0.4;
  - CI on 1.12.6.
- Replace `@sunpack` with SVMS's accessors (`physical_params(simcase).ν`, `time_params`, `space_dim`, …).
- Replace the `Dict` calls with the SVMS overloads `compute_stab_coeff(simcase, Ω, D)` and `segregated_equations(u_adv, dΩ, stab_coeff, simcase)` (SVMS phase 3). Until those exist, build an `FEProblem`.
- **Record reference numbers** with the current algorithms, before anything is deleted: run `test/smoke_steady.jl` (`VMSADJOINT_SMOKE=1`) and one small unsteady case, and store in `test/reference/` (HDF5 or CSV):
  - the steady gradient per parameter (mesh-motion path);
  - CD and CL;
  - the unsteady adjoint gradient.

  Later phases compare against these.
- **Exit:** `using VMSAdjoint` works; `Pkg.test()` passes; the reference numbers are stored.

**Done 2026-12-16** (Julia 1.12.6; `Pkg.test()` passes, 95 tests in about 9 min, the steady workflow example included).
- **`Project.toml`:** `[sources]` for SegregatedVMSSolver and AirfoilTools; `julia = "1.12"`. Gridap, GridapPETSc and GridapSolvers already had SVMS's compat.
  - Not added: AirfoilGmsh's source and GridapDistributed's compat. Pkg 1.12.6 refuses both for a package outside `[deps]`/`[extras]`, so they come with the dependencies in phase 1.
  - SyntheticEddyMethod needs no entry: Pkg 1.12.6 follows SVMS's own `[sources]` when SVMS is a path source (checked).
  - `SegregatedVMSSolver = "^3.0.1"` stays: SVMS is still 3.0.1 on disk, and the path source is what pins it.
- **Local environment** (the Manifest is not committed; CI resolves and builds from scratch and needs neither step):
  - A fresh resolve gives GridapPETSc 0.5.9 with PETSc_jll 3.22.2. The depot's GridapPETSc 0.5.9 is built for PETSc 3.25.6 by another environment, and rebuilding it would break that one. So VA's Manifest is pinned locally to GridapPETSc 0.5.3 with PETSc_jll 3.15.2, the pair in SVMS's Manifest, already built.
  - `P4est_wrapper` (GridapSolvers → GridapP4est) had never been built in this depot: `Pkg.build("P4est_wrapper")` once.
- **SVMS calls:**
  - `@sunpack` (20 calls) → `time_params`, `physical_params`, `solver_params`, `space_dim`, `fe_order`, and `mesh_params(simcase).meshinfo` for `AoA`.
  - The `Dict` calls → `compute_stab_coeff(simcase, Ω, D)` and `segregated_equations(uh, dΩ, stab_coeff, simcase)`.
  - The serial `G_params` piracy stays until phase 1, because SVMS has no serial method.
- **AirfoilTools v2 broke VA without errors; fixed on VA's side:**
  - The constructor is now `AirfoilPoints(xu, yu, xl, yl)`, no longer `(xu, xl, yu, yl)`. The types are the same, so an old call swaps coordinates without failing. Fixed in `GridapInterface.jl`, `RegularizationTools.jl` and `test/mesh_motion.jl`. Still in the old order: the examples `CYL.jl`, `CYL_u.jl`, `CylSens.jl`, `ELLIPSE.jl`, `EX_Circle.jl` (phase 1: fix them or move them to legacy).
  - Both surfaces now run from the LE to the TE and share the LE point, which is checked exactly. VA's Gmsh recipes expect the old layout (upper TE→LE, lower from after the LE to the TE), so `gmsh_surfaces(ap)` converts; it goes in phase 2 with the recipes.
  - The mesh-extracted `am.ap` (`get_nodes_idx`) drops the LE node from both sides (\|n_y\| ≤ 0.1). The min-x node is now prepended to each side, in the points and in the Cp/Cf sampling indices. Only the thickness penalty reads `am.ap`, and it is 0 in the reference case.
  - `AirfoilPoints(x, y)` closes a blunt TE thinner than `closing_tol = 5e-3` chords; `n0012.csv` has 0.0027. The recipes add the TE point (1, 0) themselves, so the tests read the file with `closing_tol = 0`, which gives the old points exactly (checked). The deprecated `get_airfoil_coordinates` does not pass that option.
  - `regularize_airfoil` with an active smoothing function: if the function moves the LE differently on the two sides, AT's LE check now throws. Regularization is off by default and the tests do not reach this path.
- **CI** on 1.12.6, Ubuntu. The workflow checks out SVMS and AT (branch `integration`) next to VA, for the relative `[sources]` paths. **It cannot pass until VA's and SVMS's `integration` branches are pushed** (AT's is).
- **Tests and validation (redirected by the owner, 2026-12-16):**
  - `Pkg.test()` checks only that the steady workflow runs: `test/steady_workflow.jl` (formerly `smoke_steady.jl`, now always on, no `VMSADJOINT_SMOKE`), written like an example. It builds the mesh, runs the steady primal to its Picard tolerance (18 sweeps, at no measurable cost over 2), the objective, the steady adjoint and the mesh-motion gradient of all 8 parameters. It checks that they are finite and that CD and CL are positive; accuracy is not tested.
  - The validation is `test/reference/figure_case.jl`, run by hand (README there). It reproduces the owner's validated figure: CD and CL gradient, NACA 0012, AoA 2.5°, Re 1000, 20 + 20 RBF points. It uses the setup of `examples/EX_Sensitivity_MeshTypes_Robustness.jl`, steady and unsteady, with the RBF gradient path the figure used.
  - **Steady:** reproduces the figure's adjoint line on both sides (Picard converged to 3.5e-7; CD = 0.1216, CL = 0.1346). Unsteady: see `test/reference/README.md`.
  - **Dropped on the way, not kept in the repo:**
    - The first phase 0 numbers came from the smoke case and were unconverged: 2 Picard sweeps; CL < 0 at +2.5°. The owner rejected them.
    - A converged 4 + 4 structured case followed, with FD from VA's own `iterate_fd`. What it showed:
      - The steady Picard primal and the unsteady one (`dt = 1` to t = 100) converge to the same flow: CD = 0.1059939, CL = 0.04109.
      - The converged flow depends on `dt` through the stabilization: CL = 0.0350 at `dt = 0.1`, 0.0411 at `dt = 1`.
      - Against central FD, which is reproducible and converged in δ, the mesh-motion steady-adjoint gradient is close for dCD on the upper mid-chord parameters, and off at the LE, the TE and on the lower side. dCL is off almost everywhere.
      - The owner notes that on a coarse LE, FD and adjoint can differ. Open.
- **AirfoilTools v2 changed the meaning of an RBF parameter** (found 2026-12-16):
  - `RBFDesign` is now de Boer's RBF interpolation. Moving control station i moves the surface by the cardinal function, exactly 1 at its own station and 0 at the other control stations, the other surface, the LE and the TE (`morph_matrix`, `AirfoilRBF/RBFDesign.jl`).
  - The owner's figure, and VA's RBF gradient path (`deformation_normal_field(rbfd, …)`, δβ = ±φᵢ, the vertical displacement of a single bump), take parameter i as a single bump φᵢ. Where the supports overlap (20 + 20 points, spacing 0.047 < support 0.15) the two differ: ∫δβ is 0.089 for every mid-chord parameter on the RBF path, against 0.037–0.060 for the actual perturbation.
  - The mesh-motion path is exact for v2. At the airfoil nodes `dh` equals the imposed displacement (error 0), and `dh·n/δ` matches the exact normal velocity within 1 % (unstructured P2 mesh), 2–8 % (structured P1, `meshref = 0.5`).
  - So the RBF path is right only for non-overlapping supports. Phase 3 replaces it with AT's `surface_velocity(d, i, side)`.
  - The former `test/smoke_steady.jl` compared the two paths with `rtol = 0.5`; that check is removed.
- **The unsteady adjoint diverges** (found 2026-12-16; not fixed):
  - On the converged 4 + 4 case it grows exponentially in adjoint time. At `dt = 0.1` it doubles about every 2 time units, reaching 4e4 times the steady adjoint by τ = 40; at `dt = 1`, about 10× every 2 units.
  - Frozen on the converged steady flow (every snapshot the final state, one factorization) it grows the same way, so the chunked linearization is not the cause. It never comes closer than 78 % to the steady adjoint.
  - With a plain mass matrix `∫ψ·v` instead of VA's stabilized `m_adj` it grows faster (~60× every 2 units at `dt = 1`). So the growing mode is in the steady adjoint operator (`equations_adjoint(…, :steady)`): marched in time, it has modes that grow where the primal's decay. Not diagnosed further.
  - The steady adjoint is one direct solve and is not affected.
- **`iterate_fd` with the unsteady primal failed** (fixed): it passes the file name `FD/FD_i`, and the unsteady primal wrote `Results_unsteady_primal/FD/…` without creating the subdirectory. The unsteady primal and both adjoints now create the directory of the file name.
- **Side effects worked around in `figure_case.jl`, not fixed** (phase 1 removes both with `AdjFEProblem`): the unsteady adjoint overwrites the primal `uh` (Bugs, above), and leaves `:wall_shear_corr` in `am.params`, where `compute_gradient` uses it for every later gradient on that model, steady ones included.
- **SVMS changed during the session:** it committed its phase 2, and its phase 4 (`FieldsHDF5.jl`, with the new dependency SHA) was in progress in its working tree, so VA needed `Pkg.resolve()`. VA follows SVMS's working tree through the path source.
  - Rechecked later on 2026-12-16, at SVMS `c095636` (phases 4 and 5 committed; only CI and docs files uncommitted): VA loads after `Pkg.resolve()`. The SVMS code VA calls (equations, stabilization, accessors) is unchanged since the first reference was recorded, and all tests passed, including the reference check of the time (since removed, see Tests and validation).
- **Gmsh 4.15 (decided with the owner, 2026-12-16).** `gmsh_jll = "=4.13.1"` → `"~4.15"`, the compat of AG; it resolves to 4.15.4 (Gmsh reports 4.15.2). **The previous version was 4.13.1**: go back to it if Gmsh gives trouble (meshing, GridapGmsh, the cluster).
  - VA's structured meshes (meshref 0.5 and 1) are the same as with 4.13.1: the same nodes and connectivity, with coordinates within 4e-15. The unstructured ones change slightly: 17326 → 17322 cells at meshref 0.5, 40752 → 40608 at meshref 1.
  - No inverted elements on any of the four meshes: Gmsh's `minSICN` is positive everywhere, with the same minimum and mean as on 4.13.1.
  - All 120 tests of the suite of the time passed, and the first reference numbers (since dropped) were reproduced at rtol 1e-8. The figure validation (`test/reference/figure_case.jl`) runs on 4.15.
  - The update also moved, in the local Manifest, `HDF5_jll` 1.14.3 → 2.3.0 (gmsh_jll 4.15 needs ≥ 1.14.6; HDF5.jl allows 2.x, and SVMS writes its results through it) and `OCCT_jll` 7.7.2 → 7.9.3.
  - Cluster: `gmsh_jll` 4.15 ships x86_64-linux-gnu binaries, like 4.13.1. Not tested on the cluster itself. As with every JLL, compute nodes without internet need the artifacts downloaded on the login node first.

### Phase 1: typed state, dead weight
- **`AdjFEProblem`** (decided 2026-12-16; replaces the `AdjointDomain` planned before) takes the place of `AirfoilModel.params::Dict`. It must work for serial and distributed models.
  - SVMS side (decided with the owner on 2026-12-16, SVMS phase 3): VA is distributed-only, and a serial run is one part (`with_debug` or `with_mpi`). SVMS has no serial `G_params`: delete the piracy (`src/Interfaces/VMSInterface.jl:8`) and use the distributed method. `rotation` stays internal to SVMS.
  ```julia
  struct AdjFEProblem{Tmodel,TU,TV,TP,TQ,TΩ,TdΩ,TΓ,TS}
      model::Tmodel
      U::TU; V::TV; P::TP; Q::TQ   # adjoint spaces, with the adjoint boundary conditions
      Ω::TΩ
      dΩ::TdΩ
      degree::Int                  # 2·order, as SVMS
      sides::TΓ                    # (Γ, dΓ, n) per wall tag
      stab_coeff::TS               # SVMS compute_stab_coeff(simcase, Ω, D); depends on the mesh only
  end
  AdjFEProblem(model, simcase)                 # phases 1–3, and the steady verification primal
  AdjFEProblem(problem::FEProblem, simcase)    # phase 4: shares SVMS's model, Ω, dΩ, degree
  ```
  - **Immutable:** a new design is a new mesh, so a new object; nothing inside is updated.
  - **Not SVMS's `FEProblem`:** its spaces are the primal's (transient trial spaces, primal BCs), and most of its other fields are time-loop and export state.
  - **No solution data inside:** `:uh`, `:ph`, `:UH`/`:PH` and `:wall_shear_corr` leave the struct. The solvers return them and the callers pass them as arguments. This also removes the path by which the unsteady adjoint overwrites the primal mean (`SolveAdjoint.jl:164`). The in-RAM `UH`/`PH` themselves stay until phase 5.
  - `:reffe` and `:VV0` (set in `SolvePrimal.jl:177-178`) become fields only if the mesh motion or the sensitivity still needs them after phase 3.
  - **Sides in phase 1:** VA's own meshes carry only the tag `airfoil`, so `sides` holds that one tag, with today's normal sign (`GridapInterface.jl:45`). `airfoil_top`, `airfoil_bottom` and `airfoil_base` come with the AG meshes in phase 2. The type must not assume a fixed number of sides.
  - The constructor from `FEProblem` needs SVMS's `GivenModel` (SVMS phase 2), so it waits for phase 4.
- **`AdjointSolverParameters`** (decided 2026-12-16): VA's own solver settings. SVMS's `SolverParameters` goes to the primal only, because VA reads two of its fields with other meanings:

  | Field | In SVMS | In VA today |
  |---|---|---|
  | `M` | cap on the inner iterations per time step | `.vtu` output interval (`SolvePrimal.jl:274`, `SolveAdjoint.jl:115`) |
  | `matrix_freq_update` | matrix rebuild interval | the same, and also the steady primal's Picard count (`SolvePrimal.jl:187-188`) |
  | `petsc_options` | `vel_`/`pres_` segregated solvers | the `:petsc` backend on the coupled system (`LinearSolverBackends.jl:101`) |

  - Fields: `linear_backend` (moved from `AdjSolver`), `petsc_options` (`adj_` prefixes), `matrix_freq_update` (adjoint chunk length), `transient_steps` (was `AdjSolver.adj_transient_steps`).
  - `θ` is **not** duplicated: the adjoint reads it from `SolverParameters`, so it cannot drift from the primal.
  - The `.vtu` interval comes from `ExportParameters.vtu_interval`. VA stops reading `M`.
  - The Picard count is the steady verification primal's own setting (`picard_iters`, with its own default).
  - `AdjSolver` keeps the optimization and mesh-motion settings.
  - In phase 4, SVMS's `snapshot_interval` is set from the adjoint's `matrix_freq_update`, not the primal's.
  - Watch: `examples/CYL_u.jl` sets `M=1` for output. Passed to SVMS, it would cap the inner iterations at 2 per step.
- Type `AdjSolution` and `SharedCache` (`src/ParametersAdj/ParamsCore.jl:224`, `src/IteratorTools/NLOptLoop.jl:78`). Replace the abstract `Function` and `Real` fields with type parameters.
- **Delete:**
  - the dependencies listed above, plus `gmsh_jll` and Gmsh once phase 2 lands;
  - the CUDSS extension;
  - `verifykey` and `updatekey` (`src/Interfaces/ParamsInterfaces.jl`);
  - the commented-out include `SolveDirectDifferentiation.jl` (`src/IncompressibleSolvers/IncompressibleSolvers.jl:44-46`);
  - `frozen-tau-verification-brief.md` and the duplicate `n0012.csv` at the root, after checking with the owner;
  - or fix the stale examples, or move them to `examples/legacy/`.
- **Add:** GridapDistributed, PartitionedArrays, MPI, HDF5, AirfoilGmsh.
  - **Name clash (found 2026-12-11):** AG exports `create_msh(geo; ...)`, and VA defines its own `create_msh(am::AirfoilMesh, ...)` until phase 2. In Julia 1.12 VA's definition silently shadows the `using AirfoilGmsh` import (no error), but a user with `using VMSAdjoint, AirfoilGmsh` gets an ambiguity. Until phase 2, load AG with `import AirfoilGmsh` and call `AirfoilGmsh.create_msh`.
  - **Gmsh version:** no clash any more. AG requires `gmsh_jll ~4.15` (AG `587688f`), and VA moved to `~4.15` in phase 0 (see the phase 0 notes), so AG can be added here.
- **Exit:** tests pass, and `test/reference/figure_case.jl` still reproduces the reference figure.

### Phase 2: geometry from AT and AG
- **Delete:**
  - `src/Interfaces/GmshInterfaceUnified.jl`, `GmshStructured.jl`, `GmshUnstructured.jl`;
  - `MeshSize`, `AirfoilMesh{S}`, `rotate_points`, `find_origin_idx`;
  - `get_nodes_idx`, `uniqueidx`, `remove_outliers_from_curve`, `_visualization_grid`, `_point_data`;
  - `get_aerodynamic_features` (Cp/Cf), `AirfoilScalar`, `AirfoilNormals`;
  - `compute_airfoil_forces` (use SVMS `wall_force`).
- **Baseline mesh:** on rank 0, `AirfoilGmsh.create_geofile(design; dir, name)` plus `create_msh`; then SVMS `distribute_serial_model`. Use the AG options that match VA's current meshes (AG phase 6 records them).
- **Designs:** AT interface v2 (`design_parameters`, `with_design_parameters`, `airfoil_points`, `design_frame`, `default_bounds`, `surface_velocity`).
  - Delete `bounds_w` (`NLOptLoop.jl:39,57`), the CST/RBF methods of `regularize_airfoil` where AT covers them, and the `CSTweights` shift hack.
- **Names that duplicate AT/AG (checked 2026-12-11; delete VA's in this phase):**
  - `chordwise_interpolant` (`src/Interfaces/MeshMotion.jl:48`): AT exports the same function (ported in AT phase 4). VA's local definition shadows AT's import; use AT's.
  - `export thickness_penalty` (`src/IteratorTools/IteratorTools.jl:25`) is stale: VA defines no such function, so the export re-exports AT's `thickness_penalty(ap; min_thickness, weight)`. Replace `thickness_penalty_default` (`ParamsCore.jl:81`) and the `thickness_penalty::Function` field with AT's function, evaluated on `airfoil_points(d)` in the design frame: this also fixes the AoA bug above (penalty on rotated mesh nodes).
  - `AirfoilMesh{S}` and `MeshSize` (VA's mesh recipe) go, replaced by AG's option structs (`DomainInfo`, `DomainMeshDivisions`, `BoundaryLayer`, `HybridSizes`). AG's internal airfoil-for-the-.geo struct is named `GeoAirfoil` (not `MeshAirfoil`) so it is not confused with `AirfoilMesh` meanwhile.
  - `AirfoilPoints` is AT's, the one airfoil type of AT, AG (re-exported) and VA (`AirfoilModel.ap`). Never define another.
- **Exit:** the steady reference gradient is reproduced on an AG mesh, to discretization differences. Document the differences: a different mesh means a different gradient. The comparison on the same mesh comes in phase 3.

### Phase 3: per-side analytic gradient
- **Gradient:** `dJ/dw_i = (1/C∞) Σ_s ∫_{Γ_s} ν S (V_i^s · n) dΓ`, with s ∈ {top, bottom, base}:
  - `Γ_s = BoundaryTriangulation(model, tags = "airfoil_$s")`;
  - `V_i^s` is AT's `surface_velocity(d, i, s)`, mapped into the mesh frame with `design_frame(d)` (AoA included), as a `CellField` on Γ_s;
  - `S` is today's wall-shear term: `tangential_normal_derivative` (`SolvePrimal.jl:45`) for the steady case, and the accumulated correlation for the unsteady one (phase 5).
- **Replaces:**
  - `iterate_perturbation` (`NLOptLoop.jl:160`), which runs one mesh motion or one remesh **per parameter**;
  - `deformation_normal_field` for CST and RBF (`src/IteratorTools/Sensitivity.jl:55-99`).

  One mesh motion per design update is enough.
- **Mesh motion data** per tag (`MeshMotion.jl:182-230`): `airfoil_top` → `V^top`, `airfoil_bottom` → `V^bottom`, `airfoil_base` → `V^base`, far field → 0. Delete `airfoil_surface_displacement`'s nearest-surface lookup (`MeshMotion.jl:86-101`).
- **Thickness penalty:** computed in design space with AT's `thickness_penalty` and ForwardDiff on `w`, instead of `compute_∇penalty`'s finite difference between meshes (`Sensitivity.jl:141`). Later, use NLopt constraints (MMA/SLSQP) instead of a penalty.
- **The three morphing methods compared** (added 2026-12-16, at the owner's request). The steady gradient of the figure case (`test/reference/figure_case.jl`), computed for each of AT's designs, for the docs (At release, below):
  - **Designs**, on the NACA 0012 of `n0012.csv`:
    - RBF: the figure's 20 + 20 control points, with AT v2's parameters (cardinal functions), drawn next to the figure's single-bump line (phase 0, RBF parameter meaning).
    - Hicks-Henne: `HicksHenneDesign(ap0, h, h; t = 3)`, 20 + 20 bumps peaking at the figure's stations `LinRange(0.05, 0.95, 20)`, so the plot lines up with the RBF one. Also a smaller set on AT's cosine peaks (`hicks_henne_peaks`).
      - Like the figure's RBF line, a HH parameter is a single bump, not a cardinal function.
      - The bumps are much wider: at `h = 0.5` the bump is `sin³(πx)`, which spans the whole chord, half width 0.21 at half height, against the RBF support of 0.15. Expect a smoother curve, not the figure's values, and nearly collinear neighbouring parameters.
    - CST: `CSTDesign(ap0, 10)`, 10 + 10 weights, the order of AT's NACA 0012 fit test (error < 1e-4). Its baseline is the fit, not `ap0`; the gradient uses the CST velocities `C(x)·Bᵢ(x)` on the `n0012.csv` mesh and ignores the fit error.
  - **Cost: one primal and two adjoints serve all three designs.** Every gradient is the same surface sensitivity S projected on that design's `V_i·n`. Per parameter, this costs one surface integral after phase 3, or one mesh motion today.
  - **It can run before phase 3**, on the mesh-motion path: `perturbed_airfoil_model` with `mesh_motion = true` works for any AT design (through `perturb_DesignParameter`), and `dh·n/δ` needs nothing design-specific. It cannot use the figure's RBF path, because there is no HH `deformation_normal_field`.
  - **FD check per design** on a few parameters (near the LE, at mid-chord, near the TE, on each side), with central differences on the deformed baseline mesh. Watch the parameters near the LE (the first CST weights, the first HH bumps and RBF stations): on a coarse LE, FD and the adjoint already disagree (phase 0, open).
  - **Steady only**, until the unsteady adjoint stops diverging (phase 0).
  - **Output**, as for the figure case: run by hand, not by `Pkg.test()`. A script in `test/reference/` writes `morphing_<design>.csv` and one figure with a panel per design.
    - CSV columns: `i, side, x, dCD, dCL`, plus FD where computed.
    - `x` is the RBF station, the HH peak, or for CST the maximum of `C·Bᵢ`.
- **Exit:**
  - On the same mesh, the per-side analytic gradient equals today's `(dh·n)/δ` mesh-motion gradient (`Sensitivity.jl:46`), parameter by parameter: on Γ, the mesh displacement *is* the prescribed surface displacement.
  - The morphing comparison is recorded for CST, HH and RBF.

### Phase 4: SVMS as the primal
- Per design:
  1. deform the model;
  2. call SVMS `setup_case(simcase with GivenModel(model), distribute)` and `solve_case`, warm-started with `InitialParameters(fields = previous_dir)`;
  3. take `(uh_avg, ph_avg)` from the returned fields, and the snapshots from `FieldSeries(dir, problem)`.
- **Adjoint BCs match SVMS's primal:** full Dirichlet on `limits` (today `SolveAdjoint.jl:38-48` masks u_y only). The adjoint velocity is Dirichlet on `airfoil`, `outlet` and `limits`; the pressure on `inlet`, as today.
- τ comes from SVMS (`momentum_stabilization`, `continuity_stabilization`), so it is one formula for both packages.
- **VMS2 adjoint term on the right-hand side** (added 2026-12-16, at the owner's request):
  ```latex
  2\int_{\Omega}\tau_{M}^{2}\,\Rma\cdot\left[\nabla(\va)\cdot\Rm\right]\mathrm{d}\Omega
  ```
  - Reading, to confirm with the owner: `\Rma` is the adjoint momentum residual (`Rmadj` in `src/Equations/AdjointEquations.jl:14`), `\va` the adjoint test function, `\Rm` the primal momentum residual. VA's adjoint has no VMS2 term today: only Galerkin, SUPG/PSPG and VMS1 (`AdjointEquations.jl:36-46`).
  - **Counterpart of SVMS's optional VMS2 term.** SVMS adds `∫ ∇(v) ⊙ (τm Rm ⊗ τm Rm)` explicitly, on the right-hand side, only with `VMS(order; reynolds_stress = true)` (default off; `vms2_rhs`, `StabilizedEquations.jl:115`). Include the adjoint term exactly when the primal does (`has_reynolds_stress`), and off otherwise.
  - `\Rm` is SVMS's `momentum_residual`, `(u − u_prev)/Δt + (u·∇)u + ∇p` (`StabilizedEquations.jl:126`), with τ from SVMS.
    - Steady adjoint on the mean flow: the time term is zero.
    - Windowed adjoint: snapshot k alone does not give `u_prev`. Either `snapshot_interval = 1`, or SVMS also stores the previous step with each snapshot. Decide before phase 5.
  - **Explicit:** it uses the previous adjoint iterate or step, as SVMS does for the primal. The windowed adjoint lags it by one step. The steady adjoint, a single linear solve today, becomes a fixed-point loop; with a direct solver the factorization is reused, so the extra solves are cheap.
  - Check the index order against the linearization of SVMS's `vms2_rhs` before coding it: in Gridap, `∇(v)⋅R` contracts the component index of `v`, `(∇v)ᵢⱼ = ∂ᵢvⱼ`.
  - It changes the gradient, so it is off whenever a phase compares against the reference figure. Verify it with finite differences (`iterate_fd`) on a case with `reynolds_stress = true`.
  - It does not make the adjoint the exact transpose of the stabilized primal.
  - `papers/review/Corrections_main.md` item H1 removes VMS2 and its adjoint term (Eq. 32) from the paper, because the solver did not include it. If this term is used for results, H1 must be revisited.
- **One PETSc context** for the whole optimization: `GridapPETSc.with` around the loop, with every prefix in one options string. SVMS skips its own `with` (SVMS phase 3, done): it adds its case's `petsc_options` (`vel_`/`pres_`) to the options database, destroys its own PETSc objects at the end, and leaves PETSc initialized. VA's string needs only VA's prefixes.
- **Separate-job mode:** VA writes `design.h5` (`w`, the baseline mesh hash), and the deformation is recomputed deterministically.
- Keep the steady coupled primal (`solve_inc_primal_steady`, `SolvePrimal.jl:186`) for verification. Delete `solve_inc_primal_unsteady` (:272) and `time_average_fields` (:369).

### Phase 5: parallelize
- **Mesh motion:**
  - assemble and solve the stiffened Laplacian on the distributed model, with PETSc `-mesh_ksp_type cg -mesh_pc_type gamg`;
  - `deform_model` becomes a `map` over `local_views(model)` and the consistent displacement: new local `UnstructuredDiscreteModel`s that keep each part's face labeling, wrapped in `GridapDistributed.GenericDistributedDiscreteModel(models, get_cell_gids(model))`;
  - quality checks: global reductions, and failures raised collectively (reduce a flag first);
  - delete `node_ordered_dofs_check`.
- **Field access:** `get_free_dof_values`, `copy!`, `consistent!`. No `.free_values` anywhere.
- **Windowed adjoint:**
  - march backward over the chunks with `march_frozen_theta` (`src/IncompressibleSolvers/TransientSolve.jl:60`), linearized on snapshot k read from `FieldSeries`; no `UH`/`PH` in RAM;
  - fix the `copyto!` bug (`SolveAdjoint.jl:164`) and the `(:steady, :unsteady)` KeyError.
- **Gradient accumulation:**
  - delete `store_wall_shear_correlation!` (`SolveAdjoint.jl:247-294`);
  - at each adjoint step, add `Δt · ∫_{Γ_s} ν (∂ₙᵗu · ∂ₙᵗψ)(V_i^s·n)` for every i into a local N-vector, then do **one** allreduce at the end of the window;
  - with SVMS's `snapshot_interval = matrix_freq_update` the primal is sampled once per chunk; with `snapshot_interval = 1`, at every step.
- **I/O and logs:** Gmsh, `mkpath`, file writes and `@info` only where `i_am_main` (PartitionedArrays). Results through SVMS's HDF5; the per-iteration history (`w`, J, gradient, CD, CL) is written by MAIN as HDF5 or CSV.
- **Optimizer:**
  - NLopt runs on every rank on identical, allreduced values, and rank 0 broadcasts `w` at every evaluation as a guard;
  - add stopping criteria (`xtol_rel`, `ftol_rel`, `maxeval`) and return `(minf, minx, ret)`.

### Phase 6: coupled adjoint solvers (PETSc)
1. **Direct, first:** `-adj_ksp_type preonly -adj_pc_type lu -adj_pc_factor_mat_solver_type mumps`.
   - The matrix is frozen over each chunk, so the factorization is reused for `matrix_freq_update` solves (one `numerical_setup` per chunk).
   - Check that MUMPS is available: GridapPETSc's own Darcy test skips without it. On the cluster, use the system PETSc with MUMPS and hypre through `JULIA_PETSC_LIBRARY`.
2. **Iterative:** the existing `:block` backend (`LinearSolverBackends.jl:131-172`: GridapSolvers FGMRES plus `BlockTriangularSolver`, with the Schur approximation `τ∫∇p∇q + (1/ν)∫pq`), with PETSc blocks:
   - velocity: `-adjvel_pc_type asm -adjvel_sub_pc_type ilu`; at 4 ranks SVMS measured ASM 4× faster than GAMG;
   - Schur: `-adjpres_pc_type gamg`, or hypre on the cluster;
   - preconditioner setup once per chunk.
3. **Optional:** native `PCFIELDSPLIT` with Schur (`-pc_fieldsplit_schur_fact_type upper -pc_fieldsplit_schur_precondition selfp`).
   - It needs explicit index sets, because PSPG makes the pressure block nonzero and `detect_saddle_point` fails.
   - GridapPETSc wraps `KSPSolveTranspose` but **not** `PCFieldSplitSetIS`, so this needs a small `ccall` wrapper.
4. **Verification idea for small cases:** the exact discrete Jacobian via GridapDistributed's `Autodiff.jl` plus `KSPSolveTranspose`, to measure how far the hand-derived adjoint is from the discrete transpose.

### At release: README and docs (draft, 2026-12-11)
- **Related packages:** a short section in the README and on the docs home page: built on SegregatedVMSSolver (the flow solve), AirfoilGmsh (meshes) and AirfoilTools (designs). Link to the full list in SegregatedVMSSolver's README (draft in `../SegregatedVMSSolver.jl/INTEGRATION.md`, phase 6).
- **Shape parametrizations** (added 2026-12-16, at the owner's request): a docs page saying the geometry can be perturbed with Hicks-Henne bumps, RBF or CST, AT's three designs.
  - All three go through one interface (`design_parameters`, `with_design_parameters`, `surface_velocity`), so VA's gradient code is the same for all three.
  - For each design, say what one parameter is:
    - HH: the amplitude of one bump;
    - RBF: the displacement of one control station, which moves the surface by its cardinal function;
    - CST: one Bernstein weight.
  - For each design, say what stays fixed: the LE and TE points for all three, and the TE thickness `dz` for CST.
  - Show the morphing figure of phase 3. Gradients of different designs cannot be compared value by value, because their parameters differ.

## Long term: inverse design (target Cp)

Noted 2026-12-16. **Very long term, not part of phases 0–6**: no phase changes for it.

The objective would be, for example, `J = ½ Σ_s ∫_{Γ_s} (Cp − Cp_target)² ds`, with the target given per side against x/c. Compared with the force objective:
- `J` needs the surface distribution, not only CD and CL;
- the adjoint boundary condition on the airfoil varies along the surface (normal direction, proportional to `Cp − Cp_target`), instead of one constant vector;
- the gradient gains terms (surface length, the pressure sampled on the moved surface, where the target is read), so the phase 3 integral alone is not enough;
- it needs the side tags, and Cp as a field from SVMS (Cp stays computed only there).

A first test: take the Cp of a known shape as the target and recover that shape.

## Verification (each phase's exit, plus)

1. Taylor or finite-difference test of the steady adjoint gradient on the coupled steady case (serial, `src/IteratorTools/FDTools.jl`).
2. The same gradient with `with_debug` on 4 parts and with `mpiexec -n 4`: equal to the serial one within 1e-10 relative (MUMPS).
3. Serial and distributed mesh motion give identical node coordinates.
4. The windowed adjoint with `snapshot_interval = 1` reproduces the recorded unsteady reference (phase 0) on the same case, before the in-RAM path is deleted.
5. SVMS then VA as two separate jobs, through the files, gives the same gradient as in-process.
6. The per-side analytic gradient equals the `(dh·n)/δ` gradient on the baseline mesh (phase 3 exit).
7. For CST, HH and RBF, the steady adjoint gradient of the figure case agrees with central FD near the LE, at mid-chord and near the TE of each side (phase 3, morphing methods).
