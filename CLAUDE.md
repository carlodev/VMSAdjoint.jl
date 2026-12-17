# VMSAdjoint

An integration refactor is in progress (planned 2026-12-10). VMSAdjoint becomes a fully MPI-parallel coupled-adjoint optimizer on top of SegregatedVMSSolver (primal), AirfoilTools (parametrization) and AirfoilGmsh (meshing).
- `INTEGRATION.md`: this package's phases. **Read it before changing code.**
- `INTEGRATION_PLAN.md`: the master plan for all four packages, including the per-rank HDF5 contract and the upper/lower side definition.

Hard rules:
- Upper and lower sides come only from the mesh tags `airfoil_top`, `airfoil_bottom`, `airfoil_base`. No geometric side classification.
- No JLD2 or serialized Julia objects for results; use SVMS's per-rank HDF5 files.
- File I/O, Gmsh and logging happen on MAIN only. Reductions are global, and errors are raised collectively.
- Julia 1.12.6 for all four packages: `julia = "1.12"` in `[compat]`, CI and local runs on 1.12.6.
- Phases 2–5 depend on work in the sibling repos (see `INTEGRATION.md`). Do not edit `../AirfoilTools`, `../AGmsh` or `../SegregatedVMSSolver.jl` from here.
- Never state that the adjoint stabilization terms are the exact transpose of the primal: they are not (`papers/review/Corrections_main.md`).
