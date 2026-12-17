# Legacy examples

Kept for reference, not maintained: these scripts use APIs that VMSAdjoint no
longer has, and do not run as they are. Among them:

- `AirfoilMesh(AoA=…, meshref=…)` or `AirfoilMesh` without its `Structured` /
  `Unstructured` parameter;
- `AdjSolver` options that were removed (`αg`, `scaled`, `linear_backend`,
  which moved to `AdjointSolverParameters`);
- the `AirfoilPoints(xu, xl, yu, yl)` argument order of AirfoilTools v1
  (v2 takes `AirfoilPoints(xu, yu, xl, yl)`);
- results read from JLD2 files, which VMSAdjoint no longer writes;
- undefined variables.

The maintained examples are in `examples/`, and the steady workflow is
`test/steady_workflow.jl`, written as an example.
