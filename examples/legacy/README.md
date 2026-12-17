# Legacy examples

Kept for reference, not maintained: these scripts use APIs that VMSAdjoint no
longer has, and do not run as they are. Among them:

- VA's own meshes: `AirfoilMesh{Structured}` / `AirfoilMesh{Unstructured}`,
  `MeshSize`, `generate_model`, `create_msh`. VA meshes with AirfoilGmsh now:
  `AirfoilMesh(DomainInfo(...), BoundaryLayer(...), ...)` and
  `AirfoilModel(design, case)`;
- `get_airfoil_coordinates`, `CSTweights`, `get_DesignParameters` and the
  CST penalty gradient of `Test_grad_penalty.jl` (formerly in `test/`), from
  AirfoilTools v1 and VA's old penalty;
- `AdjSolver` options that were removed (`αg`, `scaled`, `linear_backend`,
  which moved to `AdjointSolverParameters`);
- the `AirfoilPoints(xu, xl, yu, yl)` argument order of AirfoilTools v1
  (v2 takes `AirfoilPoints(xu, yu, xl, yl)`);
- results read from JLD2 files, which VMSAdjoint no longer writes;
- undefined variables.

The maintained examples are in `examples/`, and the steady workflow is
`test/steady_workflow.jl`, written as an example.
