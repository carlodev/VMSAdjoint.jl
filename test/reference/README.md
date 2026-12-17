# Validation against the reference figure

`figure_case.jl` reproduces the owner's validated figure: the gradient of CD
and CL of a NACA 0012 with respect to 20 + 20 RBF control points, where the
adjoint gradient matched finite differences. It is run by hand, not by
`Pkg.test()`, which only checks that the steady workflow runs
(`test/steady_workflow.jl`, written as an example).

    julia +1.12.6 --startup-file=no --project=. test/reference/figure_case.jl [steady] [unsteady]

With no argument it runs both, about 45 minutes on one core, and writes
`figure_steady.csv`, `figure_unsteady.csv` (`i, side, x, dCD, dCL`, with CD
and CL in the first line) and `figure.png` next to the script.

## The case

The setup of `examples/EX_Sensitivity_MeshTypes_Robustness.jl`, which produced
the figure:

| | |
|---|---|
| Airfoil | NACA 0012 from `examples/n0012.csv`, read with `closing_tol = 0` (open blunt trailing edge, as the Gmsh recipes expect) |
| Flow | AoA 2.5°, Re 1000, 2D |
| Mesh | unstructured triangles with a boundary layer (`BL_fl = 1e-4`, `BL_tt = 0.01`), `meshref = 1`, `H = Lback = 3` |
| Discretization | VMS(2), quadratic elements; `dt = 0.05` in the stabilization |
| Design | RBF, 20 control points per side at `x ∈ [0.05, 0.95]`, `RBF_CP4` with support 0.15. Parameters 1–20 upper, 21–40 lower; +w moves the surface up |
| Steady | Picard to rel Δ ≤ 1e-6, steady adjoint |
| Unsteady | backward Euler, `dt = 0.05`, `t ∈ [0, 10]`, matrix rebuilt every 4 steps, averaged over `t ∈ [8, 10]`; unsteady adjoint over the same window, minus its 10 start-up steps |
| Adjoints | one for CD (boundary value `[-1, 0]`), one for CL (`[0, -1]`) |
| Gradient | RBF path: `δβ = ±φᵢ`, the vertical displacement of a single RBF bump centred on control point i |

## The RBF parameter changed meaning in AirfoilTools v2

The figure, and the RBF path above, treat parameter i as a single bump φᵢ.
AirfoilTools v2's `RBFDesign` is de Boer's RBF interpolation instead: moving
control station i moves the surface by the cardinal function, exactly 1 at its
own station and 0 at the other control stations, the LE and the TE. With the
figure's spacing (0.047) smaller than the support (0.15) the two differ: the
cardinal function is narrower and oscillates. So:

- this validation checks the primal and adjoint fields against the figure,
  with the figure's definition of the parameter;
- the gradient with respect to AirfoilTools v2's parameters is the
  mesh-motion path (`dh·n/δ`, the displacement actually applied), or
  `surface_velocity(d, i, side)` from AirfoilTools (phase 3). On this mesh the
  mesh-motion normal velocity matches the exact one of the AirfoilTools
  perturbation within 1 %.

## Results

_Filled in from the run of 2026-12-16 (below)._
