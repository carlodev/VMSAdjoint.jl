# Validation against the reference figure

`figure_case.jl` reproduces the owner's validated figure: the gradient of CD
and CL of a NACA 0012 with respect to 20 + 20 RBF control points, where the
adjoint gradient matched finite differences. It is run by hand, not by
`Pkg.test()`, which only checks that the steady workflow runs
(`test/steady_workflow.jl`, written as an example).

    julia +1.12.6 --startup-file=no --project=. test/reference/figure_case.jl [steady] [unsteady]

With no argument it runs both. Each mode writes `figure_<mode>.csv`
(`i, side, x, dCD, dCL`, with CD and CL in the first line) next to the script
when it finishes; `figure.png` is then drawn from the CSVs that exist, so one
mode can be rerun alone. On one core the steady mode takes about 8 minutes,
the unsteady one about an hour.

Gmsh's unstructured meshes are not deterministic: the same case meshed twice
gives a few nodes more or less (14315–14321 here), which moves the gradient by
about 1 % (CD) and 4 % (CL), mostly at the trailing edge. The script therefore
meshes once, keeps the mesh as `figure_mesh.msh`, and every mode and every later
run reuses it. Delete the file to remesh.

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
| Unsteady | backward Euler, `dt = 0.05`, `t ∈ [0, 19]`, matrix rebuilt every 4 steps, averaged over `t ∈ [10, 13]`; the unsteady adjoint marches back from `t = 19`, and its wall-shear correlation is averaged over the same window (below) |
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

## Time window of the unsteady run

The example's window (`tF = 10`, averaged over `t ∈ [8, 10]`) is too short
for the unsteady adjoint, and the gradient it gives is far from the steady one
(CL gradient 75 % off, CD 44 %; the upper-side CL gradient is flat). A run that
kept the whole history (2026-12-17) shows why:

- The primal settles slowly from its impulsive start. CL averaged over
  `t ∈ [2, 4]`, `[4, 6]`, `[6, 8]`, `[8, 10]`: 0.168, 0.152, 0.140, 0.136
  (steady 0.1350).
- The adjoint marches backward from `tF` with a zero terminal condition, and
  adjoint time τ = tF − t is linearized about the primal at `t`. It does not
  grow without bound on this case (VMS(2), `dt = 0.05`), unlike the 4 + 4
  structured VMS(1) case in `INTEGRATION.md`, but it settles slowly near the
  wall, where the gradient comes from (Results).
- With `tF = 10` the window `t ∈ [8, 10]` is τ ∈ [0.5, 2]: the CL adjoint has
  barely started. Later τ means earlier `t`, where the primal has not settled:
  the closest window, τ ∈ [6, 8], is still 18 % off for both gradients.

`figure_case.jl` therefore runs the unsteady mode to `tF = 19` and averages
over `t ∈ [10, 13]`: the primal has settled there, and the adjoint has had
τ ∈ [6, 9] to develop, enough for the shape of the gradient but not yet its
magnitude (Results).

## Results

Run of 2026-12-17, both modes on the same `figure_mesh.msh`:

| | CD | CL |
|---|---|---|
| steady | 0.121914 | 0.134826 |
| unsteady, mean over t ∈ [10, 13] | 0.121938 | 0.134877 |

- **Steady:** reproduces the adjoint line of the reference figure on both
  sides (`figure.png`, `figure_steady.csv`).
- **Unsteady:** the primal agrees with the steady one to 0.04 %. The gradient
  has the shape of the figure, but is smaller in magnitude: 9 % from the
  steady one for CL, 20 % for CD (5–24 % per parameter).
- **That gap is the adjoint not having settled, not an error.** Linearized
  about the steady flow and marched to τ = 40, the unsteady adjoint converges
  to the steady adjoint, and the gradient from it to the steady gradient:

  | τ window | CD gradient vs steady | CL gradient vs steady |
  |---|---|---|
  | [5, 6] | 25 % | 16 % |
  | [8, 9] | 17 % | 8 % |
  | [12, 13] | 8.3 % | 3.1 % |
  | [20, 21] | 1.7 % | 0.5 % |
  | [30, 31] | 0.33 % | 0.05 % |
  | [39, 40] | 0.06 % | 0.008 % |

  The error falls about ×2.3 every 5 units of τ: the near-wall adjoint, which
  sets the gradient, relaxes on the viscous time scale (δ²/ν ≈ 10 at
  Re 1000 for δ ≈ 0.1). The run above sits on this curve (τ ∈ [6, 9]).
- To bring the unsteady gradient within about 2 % of the steady one, the
  window needs τ ≳ 20 after the primal has settled, e.g. `tF = 33` with
  `t ∈ [10, 13]`: about twice the cost. Not run; the checks here ask for a
  working workflow and reasonable values, not precision.
