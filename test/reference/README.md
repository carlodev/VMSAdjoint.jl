# The acceptance test: the reference figure

`figure_case.jl` reproduces the owner's validated figure: the gradient of CD
and CL of a NACA 0012 with respect to 20 + 20 RBF control points, where the
adjoint gradient matched finite differences. It is VMSAdjoint's acceptance
test:

- **CI, on every push:** `Pkg.test()` ends with it (`test/figure_test.jl`), in
  steady mode on the AirfoilGmsh mesh, about 3 minutes after the other tests.
  CI keeps the run's CSVs as the artifact `figure-runs`. A manual run of the
  workflow can add the unsteady mode (input `figure_modes`).
- **At the end of every phase:** both modes, by hand, and the picture is
  looked at:

      julia +1.12.6 --startup-file=no --project=. test/reference/figure_case.jl [steady] [unsteady] [--mesh=ag|va] [--out=DIR] [--update]

  With no mode it runs both, on the AirfoilGmsh mesh (`--mesh=va` stops with
  an error since phase 3: VA's mesh has no side tags, below). On one core the
  steady mode takes about 8 minutes, the unsteady one about an hour.

Each run is checked at two levels (`check_figure`):

| level | against | checks |
|---|---|---|
| baseline | the stored run on the same mesh, `figure_ag_<mode>.csv` | CD, CL and both gradients to `rtol = 1e-5`: the code reproduces it to round-off |
| reference | steady: the owner's figure, `figure_steady.csv` (VA's mesh); unsteady: the steady baseline, `figure_ag_steady.csv` (owner, 2026-12-19) | CD and CL within 2 %; no gradient component changes sign (those above 5 % of the largest); the gradient within 10 % in relative L2 |

The unsteady mode is checked against the steady baseline since 2026-12-19
(owner's decision): the figure's unsteady curve, `figure_unsteady.csv`, was made
with the adjoint's former u_y-only condition on `limits`, which kept the
unsteady adjoint from relaxing (Results, phase 4 correction). With the
corrected condition and the zero terminal condition (2026-12-19), the unsteady
gradient is 0.58 % (CD) and 1.44 % (CL) from the steady one (1.9 % and 5.5 %
before the terminal condition), and CD and CL are within 0.3 % and 1.5 % of the
steady ones (SVMS's primal, averaged, against Picard's). The figure's unsteady
curve is still drawn in `figure_check.png`, for comparison.

The reference is never rebaselined. A change that moves the gradient on
purpose (a phase changing the method) fails the baseline level; rerun with
`--update`, which writes the new baseline only if the reference level passes,
and record the change and its reason in "Baseline history" below.

The script writes each run to `DIR` (default: a new temporary folder) as
`run_<mesh>_<mode>.csv` (`i, side, x, dCD, dCL`, with CD and CL in the first
line), never over the stored CSVs, then draws `DIR/figure_check.png`: per mode,
the CL and CD gradient of the run against the reference (grey band) and the
baseline (dashed). `--update` also redraws `figure.png` from the stored CSVs.
The drawing (`plot_figure.jl`) runs in the default environment, which has
Plots; VMSAdjoint's does not.

Gmsh's unstructured meshes are not deterministic: the same case meshed twice
gives a few nodes more or less (14315–14321 here), which moves the gradient by
about 1 % (CD) and 4 % (CL), mostly at the trailing edge. The test therefore
uses two stored meshes, made once:

- `figure_mesh_ag.msh` (`--mesh=ag`, the default): the same mesh made with
  AirfoilGmsh (below), with the side groups. Deleting it remeshes it on the
  next run, which then needs `--update`.
- `figure_mesh.msh`: the mesh of the reference figure, made by VA's own Gmsh
  code before AirfoilGmsh replaced it. VA can no longer make it: keep it. It
  has only the group `airfoil`, no side tags, so the per-side gradient of
  phase 3 cannot run on it (sides never come from coordinates), and
  `--mesh=va` stops with an error. Its runs, `figure_<mode>.csv`, are the
  reference.

## Baseline history

| date | baseline | change |
|---|---|---|
| 2026-12-17 | `figure_ag_steady.csv`, `figure_ag_unsteady.csv` | first runs on the AirfoilGmsh mesh, phase 2 code (commit 338eef5) |
| 2026-12-17 | `figure_ag_steady.csv` | rerun from the stored mesh, same code. The first steady run had generated the mesh in the same process, and differed from every later run by up to 2.7e-6 (CL; dCL 1.8e-6 in L2). Later runs, read from the stored file, agree bit for bit, in `Pkg.test()` and from the command line. No change at the precision of the tables above |
| 2026-12-18 | `figure_ag_steady.csv`, `figure_ag_unsteady.csv` | phase 3, the per-side gradient: the figure's δβ = ±φᵢ is given per side tag (`SingleBumpRBF`), no longer by the sign of n_y in the mesh frame, and evaluated at the quadrature points instead of interpolated on P2. Steady: only parameters 1, 2, 21, 22 (≤ 0.66 %) and 39, 40 (dCL of 40: −1.3004 → −1.3317, 2.4 %) move by more than 4e-6; the old mask counted the base as lower. Unsteady: the same parameters, by the same amounts (dCL of 40: −1.1721 → −1.2005), with the primal unchanged. The reference level passes in both modes: 2.41 % / 8.79 % steady, 10.95 % / 8.48 % unsteady (CD / CL). Approved by the owner after checking the pictures (small differences, the same trend as phase 2). Written by copying the run CSVs of the final both-mode run (the same `write_figure_csv` as `--update`), and `figure.png` redrawn. This is the baseline later phases are compared against |
| 2026-12-18 | `figure_ag_steady.csv`, `figure_ag_unsteady.csv` | phase 4, SVMS as the primal. **Steady** (Picard primal): the adjoint now fixes the whole velocity on `limits`, as SVMS's primal does (until phase 3: u_y only); CD +0.013 %, CL +0.20 %, gradient components 0.1–0.6 %; reference level 2.49 % / 8.66 % (from 2.41 % / 8.79 %). **Unsteady:** SVMS's primal (VA's unsteady primal is deleted), averaged over t ∈ [10, 13], every step read back from its snapshots, and the same boundary condition: CD 0.121365 (+0.3 %), CL 0.136941 (+1.6 %, as SVMS's steady flow is from Picard's); the gradient is now 1.9 % (CD) / 5.5 % (CL) from the steady one, against 27.9 % / 11.0 % in phase 3, because the boundary condition was what slowed the unsteady adjoint's relaxation (Results, phase 4 correction). **The unsteady reference level fails** (23.65 % / 16.97 % against 15 %; coefficients and signs pass): the reference figure's unsteady curve has the old condition. Accepted by the owner after checking both pictures, against the rule that the reference level must pass; how the unsteady mode is checked from now on was left open, and decided on 2026-12-19: against the steady baseline (levels, above). Written by copying the run CSVs (byte for byte), and `figure.png` redrawn |
| 2026-12-20 | `figure_ag_unsteady.csv` | the unsteady adjoint's terminal condition: the backward march starts from ψ = 0 in the domain, with the force direction on the airfoil as its boundary condition (`adjoint_terminal_velocity`), instead of the airfoil's value in the whole domain (Results, terminal condition). The primal is unchanged: CD and CL equal to round-off (1e-15). The gradient moves by 1.72 % (CD) and 4.24 % (CL) in relative L2; the largest change of a component is 1.96 % / 3.16 % of the largest component; no component above 5 % of the largest changes sign. It is now 0.58 % / 1.44 % from the steady baseline, against 1.92 % / 5.48 %: the reference level passes (6/6), with more margin. The change decided by the owner on 2026-12-19; the rebaseline approved on 2026-12-20, after the frozen-flow measurement and the run. Written by copying the run CSV (byte for byte, the same `write_figure_csv` as `--update`), and `figure.png` redrawn. The steady baseline is untouched: the steady adjoint has no terminal condition |

## The case

The setup of `examples/EX_Sensitivity_MeshTypes_Robustness.jl`, which produced
the figure:

| | |
|---|---|
| Airfoil | NACA 0012 from `examples/n0012.csv`, read with `closing_tol = 0` (open blunt trailing edge, as the Gmsh recipes expect) |
| Flow | AoA 2.5°, Re 1000, 2D |
| Mesh | unstructured triangles with a boundary layer (`BL_fl = 1e-4`, `BL_tt = 0.01`), `meshref = 1`, `H = Lback = 3`; with AirfoilGmsh, below |
| Discretization | VMS(2), quadratic elements; `dt = 0.05` in the stabilization |
| Design | RBF, 20 control points per side at `x ∈ [0.05, 0.95]`, `RBF_CP4` with support 0.15. Parameters 1–20 upper, 21–40 lower; +w moves the surface up |
| Steady | Picard to rel Δ ≤ 1e-6, steady adjoint |
| Unsteady | backward Euler, `dt = 0.05`, `t ∈ [0, 19]`, matrix rebuilt every 4 steps, averaged over `t ∈ [10, 13]`; the unsteady adjoint marches back from `t = 19`, and the gradient pairs the primal and the adjoint at each step of the same window (below) |
| Adjoints | one for CD (boundary value `[-1, 0]`), one for CL (`[0, -1]`) |
| Gradient | the figure's parameter (`SingleBumpRBF`): a single RBF bump φᵢ centred on control point i moves the surface along the mesh y axis; the gradient takes `δβ = ±φᵢ`, the size of that move, not projected on the normal. Since phase 3 it is given on its side tag (`airfoil_top` for parameters 1–20, `airfoil_bottom` for 21–40, nothing on `airfoil_base`) and integrated per side like AirfoilTools' velocities; before, the side was the sign of `n_y` |

## The AirfoilGmsh mesh

`figure_mesh_options` in `figure_case.jl` makes VA's former mesh with
AirfoilGmsh (its README, "The meshes of VMSAdjoint"): triangles with a
boundary layer inside an unstructured far field (`DomainInfo(hybrid = true,
elements = :tri)`), `C = L = 3` chords, surface spacing 0.005 beyond
x = 0.07, `HybridSizes(farfield = 0.5, wake = 0.03, wake_length = 2,
wake_width = 0.3, curv_turn_deg = 5)`. The boundary layer is 0.01 thick,
growing by 1.12: AirfoilGmsh sets the first cell from the thickness, the
growth and the node count, and 24 nodes give 9.6e-5 against VA's 1e-4.

It has 29635 cells (15063 nodes in Gridap) against 27896 (14193) in
`figure_mesh.msh`, 6 % more, and the side groups `airfoil_top`,
`airfoil_bottom` and `airfoil_base`. The geometry differs at the trailing
edge: AirfoilGmsh keeps the blunt trailing edge of the points (x = 0.99942,
base 0.0027 high), where VA's mesh ended at (1, 0).

Steady run of 2026-12-17 (`figure_ag_steady.csv`), against the figure's
`figure_steady.csv`:

| | AirfoilGmsh mesh | VA mesh | difference |
|---|---|---|---|
| CD | 0.120963 | 0.121914 | −0.8 % |
| CL | 0.134713 | 0.134826 | −0.1 % |
| CD gradient (L2) | | | 2.3 %; 1.5 % without parameters 20 and 40 |
| CL gradient (L2) | | | 7.7 %; 2.5 % without parameters 20 and 40 |

Away from the trailing edge the two meshes agree to the noise between two
meshings of VA's own mesh (1 % and 4 %, above). The largest differences are at
the trailing-edge parameters 20 and 40 (CL: −0.31 against −0.20, −1.30
against −1.16), where that noise is largest too and where the geometry of the
two meshes differs.

Unsteady run of 2026-12-17 (`figure_ag_unsteady.csv`, 1 h), against
`figure_unsteady.csv`: CD = 0.120988 (−0.8 %), CL = 0.134764 (−0.1 %), the
shift of the steady run. The gradient differs more than the steady one: 11 %
(CD) and 7.5 % (CL; 4.6 % without parameters 20 and 40). The unsteady
gradient has not settled in adjoint time (τ ∈ [6, 9], "Time window of the
unsteady run"): on the AirfoilGmsh mesh it is 28 % (CD) and 11 % (CL) from its
steady gradient, against 20 % and 9 % on VA's mesh, so the meshes differ in how
far the adjoint has relaxed. The ratio of the two meshes' unsteady gradients
varies smoothly along the chord (CD on the upper side from 0.80 at the leading
edge to 1.16 near the trailing edge), with no jump where the side groups meet.

## The RBF parameter changed meaning in AirfoilTools v2

The figure, and the RBF path above, treat parameter i as a single bump φᵢ.
AirfoilTools v2's `RBFDesign` is de Boer's RBF interpolation instead: moving
control station i moves the surface by the cardinal function, exactly 1 at its
own station and 0 at the other control stations, the LE and the TE. With the
figure's spacing (0.047) smaller than the support (0.15) the two differ: the
cardinal function is narrower and oscillates. So:

- this validation checks the primal and adjoint fields against the figure,
  with the figure's definition of the parameter;
- the gradient with respect to AirfoilTools v2's parameters is
  `compute_gradient(am, rbfd, …)`, with `surface_velocity(d, i, side)` from
  AirfoilTools (phase 3); `mesh_motion_gradient` (`dh·n/δ`, the displacement
  actually applied) verifies it. On this mesh the mesh-motion normal velocity
  matches the exact one of the AirfoilTools perturbation within 1 %.

The two parameters also differ in direction and in projection:

| | the figure's parameter | AirfoilTools v2's parameter |
|---|---|---|
| shape | single bump φᵢ | cardinal function |
| direction of the move | the mesh y axis | perpendicular to the chord (vertical in the design frame), so rotated by the AoA from the y axis |
| `δβ` in the gradient | `±φᵢ`, the size of the move, on its side tag (`SingleBumpRBF`) | `V·n`, the normal component of the move |

The normal component of a vertical move is the move times `n_y`. On this
airfoil `n_y ≥ 0.96` for `x ≥ 0.05` and `≥ 0.99` for `x ≥ 0.1`, but 0.78 at
`x = 0.01` and 0 at the leading edge. So the direction (2.5° apart here) and
the projection change the gradient only near the nose, while the shape changes
it along the whole chord. The acceptance test keeps the figure's parameter.

## Time window of the unsteady run

The example's window (`tF = 10`, averaged over `t ∈ [8, 10]`) is too short
for the unsteady adjoint, and the gradient it gives is far from the steady one
(CL gradient 75 % off, CD 44 %; the upper-side CL gradient is flat). A run that
kept the whole history (2026-12-17) shows why:

- The primal settles slowly from its impulsive start. CL averaged over
  `t ∈ [2, 4]`, `[4, 6]`, `[6, 8]`, `[8, 10]`: 0.168, 0.152, 0.140, 0.136
  (steady 0.1350).
- The adjoint marches backward from `tF`, and adjoint time τ = tF − t is
  linearized about the primal at `t`. (This line said "with a zero terminal
  condition"; until 2026-12-19 the march started from the airfoil's value in
  the whole domain. Since then it starts from zero: below, after Results.) It does not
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

**Correction (phase 4, 2026-12-18): the slow relaxation came from the
adjoint's boundary condition on `limits`, not from the viscous time scale.**
Until phase 3 the adjoint fixed only u_y on `limits`, while the primal fixes
the whole velocity there. Phase 4 fixes the whole adjoint velocity on `limits`,
as SVMS's primal does. On the AirfoilGmsh mesh, the CD adjoint marched on the
frozen steady flow to τ ∈ [6, 9] (the window of `figure_case.jl`) gives a
gradient 27.6 % from the steady one with u_y only on `limits` (the phase 3
condition) and 1.9 % with the whole velocity fixed. The table above, and the
viscous explanation under it, belong to the old condition. The CL adjoint was
not tested alone; the phase 4 unsteady run (SVMS's primal, full Dirichlet on
`limits`) is 1.9 % (CD) and 5.5 % (CL) from the steady gradient, against
27.9 % and 11.0 % in phase 3. The reference figure's unsteady curve was made
with the old condition, 19.7 % / 9.2 % from its steady curve, so the unsteady
reference level failed: 23.7 % (CD) and 17.0 % (CL) against 15 %. Since
2026-12-19 (owner) the unsteady mode's reference is the steady baseline (the
table of levels above).

**Terminal condition (2026-12-19, owner): the unsteady adjoint starts from
zero.** Until then the march started from the airfoil's boundary value in the
whole domain; since then from ψ = 0 at every free DOF, with the boundary values
on the boundary (`adjoint_terminal_velocity`): the terminal condition of an
objective averaged in time. Measured first on the AirfoilGmsh mesh, with the
steady Picard flow frozen in time: there the adjoint must tend to the steady
one, so the gap to the steady gradient is the start-up transient alone.

| relative L2 gap to the steady gradient | CD, old start | CD, zero | CL, old start | CL, zero |
|---|---|---|---|---|
| τ ∈ [5, 6] | 4.15 % | 2.37 % | 25.9 % | 8.51 % |
| τ ∈ [8, 9] | 0.91 % | 0.24 % | 1.41 % | 0.69 % |
| τ ∈ [6, 9], the window of `figure_case.jl` | 1.86 % | 0.49 % | 5.45 % | 1.39 % |

The old start reproduces the 1.9 % of the phase 4 correction above. With the
zero start the transient over the window is about 4× smaller.

On the real case (SVMS's unsteady primal, `figure_case.jl unsteady`) the
gradient is now 0.58 % (CD) and 1.44 % (CL) from the steady baseline, against
1.92 % and 5.48 % with the old start; CD and CL do not change (the primal is
the same). Rebaselined (Baseline history, 2026-12-20).
