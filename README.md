<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg">
    <img alt="VMSAdjoint.jl" src="docs/src/assets/logo.svg" width="640">
  </picture>
</p>

**Documentation**

[![](https://img.shields.io/badge/docs-stable-blue.svg)](https://carlodev.github.io/VMSAdjoint.jl/stable/)
[![](https://img.shields.io/badge/docs-dev-blue.svg)](https://carlodev.github.io/VMSAdjoint.jl/dev/)
[![Build Status](https://github.com/carlodev/VMSAdjoint.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/carlodev/VMSAdjoint.jl/actions/workflows/CI.yml?query=branch%3Amain)

*Aerodynamic shape optimization of airfoils in Julia, with the adjoint of the Variational MultiScale (VMS) finite element method.*

![Magnitude of the adjoint velocity around an airfoil](docs/src/assets/uhadj.png)

## Introduction

VMSAdjoint.jl optimizes the shape of an airfoil in incompressible flow. For each design it solves the flow (the primal) and its adjoint with the finite element method, and gets the gradient of an objective `J(CD, CL)` with respect to all the design parameters as integrals over the airfoil surface. [NLopt](https://github.com/JuliaOpt/NLopt.jl) then updates the design.

The primal is solved by SegregatedVMSSolver.jl, the airfoil is parametrized with AirfoilTools.jl and meshed with AirfoilGmsh.jl (see [Ecosystem](#ecosystem)). The whole workflow runs in parallel with MPI.

## Installation

The package is not registered yet, and neither are the current versions of the packages it builds on. It needs Julia 1.12 (tested on 1.12.6). Clone the four repositories side by side, as the `[sources]` of [Project.toml](Project.toml) expect them:

```bash
git clone -b integration https://github.com/carlodev/VMSAdjoint.jl VMSAdjoint
git clone -b integration https://github.com/carlodev/SegregatedVMSSolver.jl SegregatedVMSSolver.jl
git clone -b integration https://github.com/carlodev/AirfoilTools.jl AirfoilTools
git clone -b integration https://github.com/carlodev/AirfoilGmsh.jl AGmsh
cd VMSAdjoint
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

The folder names matter. GridapPETSc is pinned to version 0.5.3 and must stay there.

Once the packages are released, it will be installable with:

```julia
using Pkg
Pkg.add(url="https://github.com/carlodev/VMSAdjoint.jl")
```

### Recommended software

- [ParaView](https://www.paraview.org/), free, to visualize the results (`.vtu`, `.pvtu` files).
- [Gmsh](https://gmsh.info/), free, to inspect the meshes. It is not needed to create them: AirfoilGmsh.jl comes with the Gmsh library.

## Quick start

The sensitivities of a NACA 0012 airfoil with the Variational MultiScale adjoint, and its optimization. Run from the root of the repository.

Load the packages:
```julia
using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef
```

Define the physical parameters of the simulation:
```julia
fname = "examples/n0012.csv" #file name with the coordinates to load
AoA = 2.5 #angle of attack, in degrees
Re = 1000 #Reynolds number
uin = [1.0,0.0] #inlet velocity
order = 2 #order of the elements
```

Define the parametrization of the airfoil. In this case we are using control points on the top and bottom surface of the airfoil. We define the x-coordinates of them, the y-coordinates are computed when we create the Design.

```julia
# closing_tol = 0 keeps the blunt trailing edge of the file open: the mesh has an airfoil_base
ap0 = AirfoilPoints(read_airfoil(fname)...; closing_tol=0)

#40 control points in total, 20 on the suction side, 20 on the pressure side
control_px = collect(LinRange(0.05,0.95,20))
control_points = ControlPoints(control_px,control_px)

R = 0.15 #support radius
RBFfun = RBFFunctionLocalSupport(RBF_CP4, R) #RBF_CP4 is the Radial Basis Function

rbfg = RBFGeometry(control_points,RBFfun)
rbfd = RBFDesign(rbfg, ap0)
```

Set up the flow case: discretization, mesh, time and solver parameters.
```julia

sprob = StabilizedProblem(VMS(order))

physicalp = PhysicalParameters(Re=Re, u_in=uin)
timep = TimeParameters(dt=0.05, tF=1.0, time_window=(0.8, 1.0)) #the time-window define the time-span for time-averaging

# The mesh, made with AirfoilGmsh: triangles with a boundary layer inside an
# unstructured far field (hybrid = true), 3 chords around the airfoil. A
# structured C-mesh is hybrid = false; elements = :quad or :tri (one element type
# per mesh, as Gridap needs). AirfoilGmsh's README, "The meshes of VMSAdjoint",
# gives the options of both. The upper and lower sides come from the mesh groups
# airfoil_top and airfoil_bottom.
meshinfo = AirfoilMesh(DomainInfo(dimension=2, AoA=AoA, C=3.0, L=3.0, elements=:tri, hybrid=true),
    DomainMeshDivisions(airfoil_top=DomainDivision(188, 1.0), airfoil_bottom=DomainDivision(188, 1.0)),   # spacing 0.005 beyond x = 0.07
    BoundaryLayer(H_levels=0.01, N_levels=24, G=1.12),   # first cell 1e-4 thick
    HybridSizes(farfield=0.5, wake=0.03))
meshp = MeshParameters((1,1), 2, meshinfo)
exportp = ExportParameters(vtu_interval=1, printinitial=true,printmodel=true,name_tags=["airfoil"], fieldexport=[["uh","ph","friction"]])

# SegregatedVMSSolver solves the primal: svms_petsc_options() are PETSc options of its
# velocity and pressure solves that work on these meshes (its defaults do not converge).
# matrix_freq_update is the unsteady adjoint's too: it updates its matrix as the primal
# does, every matrix_freq_update steps. So is θ, unless AdjointSolverParameters sets another
solverp = SolverParameters(θ=1.0, matrix_freq_update=4, petsc_options=svms_petsc_options())

# The primal starts as it would in SegregatedVMSSolver: at rest, unless InitialParameters
# says otherwise. Here, from the free stream in the whole domain
initialp = InitialParameters(u0=[uin; 0.0])

simparams = SimulationParameters(timep,physicalp,solverp,exportp,initialp)

airfoil_case = Airfoil(meshp,simparams,sprob)
```

Define the objective function. Its one argument is `[CD, CL]`; it can have any keywords. The boundary conditions of the adjoint follow from `-dJ/d[CD, CL]`.

```julia
function J(CDCL)
    CD,CL=CDCL
    return CD/CL
end
```

Define the adjoint solver. It has many options, see `AdjSolver` in [`ParamsCore.jl`](src/ParametersAdj/ParamsCore.jl).

VA's own solver settings (the PETSc options of the adjoint and of the mesh motion, the adjoint's start-up steps, its own `θ`, the Picard loop of the steady primal) are an `AdjointSolverParameters`.
The primal of every design is SegregatedVMSSolver's (`AdjSolver(primal = :svms)`, the default), warm-started from the previous design's fields; `primal = :picard` is VA's own steady primal, kept to verify gradients.
The adjoint's `.vtu` output is an `AdjointExportParameters`: the fields (`uh`, `ph`, `uhadj`, `phadj`) and the interval. The files go to `adjoint/` in the design's folder. Without them, the adjoint takes θ and the `.vtu` interval from the primal. The physical parameters, the time step and the time window are always the flow case's, shared by both.
```julia
adj_solver = AdjSolver(δ=0.0001, solverp=AdjointSolverParameters(θ=1.0),
    exportp=AdjointExportParameters(vtu_export=["uh", "ph", "uhadj", "phadj"], vtu_interval=10))

```

Solve the optimization problem. `(:unsteady, :steady)` means that the primal flow is solved as `unsteady`, and averaged over the time window, and the adjoint is solved as `steady` about that mean flow. `(:unsteady, :unsteady)` marches the adjoint backward over every time step of the primal. The adjoint needs the primal's time steps, so `(:steady, :unsteady)` is refused.
Each design writes its mesh and SegregatedVMSSolver's output (field files, logs, surface data) to `results/design_<k>/`, with a summary of plain values (`summary.jld2`: the airfoil, the weights, the objective, the gradient, and Cp and Cf on each side), and one line to `results/history.csv`. Load the summaries in the REPL with `load_design("results", k)` or `load_designs("results")`; `summary_airfoil(r)` gives the airfoil to replot.

```julia
adjoint_airfoil_problem = AdjointProblem( rbfd,airfoil_case,adj_solver, (:unsteady, :steady), J )
solve_adjoint_optimization(adjoint_airfoil_problem)
```

The design is meshed once, as `MeshFiles/baseline_2D_hybrid.msh`. Every
perturbed design, and every design of the optimization, deforms that mesh
instead of being remeshed: Gmsh's unstructured meshes are not deterministic,
and two meshings of one airfoil differ more than a gradient step does. A design
that the mesh cannot follow is remeshed.

### Your own mesh

To start from a mesh of your own, give it to `AirfoilModel`: a `.geo` written
by AirfoilGmsh, a `.msh` of the airfoil at the case's angle of attack, or a
Gridap model.
```julia
am = AirfoilModel(rbfd, airfoil_case)                    # meshed with AirfoilGmsh
am = AirfoilModel(rbfd, "MeshFiles/my_mesh.msh", airfoil_case)
```

## Features

- **Designs**: RBF control points, Hicks-Henne bumps and CST, from AirfoilTools.jl, with bounds, a thickness penalty and, for RBF, optional regularization.
- **Objectives**: any differentiable function of `CD` and `CL`.
- **Solution modes** `(primal, adjoint)`: `(:steady, :steady)`, `(:unsteady, :steady)` and `(:unsteady, :unsteady)`.
- **Gradient**: one surface integral per design parameter, with no step size; finite differences are available to verify it.
- **Meshes**: structured C-meshes or hybrid boundary-layer meshes, meshed once and deformed with the design.
- **Parallel**: every model is split over the MPI processes; all linear systems are solved with PETSc.
- **Output**: per design, the mesh, the flow and adjoint fields, the surface Cp and Cf, and a summary that loads back in the REPL.
- **3D**: the airfoil section extruded over a span, periodic in z; the design stays the 2D section, and the coefficients and the gradient are per unit span. The tests check that the 3D workflow runs and gives finite results, not its accuracy.

## Examples

Ready-to-run scripts are in [`examples/`](examples/).

| Script | What it shows |
|:--|:--|
| [EX_Optimization_RBF_Steady.jl](examples/EX_Optimization_RBF_Steady.jl) | Steady optimization of an RBF design: the options of the design and of the optimizer |
| [EX_Optimization_HicksHenne_Unsteady.jl](examples/EX_Optimization_HicksHenne_Unsteady.jl) | Unsteady optimization with vortex shedding: the options of the flow and of the solvers |
| [EX_Optimization_Primal_Adjoint.jl](examples/EX_Optimization_Primal_Adjoint.jl) | The steps of one optimization: mesh, primal, objective, adjoint, gradient |
| [EX_Sensitivity_MeshTypes_Robustness.jl](examples/EX_Sensitivity_MeshTypes_Robustness.jl) | The adjoint gradient on a structured and on a hybrid mesh |
| [FD_tri.jl](examples/FD_tri.jl) | Finite-difference gradient, to check the adjoint one |
| [EX_Design_RBF.jl](examples/EX_Design_RBF.jl), [EX_Design_HicksHenne.jl](examples/EX_Design_HicksHenne.jl) | How the airfoil and the mesh move with the design parameters |
| [EX_Compare_Parametrizations.jl](examples/EX_Compare_Parametrizations.jl) | RBF, Hicks-Henne and CST side by side |
| [EX_Mesh_Deformation.jl](examples/EX_Mesh_Deformation.jl) | How the mesh follows the airfoil |

[`test/steady_workflow.jl`](test/steady_workflow.jl) is the steady workflow on a coarse mesh, written as an example. The scripts in `examples/legacy/` use APIs that no longer exist.

### Figures

<!-- Replace the placeholders with figures of the results -->

| ![](docs/src/assets/placeholder.svg) Flow and adjoint fields | ![](docs/src/assets/placeholder.svg) Surface sensitivity |
|:---:|:---:|
| ![](docs/src/assets/placeholder.svg) **Optimized airfoil** | ![](docs/src/assets/placeholder.svg) **Optimization history** |

## How the gradient is computed

The gradient of the objective with respect to a design parameter $w_i$ is one
integral over the airfoil, the boundary form of the shape derivative
(`compute_gradient` in `src/IteratorTools/Sensitivity.jl`):

```math
\frac{dJ}{dw_i} = \frac{1}{C_\infty} \sum_s \int_{\Gamma_s} \nu\, S\, (V_i \cdot n)\, d\Gamma
```

- $s$ runs over the sides of the airfoil, the mesh groups `airfoil_top`,
  `airfoil_bottom` and, on a blunt trailing edge, `airfoil_base`. Each side
  $\Gamma_s$, its measure and its outward normal $n$ come from
  SegregatedVMSSolver's `WallForce`.
- $S$ is the product of the tangential wall shear of the primal velocity and
  of the adjoint velocity (`tangential_normal_derivative`). The unsteady
  adjoint averages the integral over the time window, pairing the primal and
  the adjoint at the same time step (`shape_sensitivity`, passed to
  `solve_inc_adj`, which returns the gradient): that keeps the covariance of
  the two fields, which the product of their averages would drop.
- $C_\infty = \frac{1}{2} c\, b\, u_\infty^2$ is the reference of the force
  coefficients, with $b$ the span of the mesh (1 in 2D): in 3D the coefficients and
  the gradient are per unit span.
- $V_i$ is the velocity of the airfoil surface when $w_i$ changes: how far,
  and in which direction, each surface point moves per unit change of $w_i$.

Only the normal component $V_i \cdot n$ on the airfoil enters. How the mesh
moves inside the domain does not.

**One surface integral per parameter.** AirfoilTools gives $V_i$ in closed
form, `surface_velocity(design, i, side)`: the bump $b_i(x)$ for Hicks-Henne,
$C(x)\,B_i(x)$ for CST, the cardinal function of control point $i$ for RBF.
`compute_gradient(am, design, case, uh, uhadj)` maps it into the mesh frame on
each side tag and integrates it: no mesh motion per parameter, and no step
$\delta$. The mesh moves once per design update, to the new airfoil, for the
next flow solution: each side tag moves with its own surface, the far field
stays. The thickness penalty is differentiated with ForwardDiff through the
design (`penalty_gradient`).

`mesh_motion_gradient` computes the same gradient the way VMSAdjoint did before:
for each parameter it moves $w_i$ by a small step $\delta$, deforms the mesh
to the perturbed airfoil, and takes $V_i \cdot n = (d_h \cdot n)/\delta$ from
the displacement $d_h$, which on the airfoil is the displacement the design
imposes. On the same mesh the two agree, up to the interpolation of $d_h$ on the
mesh nodes; it is kept to verify the analytic gradient.

**Direction of the surface velocity.** AirfoilTools' designs move every surface
point vertically in the design frame: at a fixed chordwise station,
perpendicular to the chord. The mesh is the airfoil rotated nose up by the
angle of attack, so in the mesh the move is perpendicular to the chord, not
along the y axis. It is not along the surface normal either: the gradient
takes its normal component, $V_i \cdot n = V_y\, n_y$ in the design frame. On a
NACA 0012, $n_y$ is above 0.96 for $x \ge 0.05$, 0.78 at $x = 0.01$ and 0 at the
leading edge, so a vertical move near the nose gives little normal velocity.
No design moves the leading or the trailing edge.

The reference figure of `test/reference/` defines its parameter differently
(`SingleBumpRBF`): a single RBF bump $\varphi_i$ that moves the surface along
the mesh y axis, with $V_i \cdot n$ taken as $\pm\varphi_i$ on its side tag,
the size of the move, not projected on the normal (`test/reference/README.md`,
"The RBF parameter changed meaning in AirfoilTools v2").

## Running on several processes

VMSAdjoint is distributed: every model is split over the MPI processes, one
part per process, and a serial run is one process. Run a script on N processes
with MPI.jl's `mpiexec`:

    mpiexec -n 4 julia +1.12.6 --startup-file=no --project=. script.jl

SegregatedVMSSolver writes one field file per process, which the adjoint reads
back on the same partition: a separate adjoint job (`adjoint_job`) runs on as
many processes as its primal job. Files, Gmsh and logs are handled by the first
process. Every linear system is solved by PETSc, distributed over the processes:
the adjoint and VA's steady primal (`AdjointSolverParameters.petsc_options`), the
mesh motion, SegregatedVMSSolver's solves (`svms_petsc_options()`). They are
Krylov methods with additive Schwarz or multigrid preconditioners, with no
parallel direct solver.
`test/mpi/run_mpi_checks.jl` compares runs on one and on two processes.

## Tests

```bash
julia +1.12.6 --startup-file=no --project=. -e 'using Pkg; Pkg.test()'
```

Unit tests; `test/steady_workflow.jl`, the steady workflow on a coarse mesh
(mesh, primal, adjoint, gradient), written as an example and runnable on its
own, which checks that each step runs and that the gradient is reasonable;
and the acceptance test, `test/figure_test.jl`: the steady CD and CL gradient
of the reference figure on a stored mesh, checked against the last accepted
run and against the figure itself. CI runs all of it on every push. The
unsteady mode and the picture are run by hand with
`test/reference/figure_case.jl` (see `test/reference/README.md`).

## Ecosystem

VMSAdjoint.jl is the top of a set of packages that can also be used on their own:

| Package | Role in VMSAdjoint.jl |
|:--|:--|
| [SegregatedVMSSolver.jl](https://github.com/carlodev/SegregatedVMSSolver.jl) | Incompressible Navier–Stokes solver with SUPG and VMS stabilization: the primal flow, the surface data and the forces |
| [AirfoilTools.jl](https://github.com/carlodev/AirfoilTools.jl) | Airfoil geometry and shape parametrization (RBF, Hicks-Henne, CST): the designs and their surface velocity |
| [AirfoilGmsh.jl](https://github.com/carlodev/AirfoilGmsh.jl) | Parametric Gmsh meshes around airfoils: structured C-meshes and hybrid boundary-layer meshes |

They build on the [Gridap](https://github.com/gridap/Gridap.jl) ecosystem: `GridapDistributed.jl` for the distributed meshes, `GridapPETSc.jl` for the solvers and `GridapGmsh.jl` for the Gmsh meshes. The parallel layer uses [MPI.jl](https://github.com/JuliaParallel/MPI.jl) and [PartitionedArrays.jl](https://github.com/fverdugo/PartitionedArrays.jl).

## Citing

VMSAdjoint.jl has no publication of its own yet. If you use it, please cite the solver of the primal flow and its method:

- C. Brunelli. *SegregatedVMSSolver.jl: Linearized and Segregated Stabilized Solver for Large Eddy Simulation in Julia*. Journal of Open Source Software 10(110), 7564 (2025). [doi:10.21105/joss.07564](https://doi.org/10.21105/joss.07564)
- C. Brunelli, M. Avirovic, B. Janssens, K. Hillewaert, B. G. Marinus, M. Runacres. *A Linearized and Segregated Variational Multiscale Method for Incompressible Flows*. International Journal for Numerical Methods in Fluids 98(6), 731–750 (2026). [doi:10.1002/fld.70062](https://doi.org/10.1002/fld.70062)

## Contributing

Contributions are welcome. You can:
- open an issue;
- open a pull request;
- contact the maintainer.
