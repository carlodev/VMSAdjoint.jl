<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg">
    <img alt="VMSAdjoint.jl" src="docs/src/assets/logo.svg" width="640">
  </picture>
</p>

[![Build Status](https://github.com/carlodev/VMSAdjoint.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/carlodev/VMSAdjoint.jl/actions/workflows/CI.yml?query=branch%3Amain)


## How to use the package:

## Tutorial
In this tutorial we are going to see how to obtain the sensitivities on a NACA 0012 airfoil using the Variational MultiScale Adjoint.

Start loading the packages
```julia
using AirfoilTools
using VMSAdjoint
using SegregatedVMSSolver.ParametersDef
```

Define the physical parameters of the simulation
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

We econde the values of the simulation.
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

simparams = SimulationParameters(timep,physicalp,solverp,exportp)

airfoil_case = Airfoil(meshp,simparams,sprob)
```

Now, the objective function is defined.  it only takes one argument [CD,CL], then you can define all the keywords you want. The boundary conditions are defined as -dJ/dCDCL

```julia
function J(CDCL; CLtarget=0.75)
    CD,CL=CDCL
    return CD/CL  
end  
```

Now we define the adjoint solver, where there are many customizable options, see `AdjSolver` in `src/ParametersAdj/ParamsCore.jl`.
VA's own solver settings (the PETSc options of the adjoint and of the mesh motion, the adjoint's start-up steps, its own `θ`, the Picard loop of the steady primal) are an `AdjointSolverParameters`.
The primal of every design is SegregatedVMSSolver's (`AdjSolver(primal = :svms)`, the default), warm-started from the previous design's fields; `primal = :picard` is VA's own steady primal, kept to verify gradients.
The adjoint's `.vtu` output is an `AdjointExportParameters`: the fields (`uh`, `ph`, `uhadj`, `phadj`) and the interval. The files go to `adjoint/` in the design's folder. Without them, the adjoint takes θ and the `.vtu` interval from the primal. The physical parameters, the time step and the time window are always the flow case's, shared by both.
```julia
adj_solver = AdjSolver(δ=0.0001, solverp=AdjointSolverParameters(θ=1.0),
    exportp=AdjointExportParameters(vtu_export=["uh", "ph", "uhadj", "phadj"], vtu_interval=10))

```

Then, we solve the problem. `(:unsteady, :steady)` means that the primal flow is solved as `unsteady`, and averaged over the time window, and the adjoint is solved as `steady` about that mean flow. `(:unsteady, :unsteady)` marches the adjoint backward over every time step of the primal. The adjoint needs the primal's time steps, so `(:steady, :unsteady)` is refused.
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

To start from a mesh of your own, give it to `AirfoilModel`: a `.geo` written
by AirfoilGmsh, a `.msh` of the airfoil at the case's angle of attack, or a
Gridap model.
```julia
am = AirfoilModel(rbfd, airfoil_case)                    # meshed with AirfoilGmsh
am = AirfoilModel(rbfd, "MeshFiles/my_mesh.msh", airfoil_case)
```




### Adjoint Simulation
Look at the example `examples/EX_Sensitivity_MeshTypes_Robustness.jl`, and at
`test/steady_workflow.jl`, the steady workflow written as an example.

### Finite Difference
Look at the example `examples/FD_tri.jl`.

Older examples are in `examples/legacy/`; they use APIs that no longer exist.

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
- $C_\infty = \frac{1}{2} c\, u_\infty^2$ is the reference of the force
  coefficients.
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





## Installation
The package has not been registered yet so you can install it as:
```julia
using Pkg
Pkg.add(url="https://github.com/carlodev/VMSAdjoint.jl")
```
### Packages recommendation

https://github.com/carlodev/SegregatedVMSSolver.jl#Update-deps
https://github.com/carlodev/AirfoilTools.jl#master
 
They will published soon - they are still under development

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

    julia +1.12.6 --startup-file=no --project=. -e 'using Pkg; Pkg.test()'

Unit tests; `test/steady_workflow.jl`, the steady workflow on a coarse mesh
(mesh, primal, adjoint, gradient), written as an example and runnable on its
own, which checks that each step runs and that the gradient is reasonable;
and the acceptance test, `test/figure_test.jl`: the steady CD and CL gradient
of the reference figure on a stored mesh, checked against the last accepted
run and against the figure itself. CI runs all of it on every push. The
unsteady mode and the picture are run by hand with
`test/reference/figure_case.jl` (see `test/reference/README.md`).

## Contributing
It is a collaborative project open to contributions. You can:
- Open a new issue
- Contact the project administator
- Open a PR with the contribution