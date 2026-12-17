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

solverp = SolverParameters(θ=1.0, matrix_freq_update=4) 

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
VA's own solver settings (linear backend, unsteady adjoint chunk length, Picard loop of the steady primal) are an `AdjointSolverParameters`:
```julia
adj_solver = AdjSolver(δ=0.0001, solverp=AdjointSolverParameters(linear_backend=:cpu))

```

Then, we solve the problem. `(:unsteady, :steady)` means that the primal flow is solved as `unsteady` and the adjoint is solve as `steady`.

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

## Note
The package has been developed having in mind the parallelization, which is going to be implemented.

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