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
using Gridap, GridapGmsh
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
# closing_tol = 0 keeps the blunt trailing edge of the file open, as the mesh recipes expect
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


# unstructured triangles with a boundary layer; increasing meshref increases the resolution in the domain
meshinfo = AirfoilMesh{Unstructured}(elements=:TRI, AoA=AoA,
    MS=MeshSize(BL_fl=1e-4, BL_tt=0.01, meshref=1.0, H=3.0, Lback=3.0))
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

Unit tests, plus `test/steady_workflow.jl`: the steady workflow on a coarse
mesh (mesh, primal, adjoint, gradient), written as an example and runnable on
its own. It checks that each step runs and that the gradient is reasonable
(of order one, with the signs lift physics gives at the leading and trailing
edges), not its accuracy. The validation against the reference figure is
`test/reference/figure_case.jl`, run by hand (see `test/reference/README.md`).

## Contributing
It is a collaborative project open to contributions. You can:
- Open a new issue
- Contact the project administator
- Open a PR with the contribution