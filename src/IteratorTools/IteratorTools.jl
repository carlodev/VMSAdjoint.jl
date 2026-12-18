module IteratorTools

using Parameters
using Gridap
using Gridap.FESpaces
using Gridap.CellData:OperationCellField, GenericMeasure
using SegregatedVMSSolver.ParametersDef
using AirfoilTools
using VMSAdjoint.ParametersAdj
using VMSAdjoint.Interfaces
using VMSAdjoint.IncompressibleSolvers
using VMSAdjoint.IncompressibleSolvers: create_primal_spaces, solve_inc_primal_steady
using NLopt

using ForwardDiff

export compute_airfoil_coefficients
export obj_fun
export dJobj_fun
export thickness_penalty
include("ObjectiveFunctions.jl")

export regularize_airfoil
include("RegularizationTools.jl")

export design_bounds
export perturbed_design
export perturbation_steps
export perturbed_airfoil_model
export design_model
include("DesignModels.jl")

export force_reference
export SingleBumpRBF
export compute_sensitivity
export compute_gradient
export penalty_gradient
export mesh_motion_gradient
include("Sensitivity.jl")

export solve_adjoint_optimization
include("NLOptLoop.jl")

export finite_difference_analysis
include("FDTools.jl")



end
