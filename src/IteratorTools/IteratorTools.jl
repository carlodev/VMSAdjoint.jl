module IteratorTools

using Parameters
using Gridap
using Gridap.FESpaces
using Gridap.CellData: OperationCellField, GenericMeasure, change_domain
using Gridap.TensorValues: meas
using LinearAlgebra: mul!
using SegregatedVMSSolver.ParametersDef
using AirfoilTools
using VMSAdjoint.Parallel
using VMSAdjoint.ParametersAdj
using VMSAdjoint.Interfaces
using VMSAdjoint.IncompressibleSolvers
using VMSAdjoint.IncompressibleSolvers: create_primal_spaces, solve_inc_primal_steady
using NLopt
using HDF5: HDF5, h5open, create_group
using JLD2: JLD2, jldopen
using SHA: sha1
import AirfoilGmsh, SegregatedVMSSolver   # their versions, in design.h5 and the summaries
using SegregatedVMSSolver.ReadAirfoilResults: SurfaceData, airfoil_surface, time_steps, airfoil_coefficients
using SegregatedVMSSolver: wall_force
using GridapDistributed: DistributedDiscreteModel, DistributedMeasure, DistributedCellField, local_views, get_cell_gids
using PartitionedArrays: getany, partition, own_to_local, own_to_global, local_to_global
using MPI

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
export ShapeSensitivity
export shape_sensitivity
export compute_gradient
export penalty_gradient
export mesh_motion_gradient
include("Sensitivity.jl")

export load_design
export load_designs
export summary_airfoil
include("DesignSummary.jl")

export solve_adjoint_optimization
include("NLOptLoop.jl")

export finite_difference_analysis
include("FDTools.jl")

export primal_job
export adjoint_job
export read_design_file
include("DesignJobs.jl")



end
