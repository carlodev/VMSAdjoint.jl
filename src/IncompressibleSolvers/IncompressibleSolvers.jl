module IncompressibleSolvers

using SegregatedVMSSolver.ParametersDef

using VMSAdjoint
using VMSAdjoint.Parallel
using VMSAdjoint.Equations
using VMSAdjoint.Interfaces
using VMSAdjoint.ParametersAdj
using SegregatedVMSSolver: WallForce
using SegregatedVMSSolver: setup_case, solve_case, FieldSeries, read_fields, read_fields_info
using SegregatedVMSSolver.Equations: has_reynolds_stress

using Gridap
using Gridap.Algebra
using Gridap.FESpaces
using Gridap.MultiField: BlockMultiFieldStyle, ConsecutiveMultiFieldStyle

using GridapPETSc
using MPI
using PartitionedArrays: PVector, getany, partition, own_values
using GridapDistributed: local_views, get_cell_gids

using GridapSolvers
using GridapSolvers.BlockSolvers: BlockTriangularSolver, BiformBlock, LinearSystemBlock
using GridapSolvers.LinearSolvers: FGMRESSolver

using Statistics
using Parameters
using LinearAlgebra: norm, lu


export SolverContext
export linear_solver
export with_petsc
export check_petsc_objects
export petsc_objects_left
include("LinearSolverBackends.jl")

export march_frozen_theta
include("TransientSolve.jl")

export solve_inc_primal
export tangential_normal_derivative
include("SolvePrimal.jl")

export solve_svms_primal
export PrimalHistory
export read_svms_primal
export solve_primal
export svms_petsc_options
include("SVMSPrimal.jl")

export solve_inc_adj
include("SolveAdjoint.jl")

end