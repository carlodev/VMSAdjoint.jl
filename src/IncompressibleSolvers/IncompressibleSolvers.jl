module IncompressibleSolvers

using SegregatedVMSSolver.ParametersDef

using VMSAdjoint
using VMSAdjoint.Parallel
using VMSAdjoint.Equations
using VMSAdjoint.Interfaces
using VMSAdjoint.ParametersAdj
using SegregatedVMSSolver: WallForce
using SegregatedVMSSolver: setup_case, solve_case, FieldSeries, read_fields, read_fields_info
using SegregatedVMSSolver.CreateProblem: create_initial_conditions
using SegregatedVMSSolver.Equations: has_reynolds_stress
# SVMS's PETSc setup: the in-place update of the matrix, its solve, the destruction of PETSc objects
using SegregatedVMSSolver.SolverOptions: VMSPETScNS, create_PETSc_setup, destroy_petsc_objects

using Gridap
using Gridap.Algebra
using Gridap.FESpaces

using GridapPETSc
using MPI
using PartitionedArrays: PVector, getany, partition, own_values, own_to_local, own_to_global
using GridapDistributed: local_views, get_cell_gids

using LinearAlgebra: norm


export FieldSplitRows
export field_split_rows
include("PETScFieldSplit.jl")

export CoupledPETScSolver
export coupled_solver
export with_petsc
export check_petsc_objects
export petsc_objects_left
include("PETScSolver.jl")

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