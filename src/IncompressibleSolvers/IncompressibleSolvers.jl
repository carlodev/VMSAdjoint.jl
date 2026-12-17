module IncompressibleSolvers

using SegregatedVMSSolver.ParametersDef

using VMSAdjoint
using VMSAdjoint.Equations
using VMSAdjoint.Interfaces
using VMSAdjoint.Interfaces: full_mask, wall_normal_mask
using VMSAdjoint.ParametersAdj
using SegregatedVMSSolver: WallForce

using Gridap
using Gridap.Algebra
using Gridap.FESpaces
using Gridap.MultiField: BlockMultiFieldStyle, ConsecutiveMultiFieldStyle

using GridapPETSc

using GridapSolvers
using GridapSolvers.BlockSolvers: BlockTriangularSolver, BiformBlock, LinearSystemBlock
using GridapSolvers.LinearSolvers: FGMRESSolver

using Statistics
using Parameters
using LinearAlgebra: norm, lu


export SolverContext
export linear_solver
export with_petsc
include("LinearSolverBackends.jl")

export march_frozen_theta
include("TransientSolve.jl")

export solve_inc_primal
export tangential_normal_derivative
include("SolvePrimal.jl")

export solve_inc_adj
include("SolveAdjoint.jl")

end