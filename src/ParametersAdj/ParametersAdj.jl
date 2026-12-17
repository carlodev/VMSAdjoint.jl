module ParametersAdj

"""
    In this module are defined the main struct used in the package. It is extending the basic ones from SegregatedVMSSolver.ParametersDef and AirfoilTools
"""

using SegregatedVMSSolver
using Parameters
using Gridap
using SegregatedVMSSolver.ParametersDef
using AirfoilTools

export thickness_penalty_default

export AirfoilNormals
export AirfoilScalar
export AirfoilModel
export AdjFEProblem
export MeshSize
export AirfoilMesh
export DesignBounds
export ThickPenalty
export Regularization
export AdjSolver
export AdjointSolverParameters
export PicardParameters
export AdjointProblem
export AdjSolution
export MeshStructure

export Structured
export Unstructured

include("ParamsCore.jl")


end