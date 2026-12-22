module ParametersAdj

"""
    In this module are defined the main struct used in the package. It is extending the basic ones from SegregatedVMSSolver.ParametersDef and AirfoilTools
"""

using SegregatedVMSSolver
using Parameters
using Gridap
using SegregatedVMSSolver.ParametersDef
using AirfoilTools
import AirfoilGmsh
using AirfoilGmsh: DomainMeshDivisions, DomainInfo, BoundaryLayer, HybridSizes

export AirfoilMesh
export angle_of_attack
export AirfoilModel
export AdjFEProblem
export ThickPenalty
export Regularization
export AdjSolver
export AdjointSolverParameters
export AdjointExportParameters
export default_adjoint_petsc_options
export default_mesh_petsc_options
export PicardParameters
export AdjointProblem
export AdjSolution

include("ParamsCore.jl")


end
