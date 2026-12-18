"""
    Interfaces

Interfaces with the external packages: AirfoilGmsh (meshes), AirfoilTools
(airfoil points), Gridap (models, mesh motion) and SegregatedVMSSolver (VMS
stabilization, wall forces).
"""
module Interfaces

using AirfoilTools
import AirfoilGmsh
using AirfoilGmsh: create_geofile
using Parameters
using LinearAlgebra
using Gridap
using Gridap.Algebra
using Gridap.FESpaces
using Gridap.Geometry
using Gridap.CellData: get_cell_measure
using GridapGmsh: GmshDiscreteModel
using VMSAdjoint.ParametersAdj
import VMSAdjoint.ParametersAdj: AirfoilModel
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.Equations
import SegregatedVMSSolver
using SegregatedVMSSolver: WallForce

include("AdjFEProblem.jl")

export side_tags
export airfoil_mesh
export mesh_airfoil
export read_mesh
include("Meshes.jl")

export tag_side
export side_displacement
export design_velocity
include("SurfaceMotion.jl")

export MeshQualityError
export deform_airfoil_mesh
export deform_model
export mesh_motion_cache
export mesh_motion_cache!
export solve_mesh_displacement
export airfoil_surface_displacement
include("MeshMotion.jl")

include("VMSInterface.jl")

end
