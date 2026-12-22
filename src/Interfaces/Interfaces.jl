"""
    Interfaces

Interfaces with the external packages: AirfoilGmsh (meshes), AirfoilTools
(airfoil points), Gridap and GridapDistributed (distributed models, mesh motion)
and SegregatedVMSSolver (model distribution, VMS stabilization, wall forces).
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
using Gridap.ReferenceFEs: num_nodes, get_node_coordinates
using Gridap.Geometry: get_vertex_node
using GridapGmsh: GmshDiscreteModel
using GridapDistributed
using GridapDistributed: DistributedDiscreteModel, local_views, get_cell_gids
using PartitionedArrays: PVector, getany, partition, own_to_local, local_to_global
import GridapPETSc
using VMSAdjoint.Parallel
using VMSAdjoint.ParametersAdj
import VMSAdjoint.ParametersAdj: AirfoilModel
using SegregatedVMSSolver.ParametersDef
using SegregatedVMSSolver.Equations
import SegregatedVMSSolver
using SegregatedVMSSolver: WallForce, distribute_serial_model
using SegregatedVMSSolver.ExportUtility: wall_span

include("AdjFEProblem.jl")

export side_tags
export distribute_model
export airfoil_mesh
export mesh_airfoil
export read_mesh
include("Meshes.jl")

export tag_side
export side_displacement
export design_velocity
include("SurfaceMotion.jl")

export MeshQualityError
export mesh_displacement
export mesh_displacements
export deform_airfoil_mesh
export deform_model
export mesh_motion_cache
export mesh_motion_cache!
export solve_mesh_displacement
export solve_mesh_displacements
include("MeshMotion.jl")

end
