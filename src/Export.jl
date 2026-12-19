# Bring submodules into scope
using .Parallel
using .ParametersAdj
using .Interfaces
using .Equations
using .IncompressibleSolvers
using .IteratorTools

# Automatically re-export what they export
for mod in (Parallel, ParametersAdj, Interfaces, Equations, IncompressibleSolvers, IteratorTools)
    for name in names(mod, all = false, imported = false)
        @eval export $name
    end
end

# AirfoilGmsh's mesh options, which AirfoilMesh takes. Not its QUAD and TRI, which Gridap exports too: write
# DomainInfo(elements = :quad) or :tri.
using AirfoilGmsh: DomainMeshDivisions, DomainDivision, DomainInfo, BoundaryLayer, HybridSizes
export DomainMeshDivisions, DomainDivision, DomainInfo, BoundaryLayer, HybridSizes
