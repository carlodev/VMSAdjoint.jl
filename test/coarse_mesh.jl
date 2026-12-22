# The one mesh of the tests, small so that they are fast (owner, 2026-12-22): they check
# that the workflow runs and returns finite numbers, not that the flow is resolved. Only
# the acceptance test has a mesh of its own (test/reference/figure_mesh_ag.msh), which its
# reference figure fixes.

"""
    coarse_mesh() -> AirfoilMesh

A structured C-mesh of triangles around the airfoil at 2.5°, with AirfoilGmsh: 788 nodes
for `examples/n0012.csv` (3580 until 2026-12-22). Structured, so meshing it again gives
the same mesh. The files go in `MeshFiles/`.
"""
coarse_mesh() = AirfoilMesh(DomainInfo(dimension=2, AoA=2.5, C=4.0, L=4.0, elements=:tri),
    DomainMeshDivisions(inlet=DomainDivision(8, 1.0), vertical=DomainDivision(8, 1.2),
        shear=DomainDivision(8, 1.2), airfoil_top=DomainDivision(20, 1.0),
        airfoil_bottom=DomainDivision(12, 1.0), edge=DomainDivision(3, 1.0)),
    BoundaryLayer(H_levels=0.2, N_levels=8, G=1.2))
