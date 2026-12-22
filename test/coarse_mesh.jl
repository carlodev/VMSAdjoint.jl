# The one mesh of the tests, small so that they are fast (owner, 2026-12-22): they check
# that the workflow runs and returns finite numbers, not that the flow is resolved. Only
# the acceptance test has a mesh of its own (test/reference/figure_mesh_ag.msh), which its
# reference figure fixes.

"""
    coarse_mesh(D = 2) -> AirfoilMesh

A structured C-mesh around the airfoil at 2.5°, with AirfoilGmsh: triangles, 788 nodes
for `examples/n0012.csv` (3580 until 2026-12-22). With `D = 3`, quadrilaterals of the same
divisions extruded over the small span `Hz = 0.2` in 3 layers of hexahedra, periodic in z
(3 layers at least: with 2, the two cells across the span would have the same vertices).
Structured, so meshing it again gives the same mesh. The files go in `MeshFiles/`.
"""
coarse_mesh(D::Integer=2) = AirfoilMesh(
    DomainInfo(dimension=D, AoA=2.5, C=4.0, L=4.0, Hz=0.2, elements=D == 2 ? :tri : :hex),
    DomainMeshDivisions(inlet=DomainDivision(8, 1.0), vertical=DomainDivision(8, 1.2),
        shear=DomainDivision(8, 1.2), airfoil_top=DomainDivision(20, 1.0),
        airfoil_bottom=DomainDivision(12, 1.0), edge=DomainDivision(3, 1.0), nz=DomainDivision(3, 1.0)),
    BoundaryLayer(H_levels=0.2, N_levels=8, G=1.2))
