#############################################################################
# How the airfoil surface moves, side by side
#############################################################################
#
# AirfoilTools' designs move each surface of the airfoil vertically in the
# design frame (unit chord, LE at the origin, TE midpoint at (1, 0)): at a
# fixed chordwise station, perpendicular to the chord. The mesh holds the
# airfoil's physical points rotated nose up by the angle of attack. Two things
# need that motion on the sides of the mesh:
#
#   - the mesh motion of a design update: the displacement from one airfoil to
#     the next, as Dirichlet data per side tag (`side_displacement`);
#   - the gradient: the velocity of one design parameter, AirfoilTools'
#     `surface_velocity`, on each side tag (`design_velocity`).
#
# The side of a face is its mesh tag, `airfoil_top`, `airfoil_bottom` or
# `airfoil_base` (AirfoilGmsh), never its coordinates or its normal.
#
# Dimension-generic: the design is a 2D section, so a point of a D-dimensional
# mesh is placed by its first two coordinates, and a motion has D components,
# zero beyond the second (on an extruded 3D mesh: independent of z, in-plane).
#############################################################################

"The side of AirfoilTools' designs (`surface_velocity`) that each side tag of AirfoilGmsh's meshes is."
const TAG_SIDES = ("airfoil_top" => :top, "airfoil_bottom" => :bottom, "airfoil_base" => :base)

"""
    tag_side(tag) -> Symbol

The side of the airfoil that the mesh tag `tag` is: `:top` for `airfoil_top`, `:bottom` for `airfoil_bottom`, `:base`
for `airfoil_base`, the sides of AirfoilTools' `surface_velocity`. A mesh with only the tag `airfoil` (made before
AirfoilGmsh) has no sides, and sides never come from coordinates or normals: such a mesh throws.
"""
function tag_side(tag::AbstractString)
    for (t, s) in TAG_SIDES
        t == tag && return s
    end
    throw(ArgumentError("the mesh tag `$tag` is not a side of the airfoil: the surface motion is given per side tag, " *
                        "$(join(first.(TAG_SIDES), ", ")) (AirfoilGmsh). A mesh made before AirfoilGmsh has only " *
                        "`airfoil`, and sides never come from coordinates or normals: mesh the airfoil with AirfoilGmsh"))
end

"""
    MeshFrame(frame::DesignFrame, AoA)

The map between the mesh frame and the design frame `frame` (AirfoilTools) of an airfoil meshed at the angle of attack
`AoA` (degrees): the mesh holds the physical points rotated nose up by `AoA` about the origin (AirfoilGmsh), and the
design frame maps the physical points to a unit chord with the LE at the origin.
"""
struct MeshFrame{T<:Real}
    frame::DesignFrame{T}
    α::Float64      # radians
    MeshFrame(frame::DesignFrame{T}, AoA::Real) where {T} = new{T}(frame, deg2rad(Float64(AoA)))
end

"The physical point (before the rotation by the angle of attack) of the mesh point `x`, from its first two coordinates."
physical_point(m::MeshFrame, x) = rotate((Float64(x[1]), Float64(x[2])), m.α)

"The mesh point `x` in the design frame, `(xd, yd)`."
design_point(m::MeshFrame, x) = to_design(m.frame, physical_point(m, x))

"""
    mesh_vector(m::MeshFrame, v, Val(D))

The physical vector `v = (vx, vy)` in the mesh frame, with `D` components (zero beyond the second). `D` is a type
parameter: the functions below are evaluated at every quadrature point, inside Gridap, and must be type-stable.
"""
function mesh_vector(m::MeshFrame, v::Tuple{Real,Real}, ::Val{D}) where {D}
    vx, vy = rotate((Float64(v[1]), Float64(v[2])), -m.α)
    return VectorValue(ntuple(k -> k == 1 ? vx : k == 2 ? vy : 0.0, Val(D)))
end

"The vertical vector `(0, vy)` of the design frame (a move at a fixed chordwise station) in the mesh frame."
vertical_mesh_vector(m::MeshFrame, vy::Real, vD::Val) = mesh_vector(m, to_physical(m.frame, (0.0, Float64(vy)); vector=true), vD)

"""
    base_coordinate(te_upper, te_lower)

The function `p -> η` that places a physical point `p` on the base of a blunt trailing edge: `η = 0` at the upper TE
point `te_upper`, 1 at the lower one `te_lower`, by projection on the segment between them (clamped to [0, 1]). It is
the coordinate of AirfoilTools' `surface_velocity(d, i, :base)`. A sharp trailing edge has no base, and gives 0.
"""
function base_coordinate(te_upper::Tuple{Real,Real}, te_lower::Tuple{Real,Real})
    ex, ey = te_lower[1] - te_upper[1], te_lower[2] - te_upper[2]
    L2 = ex^2 + ey^2
    return p -> L2 == 0 ? 0.0 : clamp(((p[1] - te_upper[1]) * ex + (p[2] - te_upper[2]) * ey) / L2, 0.0, 1.0)
end

te_points(ap::AirfoilPoints) = ((Float64(ap.xu[end]), Float64(ap.yu[end])), (Float64(ap.xl[end]), Float64(ap.yl[end])))

"""
    side_displacement(ap0, ap1, tag, AoA, D) -> x -> VectorValue

The displacement of the side `tag` of the airfoil (a mesh tag, see [`tag_side`](@ref)) from the airfoil `ap0` to the
airfoil `ap1` (`AirfoilPoints`, physical coordinates before the rotation by the angle of attack `AoA`), as a function of
the mesh point `x`, in the mesh frame, with `D` components: the Dirichlet data of that side in the mesh motion.

- `airfoil_top`, `airfoil_bottom`: AirfoilTools' designs move a surface vertically in the design frame of `ap0`, so the
  displacement is `Δy(xd)` of that surface at the chordwise station `xd` of `x`, perpendicular to the chord. `ap1` may
  have its own stations: `Δy` is `ap1` resampled at the stations of `ap0`, minus `ap0`, interpolated linearly between
  them (AirfoilTools' `chordwise_interpolant`).
- `airfoil_base`: the base of a blunt trailing edge follows its two end points, the TE points of the two surfaces: the
  linear interpolation of their displacements along the base. AirfoilTools' designs do not move the TE, so this is 0
  for them, and it keeps the base attached to the surfaces otherwise.

The designs keep the LE and the TE, so `ap0` and `ap1` have the same design frame; the frame of `ap0` is used.
"""
side_displacement(ap0::AirfoilPoints, ap1::AirfoilPoints, tag::AbstractString, AoA::Real, D::Int) =
    side_displacement(ap0, ap1, tag, AoA, Val(D))

function side_displacement(ap0::AirfoilPoints, ap1::AirfoilPoints, tag::AbstractString, AoA::Real, vD::Val)
    side = tag_side(tag)
    m = MeshFrame(DesignFrame(ap0), AoA)
    if side === :base
        (tu0, tl0), (tu1, tl1) = te_points(ap0), te_points(ap1)
        du, dl = tu1 .- tu0, tl1 .- tl0
        η = base_coordinate(tu0, tl0)
        return x -> (e = η(physical_point(m, x)); mesh_vector(m, (1 - e) .* du .+ e .* dl, vD))
    end
    a0, a1 = to_design(m.frame, ap0), to_design(m.frame, ap1)
    x0, y0, x1, y1 = side === :top ? (a0.xu, a0.yu, a1.xu, a1.yu) : (a0.xl, a0.yl, a1.xl, a1.yl)
    Δy = chordwise_interpolant(x0, chordwise_interpolant(x1, y1).(x0) .- y0)
    return x -> vertical_mesh_vector(m, Δy(first(design_point(m, x))), vD)
end

"""
    design_velocity(d::AirfoilDesign, i, tag, AoA, D) -> x -> VectorValue

The velocity of the surface of the design `d` per unit change of its design parameter `i`, on the side `tag` of the
mesh (a mesh tag, see [`tag_side`](@ref)), as a function of the mesh point `x`, in the mesh frame, with `D`
components: AirfoilTools' `surface_velocity(d, i, side)`, which is vertical in the design frame `design_frame(d)`
(perpendicular to the chord), mapped to the mesh frame, the angle of attack `AoA` (degrees) included.

On `airfoil_top` and `airfoil_bottom` it is evaluated at the chordwise station of `x`; on `airfoil_base` at the
position of `x` along the base, from the upper to the lower TE point (AirfoilTools' coordinate `η`).

Exact for CST, Hicks-Henne and RBF designs (AirfoilTools), with no step and no mesh motion. It is the velocity, not
its normal component: the gradient takes `V·n`.
"""
design_velocity(d::AirfoilDesign, i::Integer, tag::AbstractString, AoA::Real, D::Int) =
    design_velocity(d, i, tag, AoA, Val(D))

function design_velocity(d::AirfoilDesign, i::Integer, tag::AbstractString, AoA::Real, vD::Val)
    side = tag_side(tag)
    v = surface_velocity(d, i, side)
    m = MeshFrame(design_frame(d), AoA)
    if side === :base
        η = base_coordinate(te_points(airfoil_points(d))...)
        return x -> vertical_mesh_vector(m, v(η(physical_point(m, x))), vD)
    end
    return x -> vertical_mesh_vector(m, v(first(design_point(m, x))), vD)
end
