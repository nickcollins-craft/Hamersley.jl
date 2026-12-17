#=
YYYY
Frames on boundaries: the right-handed bases (ν, t_1, t_2) in which a condition may write
the components of a vector, for the cases where its two tangential directions must be told
apart (an anisotropic shear stiffness, a joint whose strike and dip behave differently).
Wherever it can, a condition avoids a frame: a normal quantity needs only the normal, and a
shear along a given direction needs only that direction projected onto the face (see
`Normal` and `Tangential` in regions.jl). A frame is built on the user's normal ν = s N,
the lifted outward reference normal N times the normal sign s of the sign convention
(outwards under TensionPositive, inwards under CompressionPositive), so that it is
right-handed about the normal the user measures along. A frame names how its first tangent
t_1 is found at a point of a facet, from ν there (and, for some frames, the point's lifted
position); the second is always t_2 = ν × t_1.

A frame, and a shear direction, are evaluated through a tangent rule (Tangents of facets,
below), to which the kernels lower them, and the grid check makes sure the rule gives a
direction on every facet it is used on (grids.jl, Frames of facet sets).
=#

"""
    AbstractBoundaryFrame

XXXX Supertype of the frames in which the components of a vector on a facet may be written
(see [`FrameComponents`](@ref)). Every frame is right-handed, ``(ν, t_1, t_2)`` with ``ν =
s \\, N`` the user's normal (the outward reference normal ``N`` times the
[`normal_sign`](@ref) ``s`` of the convention) and ``t_2 = ν \\times t_1``; a frame says how
``t_1`` is found.
"""
abstract type AbstractBoundaryFrame end


@doc raw"""
    AutomaticFrame()

XXXX The frame chosen from the normal alone. On a two-dimensional mesh, ``t_1`` is the
in-plane tangent, the user's normal ``ν`` turned a quarter turn from the first mesh axis
towards the second, so that it changes with the convention and ``t_2 = ν \times t_1`` is
the fixed direction off the plane. On a three-dimensional mesh, with ``k`` the axis along
which ``\lvert N_k \rvert`` is largest (the lowest index breaking ties), ``t_1`` is
the projection of ``e_{k+1}`` onto the face (cyclically: ``e_1 \to e_2``, ``e_2 \to e_3``,
``e_3 \to e_1``), normalised, whose length is never below ``1/\sqrt{2}``. That rule is only
continuous on a flat set, so the grid check reports a three-dimensional set whose normals
differ, asking for another frame.
"""
struct AutomaticFrame <: AbstractBoundaryFrame end


@doc raw"""
    ReferenceAxisFrame(axis)

XXXX The frame whose first tangent is the projection of `axis` (three numbers on the global
axes, whatever the reduction) onto the face, normalised,

```math
t_1 = \frac{(I - N \otimes N) \, a}{\lVert (I - N \otimes N) \, a \rVert} ,
```

as for a shear direction (see [`Tangential`](@ref)). The grid check reports an axis that is
(nearly) parallel to the normal of any facet the frame is used on, and, on a
two-dimensional mesh, one whose projection leaves the plane.

# Fields
- `axis::NTuple{3,Float64}`: ``a``.
"""
struct ReferenceAxisFrame <: AbstractBoundaryFrame
    axis::NTuple{3,Float64}

    ReferenceAxisFrame(axis) = new(frame_vector(axis, "axis"))
end


@doc raw"""
    CylindricalFrame(axis, origin)

XXXX The frame of a body around the line through `origin` along `axis` (each three numbers
on the global axes), for tunnels, boreholes and shafts. Its first tangent is the
circumferential direction at the point ``X``, projected onto the face and normalised,

```math
t_1 = \frac{(I - ν \otimes ν) \, θ}{\lVert (I - ν \otimes ν) \, θ \rVert} , \qquad
θ = a \times (X - o) ,
```

the same under either convention, and its second is ``t_2 = ν \times t_1``. Wherever the
user's normal is the radial direction, ``ν = e_r``, the frame is the cylindrical basis
``(e_r, e_θ, e_z)`` with ``e_z = a / \lVert a \rVert``: on the wall of a tunnel or a
borehole under `CompressionPositive()` (where ``ν`` points into the ground), and on the
outer surface of a cylinder under `TensionPositive()`. Where ``ν = -e_r`` it is ``(-e_r,
e_θ, -e_z)``, and on an end face ``ν = \pm e_z`` it is ``(\pm e_z, e_θ, \mp e_r)``. A
right-handed frame cannot keep both tangents on faces whose normals are opposite; this one
keeps the circumferential direction, which, unlike the axial one, has a direction on every
face but at the axis. The grid check reports a point on the axis (where ``θ = 0``), and a
facet that contains the axis direction and the radius, whose normal is the circumferential
direction (a radial plane).

# Fields
- `axis::NTuple{3,Float64}`: ``a``.
- `origin::NTuple{3,Float64}`: ``o``, any point on the axis.
"""
struct CylindricalFrame <: AbstractBoundaryFrame
    axis::NTuple{3,Float64}
    origin::NTuple{3,Float64}

    CylindricalFrame(axis, origin) =
        new(frame_vector(axis, "axis"), frame_vector(origin, "origin"))
end


"""
    PrescribedFrame(f)

XXXX The frame whose first tangent is given by a function, ``t_1 = f(X, ν)``, of the lifted
reference position ``X`` and the user's normal ``ν`` (the lifted outward reference normal,
reversed under `CompressionPositive()`; each a `Vec{3}`), returning three numbers. The grid
check evaluates it at the quadrature points of every facet it is used on, and reports a
tangent that is not of unit length, not normal to ``ν``, or (on a two-dimensional mesh) off
the plane.

# Fields
- `f::F`: the function ``f``.
"""
struct PrescribedFrame{F} <: AbstractBoundaryFrame
    f::F
end


"""
    frame_vector(vector, name)

XXXX Return `vector`, the axis or origin of a frame called `name` in messages, as an
`NTuple{3,Float64}`, throwing an `ArgumentError` when it does not have three components: a
frame is always given on the three physical axes, whatever the reduction.
"""
function frame_vector(vector, name::String)
    if length(vector) != 3
        throw(
            ArgumentError(
                "the $name of a frame has three components, on the physical axes, but " *
                    "$(length(vector)) were given",
            ),
        )
    end
    return NTuple{3,Float64}(Tuple(Float64(v) for v in vector))
end


"""
    frame_issues(frame)

XXXX Return a message for every way in which `frame` is badly formed without reference to a
mesh: an axis that is not finite or has zero length, or an origin that is not finite.
"""
frame_issues(::AbstractBoundaryFrame) = String[]

frame_issues(frame::ReferenceAxisFrame) = axis_issues(frame.axis)

function frame_issues(frame::CylindricalFrame)
    messages = axis_issues(frame.axis)
    if !all(isfinite, frame.origin)
        push!(messages, "has a frame origin that is not finite")
    end
    return messages
end


"""
    axis_issues(axis)

XXXX Return a message when the axis `axis` of a frame is not finite or has zero length.
"""
function axis_issues(axis::NTuple{3,Float64})
    messages = String[]
    if !all(isfinite, axis)
        push!(messages, "has a frame axis that is not finite")
    elseif all(iszero, axis)
        push!(messages, "has a frame axis of zero length")
    end
    return messages
end


"""
    frame_label(frame)

XXXX Return a short description of `frame` for messages and reports.
"""
frame_label(::AutomaticFrame) = "AutomaticFrame()"
frame_label(frame::ReferenceAxisFrame) = "ReferenceAxisFrame($(frame.axis))"
frame_label(frame::CylindricalFrame) = "CylindricalFrame($(frame.axis), $(frame.origin))"
frame_label(frame::PrescribedFrame) = "PrescribedFrame($(frame.f))"


# ---------------------------------------------------------------------------------------- #
# ---------------------------------- Tangents of facets ---------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractTangentRule

XXXX Supertype of the rules by which a load on [`Tangential`](@ref) components finds its
tangent at a point of a facet, from the lifted reference normal there. A tangential
selection is lowered to one of them (see [`lowered_selection`](@ref)), so that the kernel
knows the rule by type.
"""
abstract type AbstractTangentRule end


"""
    ShearDirection(d)

XXXX The tangent of a [`Tangential`](@ref) selection with a direction: the projection of
``d`` onto the facet, normalised (see [`projected_direction`](@ref)).

# Fields
- `d::Vec{3,Float64}`: the direction ``d`` on the physical axes.
"""
struct ShearDirection <: AbstractTangentRule
    d::Vec{PHYSICAL_DIMENSION,Float64}
end


"""
    InPlaneTangent{A,B}()

XXXX The tangent of a [`Tangential`](@ref) selection without a direction on a
two-dimensional mesh whose axes are ``(A, B)``, and the first tangent of an
[`AutomaticFrame`](@ref) there: the in-plane tangent of the user's normal (see
[`in_plane_tangent`](@ref)).
"""
struct InPlaneTangent{A,B} <: AbstractTangentRule end


"""
    NoTangent()

XXXX The tangent of a [`Tangential`](@ref) selection without a direction on a
three-dimensional mesh, where nothing says which way it points: the verification admits
only a value of zero there (see [`tangential_issues`](@ref)), so the load is zero.
"""
struct NoTangent <: AbstractTangentRule end


"""
    CyclicTangent()

XXXX The first tangent of an [`AutomaticFrame`](@ref) on a three-dimensional mesh: with
``k`` the axis along which the normal is largest in magnitude, the projection of
``e_{k+1}`` (cyclically) onto the facet, normalised (see [`cyclic_tangent`](@ref)).
"""
struct CyclicTangent <: AbstractTangentRule end


"""
    CylindricalTangent(a, o)

XXXX The first tangent of a [`CylindricalFrame`](@ref) about the line through ``o`` along
``a`` (see [`circumferential_tangent`](@ref)).

# Fields
- `a::Vec{3,Float64}`: the direction of the axis.
- `o::Vec{3,Float64}`: a point on the axis.
"""
struct CylindricalTangent <: AbstractTangentRule
    a::Vec{PHYSICAL_DIMENSION,Float64}
    o::Vec{PHYSICAL_DIMENSION,Float64}
end


"""
    PrescribedTangent(f)

XXXX The first tangent of a [`PrescribedFrame`](@ref): ``t_1 = f(X, N)``.

# Fields
- `f::F`: the function ``f``.
"""
struct PrescribedTangent{F} <: AbstractTangentRule
    f::F
end


"""
    frame_tangent_rule(frame, reduction)

XXXX Return the [`AbstractTangentRule`](@ref) that finds the first tangent of `frame` on a
mesh placed by `reduction`.
"""
function frame_tangent_rule(::AutomaticFrame, reduction::AbstractDimensionalReduction)
    axes = mesh_axes(reduction)
    if length(axes) == 3
        return CyclicTangent()
    elseif length(axes) == 2
        return InPlaneTangent{axes[1],axes[2]}()
    else
        return NoTangent()
    end
end

frame_tangent_rule(frame::ReferenceAxisFrame, ::AbstractDimensionalReduction) =
    ShearDirection(Vec{PHYSICAL_DIMENSION}(frame.axis))

frame_tangent_rule(frame::CylindricalFrame, ::AbstractDimensionalReduction) =
    CylindricalTangent(
        Vec{PHYSICAL_DIMENSION}(frame.axis),
        Vec{PHYSICAL_DIMENSION}(frame.origin),
    )

frame_tangent_rule(frame::PrescribedFrame, ::AbstractDimensionalReduction) =
    PrescribedTangent(frame.f)


"""
    tangent_vector(rule, n)

XXXX Return the unit tangent that `rule` gives at a point whose lifted reference normal is
`n` (the zero vector for [`NoTangent`](@ref)).
"""
function tangent_vector(rule::ShearDirection, n::Vec)
    # t = (I - n ⊗ n) d / ‖(I - n ⊗ n) d‖; the grid check has made sure that d is never
    # (nearly) parallel to n, so the projection has a length.
    p = projected_direction(rule.d, n)
    t = p / norm(p)
    return t
end

tangent_vector(::InPlaneTangent{A,B}, n::Vec) where {A,B} = in_plane_tangent(n, (A, B))
tangent_vector(::NoTangent, n::Vec) = zero(n)
tangent_vector(::CyclicTangent, n::Vec) = cyclic_tangent(n)


"""
    first_tangent(rule, n, X)

XXXX Return the first tangent ``t_1`` of a frame whose rule is `rule`, at a point with
lifted reference position `X` and lifted reference normal `n`. Most rules need only the
normal (see [`tangent_vector`](@ref)).
"""
first_tangent(rule::AbstractTangentRule, n::Vec, X::Vec) = tangent_vector(rule, n)
first_tangent(rule::CylindricalTangent, n::Vec, X::Vec) =
    circumferential_tangent(rule.a, rule.o, n, X)
first_tangent(rule::PrescribedTangent, n::Vec, X::Vec) =
    Vec{PHYSICAL_DIMENSION}(NTuple{PHYSICAL_DIMENSION,Float64}(rule.f(X, n)))


@doc raw"""
    cyclic_tangent(n)

XXXX Return the first tangent of an [`AutomaticFrame`](@ref) on a three-dimensional facet
with unit normal `n`: with ``k`` the axis along which ``\lvert n_k \rvert`` is largest (the
lowest index breaking ties), the projection of ``e_{k+1}`` (cyclically) onto the facet,
normalised. Since ``\lvert n_{k+1} \rvert \le \lvert n_k \rvert`` and ``n_k^2 + n_{k+1}^2
\le 1``, the projection has a length ``\sqrt{1 - n_{k+1}^2}`` of at least ``1/\sqrt{2}``.
"""
function cyclic_tangent(n::Vec{3,T}) where {T}
    k = dominant_axis(n)
    following = mod1(k + 1, 3)
    e = Vec{3,T}(j -> j == following ? one(T) : zero(T))
    p = projected_direction(e, n)
    t_1 = p / norm(p)
    return t_1
end


"""
    dominant_axis(n)

XXXX Return the axis along which the vector `n` is largest in magnitude, the lowest index
breaking ties.
"""
function dominant_axis(n::Vec{3})
    k = 1
    for j in 2:3
        if abs(n[j]) > abs(n[k])
            k = j
        end
    end
    return k
end


@doc raw"""
    circumferential_tangent(a, o, ν, X)

XXXX Return the first tangent of a [`CylindricalFrame`](@ref) about the line through `o`
along `a`, at a point `X` of a facet with unit normal `ν`: the circumferential direction
``θ = a \times (X - o)`` projected onto the facet and normalised. It does not depend on
the sign of the normal, so it is the same under either convention; the second tangent
``ν \times t_1`` is the one that follows the normal. The grid check makes sure that the
projection has a length (see [`frame_issues_at`](@ref)).
"""
function circumferential_tangent(a::Vec, o::Vec, ν::Vec, X::Vec)
    θ = a × (X - o)
    p = projected_direction(θ, ν)
    t_1 = p / norm(p)
    return t_1
end


@doc raw"""
    projected_direction(d, n)

XXXX Return the projection of the direction `d` onto the plane normal to the unit vector
`n`,

```math
p = (I - n \otimes n) \, d = d - (d \cdot n) \, n ,
```

which is not normalised, so that its length measures how far `d` is from `n`.
"""
projected_direction(d::Vec, n::Vec) = d - (d ⋅ n)*n


@doc raw"""
    in_plane_tangent(n, axes)

XXXX Return the in-plane tangent of a facet of a two-dimensional mesh whose axes are
`axes` ``= (a, b)``, with lifted normal `n`: the normal turned a quarter turn from axis
``a`` towards axis ``b``,

```math
t_1 = -n_b \, e_a + n_a \, e_b ,
```

so that ``t_1 = e_2`` on a face with ``n = e_1`` in plane strain, and ``t_1 = e_3`` (the
axial direction) on the outer face of an axisymmetric body. It is a unit vector because
``n`` lies in the mesh's plane, and ``n \times t_1`` is the fixed direction ``e_a \times
e_b`` off the plane. The kernels pass the user's normal, so the tangent reverses with the
convention.
"""
function in_plane_tangent(n::Vec{3,T}, axes::NTuple{2,Int}) where {T}
    a, b = axes
    t_1 = Vec{3,T}(k -> k == a ? -n[b] : (k == b ? n[a] : zero(T)))
    return t_1
end
