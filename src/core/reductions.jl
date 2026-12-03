#=
YYYY
Dimensional reductions.

Constitutive laws in Hamersley are written in three dimensions, as they are in the papers
they come from, but a mesh is usually made with as few dimensions as the problem allows: a
long body in plane strain is meshed in its cross-section, a body of revolution in its
meridian plane, and an oedometric column along its axis. A dimensional reduction says how
the mesh sits in three-dimensional space, so that every quantity that a field operator
produces (a value, a gradient, a strain, a deformation gradient) can be *lifted* into
three dimensions before anything reads it. Laws, kinematic maps and weak terms then only
ever see three-dimensional quantities, and a law is written once.

A reduction states three things:

1. where the mesh's coordinate directions sit among the three physical axes
   ([`mesh_axes`](@ref)). Every derivative along a physical axis that the mesh does not
   carry vanishes (the body does not vary along it), except for the terms that the
   curvature of the coordinates adds (the hoop terms of a body of revolution);
2. where the components of a vector field sit among the three physical axes, by default
   along the mesh's own directions (see [`field_axes`](@ref)). A component that a field
   does not carry is zero: that is what makes the strain plane;
3. how much physical volume a unit of the mesh's measure stands for
   ([`measure_factor`](@ref)): a unit thickness in plane strain, a unit cross-section in
   uniaxial strain, and the ``2 π r`` of a full revolution in axisymmetry.

A problem on a three-dimensional grid needs no reduction (it declares [`NoReduction`](@ref)
by default); a problem on a grid of fewer dimensions must declare one, which is checked
against the grid (see [`grid_dimension_issues`](@ref)).

Plane stress is not a reduction in this sense: its out-of-plane strain is unknown, and
is fixed by the material through ``σ_{33} = 0``, so it belongs with the laws rather than
with the kinematics.
=#


"""
    PHYSICAL_DIMENSION

The dimension of the space that every lifted quantity lives in, and that every
constitutive law is written in.
"""
const PHYSICAL_DIMENSION = 3


"""
    AbstractDimensionalReduction

Supertype of the ways a mesh can sit in three-dimensional space.
"""
abstract type AbstractDimensionalReduction end


"""
    NoReduction()

XXXX The mesh is three-dimensional: its coordinates are the physical axes ``(x_1, x_2,
x_3)``, and lifting changes nothing. This is the default of every [`Problem`](@ref).
"""
struct NoReduction <: AbstractDimensionalReduction end


@doc raw"""
    PlaneStrain()

XXXX A body that is long in ``x_3`` and loaded uniformly along it, meshed in the
``(x_1, x_2)`` plane. Nothing varies along ``x_3``, and the displacement has no component
along it, so

```math
∇u = \begin{pmatrix}
  ∂_1 u_1 & ∂_2 u_1 & 0 \\
  ∂_1 u_2 & ∂_2 u_2 & 0 \\
  0 & 0 & 0
\end{pmatrix}, \qquad ε_{33} = ε_{13} = ε_{23} = 0, \qquad F_{33} = 1 .
```

The out-of-plane stress ``σ_{33}`` is whatever the law returns: it does no virtual work
(``δε_{33} = 0``), but it is there to be output or read by another law. Integrals are per
unit thickness along ``x_3``.
"""
struct PlaneStrain <: AbstractDimensionalReduction end


@doc raw"""
    UniaxialStrain()

XXXX A body that deforms along ``x_1`` alone (an oedometric column, a one-dimensional
wave), meshed along ``x_1``. Every component of ``∇u`` other than ``∂_1 u_1`` vanishes, and
integrals are per unit cross-section.
"""
struct UniaxialStrain <: AbstractDimensionalReduction end


@doc raw"""
    Axisymmetric()

XXXX A body of revolution about the ``z`` axis, loaded symmetrically, meshed in its
meridian
plane with the mesh's first coordinate the radius ``r ≥ 0`` and its second the axial
coordinate ``z``. Quantities are lifted into the right-handed cylindrical basis
``(e_r, e_θ, e_z)``, so the mesh's directions sit on the physical axes 1 and 3, and the
hoop direction on axis 2. Nothing varies with ``θ``, but the basis turns with it, which
adds hoop terms to the gradient of a vector field ``u = u_r e_r + u_θ e_θ + u_z e_z``:

```math
∇u = \begin{pmatrix}
  ∂_r u_r & -u_θ / r & ∂_z u_r \\
  ∂_r u_θ & u_r / r & ∂_z u_θ \\
  ∂_r u_z & 0 & ∂_z u_z
\end{pmatrix} .
```

A vector field carries ``(u_r, u_z)`` by default; one that also carries the swirl ``u_θ``
(torsion) says so with `axes = (1, 2, 3)` (see [`Field`](@ref)). Integrals are over the
whole body of revolution, ``\mathrm{d}V = 2 π r \, \mathrm{d}r \, \mathrm{d}z``, so a
prescribed traction acts all the way around.

On the axis itself (``r = 0``) the hoop terms are taken in their limits, ``u_r / r → ∂_r
u_r`` and ``u_θ / r → ∂_r u_θ``, which hold when the field vanishes there, as a body of
revolution requires.
"""
struct Axisymmetric <: AbstractDimensionalReduction end


"""
    mesh_axes(reduction)

XXXX Return the physical axes on which the coordinate directions of the mesh sit, in the
order of the mesh's coordinates.
"""
mesh_axes(::NoReduction) = (1, 2, 3)
mesh_axes(::PlaneStrain) = (1, 2)
mesh_axes(::UniaxialStrain) = (1,)
mesh_axes(::Axisymmetric) = (1, 3)


"""
    mesh_dimension(reduction)

XXXX Return the spatial dimension of the grids that `reduction` applies to.
"""
mesh_dimension(reduction::AbstractDimensionalReduction) = length(mesh_axes(reduction))


"""
    reduction_label(reduction)

XXXX Return how messages refer to `reduction`, as it is written in a problem.
"""
reduction_label(reduction::AbstractDimensionalReduction) =
    "$(nameof(typeof(reduction)))()"


"""
    reductions_for_dimension(dimension)

XXXX Return the reductions that apply to a grid of spatial dimension `dimension`, as they
are
written in a problem, for messages that list the valid choices.
"""
function reductions_for_dimension(dimension::Integer)
    candidates = (NoReduction(), PlaneStrain(), Axisymmetric(), UniaxialStrain())
    labels = String[
        "reduction = $(reduction_label(candidate))" for
        candidate in candidates if mesh_dimension(candidate) == dimension
    ]
    return labels
end


@doc raw"""
    measure_factor(reduction, X)

XXXX Return the physical volume (or area, on a boundary) that a unit of the mesh's
measure stands for at the reference position `X`: ``1`` for every reduction but
[`Axisymmetric`](@ref), whose full revolution gives ``2 π r``, with ``r = X_1``.
"""
measure_factor(::AbstractDimensionalReduction, X) = 1.0
measure_factor(::Axisymmetric, X) = 2π*X[1]


"""
    check_axes(axes)

XXXX Throw an `ArgumentError` unless `axes` is a non-empty, strictly increasing tuple of
physical axes (each between 1 and [`PHYSICAL_DIMENSION`](@ref)).
"""
function check_axes(axes::Tuple)
    if isempty(axes) || !all(axis -> axis isa Integer, axes)
        throw(ArgumentError("axes must be a non-empty tuple of integers, got $axes"))
    end
    if !all(axis -> 1 <= axis <= PHYSICAL_DIMENSION, axes)
        throw(
            ArgumentError(
                "axes must lie between 1 and $PHYSICAL_DIMENSION (the physical axes), " *
                    "got $axes",
            ),
        )
    end
    if !issorted(axes; lt=<=)
        throw(ArgumentError("axes must be strictly increasing, got $axes"))
    end
    return nothing
end
