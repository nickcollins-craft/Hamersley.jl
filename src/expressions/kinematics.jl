#=
YYYY
Kinematic vertices.

These vertices build the standard kinematic quantities of continuum mechanics from a
displacement field. They are vertices in their own right (rather than constitutive inputs
computed somewhere else) because their linearisation is where the geometric stiffness of
a finite-strain problem comes from.

Each vertex declares the fields it may be built from ([`accepted_field_quantity`](@ref)),
and its tag follows the field's: the small strain of a velocity field is the strain rate
``\dot{ε}``, tagged as such, since ``ε`` is linear in the field. The other vertices are
not linear in it (``F = I + ∇_0 u`` has a constant part, and ``E`` and ``J`` are
nonlinear), so they are built from the displacement alone; the rate of ``F`` is the
material gradient of the velocity, ``\dot{F} = ∇_0 v``, written as
`ReferenceGradient(:v)`. A vertex of any other field has no tag, and the formulation
verification reports it.
=#


"""
    AbstractKinematicVertex

XXXX Vertices that compute a kinematic quantity from a field of the motion (see
[`accepted_field_quantity`](@ref)).
"""
abstract type AbstractKinematicVertex <: AbstractVertex end


"""
    DeformationGradient(field)

XXXX The deformation gradient ``F = I + ∇_0 u`` of the displacement field `field`.

# Fields
- `field::Symbol`: the name of the displacement field ``u``.
"""
struct DeformationGradient <: AbstractKinematicVertex
    field::Symbol
end


"""
    GreenLagrangeStrain(field)

XXXX The Green–Lagrange strain ``E = \\tfrac{1}{2}(F^T F - I)`` of the displacement field
`field`.

# Fields
- `field::Symbol`: the name of the displacement field ``u``.
"""
struct GreenLagrangeStrain <: AbstractKinematicVertex
    field::Symbol
end


"""
    InfinitesimalStrain(field)

XXXX The infinitesimal strain ``ε = \\operatorname{sym}(∇u)`` of the displacement field
`field`, or the strain rate ``\\dot{ε} = \\operatorname{sym}(∇v)`` of a velocity field (and
its rate of an acceleration field). It is only meaningful under [`SmallStrain`](@ref).

# Fields
- `field::Symbol`: the name of the field of the motion, ``u`` or ``v``.
"""
struct InfinitesimalStrain <: AbstractKinematicVertex
    field::Symbol
end


"""
    VolumeRatio(field)

XXXX The volume ratio ``J = \\det F`` of the displacement field `field`. Under small
strains it
is linearised to ``J ≈ 1 + \\operatorname{tr} ε``.

# Fields
- `field::Symbol`: the name of the displacement field ``u``.
"""
struct VolumeRatio <: AbstractKinematicVertex
    field::Symbol
end


operand_field(vertex::AbstractKinematicVertex) = vertex.field

"""
    accepted_field_quantity(vertex)

XXXX Return the tag, or abstract tag type, of the fields that the kinematic vertex `vertex`
may be built from (compared by [`tag_matches`](@ref)). The small strain, being linear in its
field, accepts any field of the motion; the others accept only the displacement.
"""
accepted_field_quantity(::AbstractKinematicVertex) = Displacement
accepted_field_quantity(::InfinitesimalStrain) = AbstractMotion


"""
    displacement_quantity(vertex)

XXXX Return the tag of the quantity that the kinematic vertex `vertex` computes from the
displacement: ``F``, ``E``, ``ε`` or ``J``.
"""
displacement_quantity(::DeformationGradient) = DeformationGradientTensor()
displacement_quantity(::GreenLagrangeStrain) = GreenLagrangeStrainTensor()
displacement_quantity(::InfinitesimalStrain) = InfinitesimalStrainTensor()
displacement_quantity(::VolumeRatio) = JacobianDeterminant()


quantity(vertex::AbstractKinematicVertex, fields::Tuple) =
    field_quantity(field -> kinematic_quantity(vertex, field), vertex, fields)


"""
    kinematic_quantity(vertex, field)

XXXX Return the tag of the kinematic vertex `vertex` built from `field`: the quantity it
computes from the displacement, differentiated in time as many times as the field is from
the displacement (so ``\\dot{ε}`` of a velocity field), or `nothing` when `vertex` may not
be built from `field` (the formulation verification reports that).
"""
function kinematic_quantity(vertex::AbstractKinematicVertex, field::Field)
    # A field the vertex does not accept gives no tag, as an undeclared field gives none.
    field_tag = field_value_quantity(field)
    if !tag_matches(accepted_field_quantity(vertex), field_tag)
        return nothing
    end

    # Only fields of the motion are accepted, so the field's tag has a motion order.
    tag = rate_of(displacement_quantity(vertex), motion_order(field_tag))
    return tag
end

vertex_fields(vertex::AbstractKinematicVertex, ::AbstractKinematicAssumption) =
    [operand_field(vertex)]

subvertices(::AbstractKinematicVertex) = ()


"""
    is_affine(vertex, assumption)

XXXX Return `true` when the value of `vertex` is an affine function of the fields it
depends on
under `assumption`.

``F = I + ∇_0 u`` and ``ε`` are affine in ``u``. ``E`` and ``J`` are not under finite
strains, but under small strains they are linearised (to ``ε`` and ``1 + \\operatorname{tr}
ε``) and so are affine.
"""
is_affine(::DeformationGradient, ::AbstractKinematicAssumption) = true
is_affine(::InfinitesimalStrain, ::AbstractKinematicAssumption) = true
is_affine(::GreenLagrangeStrain, ::SmallStrain) = true
is_affine(::GreenLagrangeStrain, ::FiniteStrain) = false
is_affine(::VolumeRatio, ::SmallStrain) = true
is_affine(::VolumeRatio, ::FiniteStrain) = false
