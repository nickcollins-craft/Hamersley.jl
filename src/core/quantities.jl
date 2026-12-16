#=
YYYY
Quantity tags.

A quantity tag records what a quantity *means*: which physical object it is, which
configuration it is measured per unit of, and how it transforms between configurations.
It says nothing about where the value comes from. The same tag (say `CauchyStress()`) is
carried by the output of a constitutive law, by an interpolated stress field in a mixed
formulation, or by a pulled-back quantity, and the formulation verification checks conjugacy
and
configurations on tags alone.

This file defines the tags, their configurations, the pull-back and push-forward tables,
how tags collapse under small strains, which pairs of tags are work-conjugate, and which
tags a constitutive law's input slot accepts.

Every field declares the tag its value carries, so that every binding of a field to a law
is checked. The vocabulary is open: a field whose meaning the library does not name (a
concentration, a phase field) carries a tag that the user defines as a subtype of
[`AbstractFieldValue`](@ref).
=#


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Tag hierarchy ------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractQuantity

Supertype of every quantity tag.
"""
abstract type AbstractQuantity end


"""
    AbstractFieldValue{S}

XXXX Tags for the point value of a field of shape `S`. Every field declares the tag it
carries (`represents = Temperature()`), and a field whose meaning the library does not name
carries a tag of the user's own:

```julia
struct Concentration <: AbstractFieldValue{ScalarField} end
c = Field(:c, ScalarField(), Lagrange, 1; represents = Concentration())
```

A law whose input means the same thing for several physical quantities (a diffusion law,
for heat and for moisture) names this abstract type in its input slot, rather than one of
its tags, and accepts them all (see [`tag_matches`](@ref)).
"""
abstract type AbstractFieldValue{S<:AbstractFieldShape} <: AbstractQuantity end


"""
    AbstractKinematicQuantity

Tags for kinematic quantities derived from fields by differential operators.
"""
abstract type AbstractKinematicQuantity <: AbstractQuantity end


"""
    AbstractStressMeasure

Tags for stress measures (and the higher-order stresses of gradient theories).
"""
abstract type AbstractStressMeasure <: AbstractQuantity end


"""
    AbstractFluxQuantity

Tags for vector fluxes of scalar quantities, such as heat or pore-fluid fluxes.
"""
abstract type AbstractFluxQuantity <: AbstractQuantity end


"""
    AbstractDensityQuantity

Tags for quantities per unit volume, such as body forces, heat sources and stored
contents.
"""
abstract type AbstractDensityQuantity <: AbstractQuantity end


"""
    AbstractBoundaryQuantity

Tags for quantities prescribed on the boundary by natural boundary conditions.
"""
abstract type AbstractBoundaryQuantity <: AbstractQuantity end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------- Field values ------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    FieldValue{S}()

XXXX A point value of shape `S` with no more specific meaning: an output of a law that is
not the value of any field (a porosity, say), or the value of a field that declares this
generic meaning explicitly. It is a tag like any other, so a field carrying it binds only
to the input slots that ask for it (or for an abstract type it belongs to).
"""
struct FieldValue{S} <: AbstractFieldValue{S} end

FieldValue(::S) where {S<:AbstractFieldShape} = FieldValue{S}()


"""
    Temperature()

XXXX The absolute temperature ``T``.
"""
struct Temperature <: AbstractFieldValue{ScalarField} end


"""
    Pressure()

XXXX A pressure ``p``: a pore pressure, or the hydrostatic pressure of a mixed
displacement–pressure formulation.
"""
struct Pressure <: AbstractFieldValue{ScalarField} end


"""
    MicroRotation()

XXXX The micro-rotation ``ω`` of a Cosserat continuum: a rotation of each material point
that is independent of the displacement. In plane strain it turns about the out-of-plane
axis alone (a field declared with `axes = (3,)`).
"""
struct MicroRotation <: AbstractFieldValue{VectorField} end


@doc raw"""
    AbstractMotion

XXXX Tags for the motion of a body and its time derivatives: the displacement ``u``, the
velocity ``v = \dot{u}`` and the acceleration ``a = \dot{v} = \ddot{u}``.

The three are one family, ordered by the number of time derivatives they are from the
displacement, and the rate of one is the next (see [`rate_of`](@ref)). A law that needs the
acceleration therefore asks for `Acceleration()`, and accepts it however the formulation
obtains it: as `Rate(Value(:u); order = 2)` of a displacement field, or as
`Rate(Value(:v))` of a velocity field. A rate of the wrong order (`Rate(Value(:u))`, a
velocity) is reported rather than silently integrated.
"""
abstract type AbstractMotion <: AbstractFieldValue{VectorField} end


"""
    Displacement()

XXXX The displacement ``u = x - X`` of a material point from its reference position.
"""
struct Displacement <: AbstractMotion end


"""
    Velocity()

XXXX The velocity ``v = \\dot{u}`` of a material point: the rate of its displacement, or
the value of a field that takes the velocity as its unknown.
"""
struct Velocity <: AbstractMotion end


"""
    Acceleration()

XXXX The acceleration ``a = \\dot{v} = \\ddot{u}`` of a material point.
"""
struct Acceleration <: AbstractMotion end


"""
    motion_order(tag)

XXXX Return the number of time derivatives that the motion tagged `tag` is from the
displacement: 0 for [`Displacement`](@ref), 1 for [`Velocity`](@ref) and 2 for
[`Acceleration`](@ref). A kinematic quantity built from a field of the motion is the
derivative of this order of the quantity built from the displacement, so that the small
strain of a velocity field is the strain rate ``\\dot{ε}``.
"""
motion_order(::Displacement) = 0
motion_order(::Velocity) = 1
motion_order(::Acceleration) = 2


# ---------------------------------------------------------------------------------------- #
# --------------------------------- Kinematic quantities --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    MaterialGradient(of)
    MaterialGradient(shape, of)

XXXX The gradient ``∇_0 q`` with respect to the material coordinates ``X`` of a quantity
``q`` of shape `S`, tagged `of`: ``∇_0 u`` is `MaterialGradient(Displacement())`, and
``∇_0 T`` is `MaterialGradient(Temperature())`. The tag of the quantity is kept, so that a
law or a pairing can tell the gradient of the displacement from that of the micro-rotation,
which has the same shape. The shape is given explicitly only when `of` does not carry one
(the gradient of an interpolated stress field, say).

In an input slot, the type `MaterialGradient{S}` accepts the gradient of any quantity of
shape `S` (see [`tag_matches`](@ref)).

# Fields
- `of::Q`: the tag of the quantity whose gradient is taken.
"""
struct MaterialGradient{S<:AbstractFieldShape,Q<:AbstractQuantity} <:
       AbstractKinematicQuantity
    of::Q
end

MaterialGradient(::S, of::Q) where {S<:AbstractFieldShape,Q<:AbstractQuantity} =
    MaterialGradient{S,Q}(of)
MaterialGradient(of::AbstractFieldValue{S}) where {S} = MaterialGradient(S(), of)


"""
    SpatialGradient(of)
    SpatialGradient(shape, of)

XXXX The gradient ``∇_x q`` with respect to the spatial coordinates ``x`` of a quantity
``q`` of shape `S`, tagged `of` (see [`MaterialGradient`](@ref)).

# Fields
- `of::Q`: the tag of the quantity whose gradient is taken.
"""
struct SpatialGradient{S<:AbstractFieldShape,Q<:AbstractQuantity} <:
       AbstractKinematicQuantity
    of::Q
end

SpatialGradient(::S, of::Q) where {S<:AbstractFieldShape,Q<:AbstractQuantity} =
    SpatialGradient{S,Q}(of)
SpatialGradient(of::AbstractFieldValue{S}) where {S} = SpatialGradient(S(), of)


"""
    MaterialDivergence(of)

XXXX The divergence ``\\operatorname{Div} q`` with respect to the material coordinates of a
vector quantity ``q`` tagged `of`: ``\\operatorname{Div} u`` of the displacement, or the
divergence of a flux field in a mixed formulation.

# Fields
- `of::Q`: the tag of the quantity whose divergence is taken.
"""
struct MaterialDivergence{Q<:AbstractQuantity} <: AbstractKinematicQuantity
    of::Q
end


"""
    MaterialSecondGradient(of)
    MaterialSecondGradient(shape, of)

XXXX The second gradient ``∇_0 ∇_0 q`` of a quantity ``q`` of shape `S`, tagged `of`: the
second gradient of the displacement, as it appears in second-gradient continua, or of a
scalar.

# Fields
- `of::Q`: the tag of the quantity whose second gradient is taken.
"""
struct MaterialSecondGradient{S<:AbstractFieldShape,Q<:AbstractQuantity} <:
       AbstractKinematicQuantity
    of::Q
end

MaterialSecondGradient(::S, of::Q) where {S<:AbstractFieldShape,Q<:AbstractQuantity} =
    MaterialSecondGradient{S,Q}(of)
MaterialSecondGradient(of::AbstractFieldValue{S}) where {S} =
    MaterialSecondGradient(S(), of)


"""
    DeformationGradientTensor()

XXXX The deformation gradient ``F = I + ∇_0 u``, a two-point tensor.
"""
struct DeformationGradientTensor <: AbstractKinematicQuantity end


"""
    GreenLagrangeStrainTensor()

XXXX The Green–Lagrange strain ``E = \\tfrac{1}{2}(F^T F - I)``, a material tensor.
"""
struct GreenLagrangeStrainTensor <: AbstractKinematicQuantity end


"""
    CosseratStrainTensor()

XXXX The (non-symmetric) strain of a Cosserat continuum, measuring the deformation
relative to
the micro-rotation: ``ε = ∇u - \\mathcal{E} \\cdot ω`` under small strains, and its
finite-strain counterpart ``Γ = R(ω)^T F - I``. It is measured per unit reference volume.
"""
struct CosseratStrainTensor <: AbstractKinematicQuantity end


"""
    WrynessTensor()

XXXX The curvature (wryness) of the micro-rotation of a Cosserat continuum, conjugate to the
couple stress. Under small strains it is ``κ = ∇ω``, which can also be written directly as
the material gradient of the micro-rotation field.
"""
struct WrynessTensor <: AbstractKinematicQuantity end


"""
    InfinitesimalStrainTensor()

XXXX The infinitesimal strain ``ε = \\operatorname{sym}(∇u)``. It is only meaningful under
[`SmallStrain`](@ref).
"""
struct InfinitesimalStrainTensor <: AbstractKinematicQuantity end


"""
    JacobianDeterminant()

XXXX The volume ratio ``J = \\det F = \\mathrm{d}v / \\mathrm{d}v_0``.
"""
struct JacobianDeterminant <: AbstractKinematicQuantity end


# ---------------------------------------------------------------------------------------- #
# ----------------------------------- Stress measures ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    CauchyStress()

XXXX The Cauchy (true) stress ``σ``: force per unit current area.
"""
struct CauchyStress <: AbstractStressMeasure end


"""
    KirchhoffStress()

XXXX The Kirchhoff stress ``τ = J σ``: a spatial tensor, but per unit *reference* volume.
"""
struct KirchhoffStress <: AbstractStressMeasure end


"""
    FirstPiolaStress()

XXXX The first Piola–Kirchhoff stress ``P = J σ F^{-T}``: force per unit reference area, a
two-point tensor.
"""
struct FirstPiolaStress <: AbstractStressMeasure end


"""
    SecondPiolaStress()

XXXX The second Piola–Kirchhoff stress ``S = F^{-1} P``, a material tensor.
"""
struct SecondPiolaStress <: AbstractStressMeasure end


"""
    CosseratStress()

XXXX The (non-symmetric) force stress of a Cosserat continuum, conjugate to the
[`CosseratStrainTensor`](@ref).
"""
struct CosseratStress <: AbstractStressMeasure end


"""
    CoupleStress()

XXXX The couple stress of a Cosserat continuum, conjugate to the [`WrynessTensor`](@ref).
"""
struct CoupleStress <: AbstractStressMeasure end


"""
    HyperStress()

XXXX The hyperstress (double stress) of a second-gradient continuum, conjugate to the second
gradient ``∇_0 ∇_0 u``.
"""
struct HyperStress <: AbstractStressMeasure end


# ---------------------------------------------------------------------------------------- #
# --------------------------------- Fluxes and densities --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    MaterialFlux()

XXXX A flux ``q_0`` per unit reference area, such as the material heat flux or the material
Darcy flux.
"""
struct MaterialFlux <: AbstractFluxQuantity end


"""
    SpatialFlux()

XXXX A flux ``q`` per unit current area, related to the material flux by the Piola transform
``q_0 = J F^{-1} q``.
"""
struct SpatialFlux <: AbstractFluxQuantity end


"""
    ReferenceVolumeDensity{S}()

XXXX A quantity of shape `S` per unit reference volume, such as a body force ``b_0``, a heat
source ``r_0`` or a stored content.
"""
struct ReferenceVolumeDensity{S} <: AbstractDensityQuantity end

ReferenceVolumeDensity(::S) where {S<:AbstractFieldShape} = ReferenceVolumeDensity{S}()


"""
    SpatialVolumeDensity{S}()

XXXX A quantity of shape `S` per unit current volume, related to the reference density by
``r_0 = J r``.
"""
struct SpatialVolumeDensity{S} <: AbstractDensityQuantity end

SpatialVolumeDensity(::S) where {S<:AbstractFieldShape} = SpatialVolumeDensity{S}()


# ---------------------------------------------------------------------------------------- #
# --------------------------------- Boundary quantities ---------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    ReferenceTraction()

XXXX A traction ``t_0 = P n_0`` per unit reference area.
"""
struct ReferenceTraction <: AbstractBoundaryQuantity end


"""
    SpatialTraction()

XXXX A traction ``t = σ n`` per unit current area. Under finite strains this is a follower
load, pulled back with Nanson's formula.
"""
struct SpatialTraction <: AbstractBoundaryQuantity end


"""
    DoubleForce()

XXXX The double force of a second-gradient continuum, conjugate to the normal derivative
``∂_{n_0} u`` on the boundary.
"""
struct DoubleForce <: AbstractBoundaryQuantity end


"""
    EdgeForce()

XXXX The line force that second-gradient continua carry on sharp edges of the boundary.
"""
struct EdgeForce <: AbstractBoundaryQuantity end


"""
    ReferenceNormalFlux()

XXXX A scalar normal flux ``q_0 \\cdot n_0`` per unit reference area.
"""
struct ReferenceNormalFlux <: AbstractBoundaryQuantity end


"""
    SpatialNormalFlux()

XXXX A scalar normal flux ``q \\cdot n`` per unit current area.
"""
struct SpatialNormalFlux <: AbstractBoundaryQuantity end


"""
    BoundaryPressure()

XXXX A prescribed pressure on the boundary. In flux-based mixed formulations (such as mixed
Darcy flow) the pressure is the *natural* condition, conjugate to the normal component of
the flux test function.
"""
struct BoundaryPressure <: AbstractBoundaryQuantity end


"""
    ReferencePressure()

XXXX A pressure ``p`` acting along the reference normal, ``t_0 = -p \\, n_0`` per unit
reference
area: a dead load, which neither turns with the boundary nor follows its area.
"""
struct ReferencePressure <: AbstractBoundaryQuantity end


"""
    SpatialPressure()

XXXX A pressure ``p`` acting along the current normal, ``t = -p \\, n`` per unit
current area:
the most common follower load (a fluid or confining pressure on a deforming body). Under
finite strains it is pulled back with Nanson's formula, ``-p \\, J F^{-T} n_0`` per unit
reference area, so it depends on the deformation; under small strains it is a
[`ReferencePressure`](@ref).
"""
struct SpatialPressure <: AbstractBoundaryQuantity end


"""
    residual_sign(quantity)

XXXX Return the sign with which a natural condition prescribing the boundary quantity
`quantity` enters the residual, whose other terms are the internal virtual work as written:
``-1`` for a quantity that acts on the body (a traction, a pressure, a double force, an
edge force), so that the residual is internal minus external work, and ``+1`` for a
quantity that leaves the body (a normal flux, positive outwards). This is the internal
representation: the user's sign convention (see [`AbstractSignConvention`](@ref)) is
converted into it, and a [`Robin`](@ref) value takes this sign itself (see
[`robin_slope`](@ref)), so that its coefficient is physical and a positive one resists.

`BoundaryPressure`, the natural condition of a mixed flux formulation, has no sign yet:
which sign it takes depends on how the volume term is written, and no kernel integrates it.
"""
residual_sign(::Union{ReferenceTraction,SpatialTraction,DoubleForce,EdgeForce}) = -1
residual_sign(::Union{ReferencePressure,SpatialPressure}) = -1
residual_sign(::Union{ReferenceNormalFlux,SpatialNormalFlux}) = 1

function residual_sign(quantity::AbstractBoundaryQuantity)
    throw(
        ArgumentError(
            "the sign with which $quantity enters the residual is not yet decided",
        ),
    )
end


# ---------------------------------------------------------------------------------------- #
# -------------------------------------- Time rates -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    RateOf{Q}(quantity)

XXXX The time rate ``\\dot{q}`` of a quantity tagged `Q`. A rate has the same
configuration and the same conjugates as the quantity itself; how it is computed from the
unknowns is the business of the time integrator. A second rate is a rate of a rate,
`RateOf(RateOf(q))`, so that the tag records the order of the derivative. The rates of the
motion are not wrapped at all, but are the next tag of the motion (see [`rate_of`](@ref)).

In the input slot of a law, `quantity` may also be an abstract tag type, so that
`RateOf(AbstractFieldValue{ScalarField})` accepts the rate of any scalar field value (see
[`tag_matches`](@ref)).

# Fields
- `quantity::Q`: the tag of the quantity whose rate is taken, or (in an input slot) an
  abstract tag type.
"""
struct RateOf{Q} <: AbstractQuantity
    quantity::Q

    function RateOf(
        quantity::Q,
    ) where {Q<:Union{AbstractQuantity,Type{<:AbstractQuantity}}}
        # We admit a type only so that an input slot can name a family of quantities; a
        # vertex's own tag is always an instance.
        return new{Q}(quantity)
    end
end


"""
    strip_rate(tag)

XXXX Return the tag underneath any number of [`RateOf`](@ref) wrappers.
"""
strip_rate(tag::AbstractQuantity) = tag
strip_rate(tag::RateOf) = strip_rate(tag.quantity)


"""
    rate_of(tag)
    rate_of(tag, order)

XXXX Return the tag of the time derivative of a quantity tagged `tag`, or of its derivative
of order `order`. A rate is wrapped in [`RateOf`](@ref), except along the motion, where the
rate of the displacement is the velocity and the rate of the velocity is the acceleration.
A rate of `nothing` (a quantity with no tag, or no counterpart) is `nothing`, and the rate
of an abstract tag type (an input slot's pattern) is the pattern of its rates.

The material operators commute with the time derivative (the material coordinates do not
change with time), so the rate of a material gradient, divergence or second gradient of the
motion is the same operator of the next tag of the motion: ``\\dot{(∇_0 u)} = ∇_0 v``, and
in particular ``\\dot{F} = ∇_0 v``. The spatial gradient does not commute
(``\\dot{(∇_x u)} ≠ ∇_x v``, since ``x`` moves), so its rate stays wrapped.
"""
rate_of(::Nothing) = nothing
rate_of(tag::AbstractQuantity) = RateOf(tag)

# The rate of a pattern (an abstract tag type, see `tag_matches`) is the pattern of its
# rates: the rate of `AbstractFieldValue{ScalarField}` matches the first rate of any scalar
# field value. A pattern is never one of the motion's tags, so its rate is always wrapped.
rate_of(pattern::Type{<:AbstractQuantity}) = RateOf(pattern)

# Along the motion: u̇ = v and v̇ = a.
rate_of(::Displacement) = Velocity()
rate_of(::Velocity) = Acceleration()

# The material operators of the motion: (∇_0 u)˙ = ∇_0 v, (Div u)˙ = Div v and so on.
const RateCommutingMotion = Union{Displacement,Velocity}
rate_of(tag::MaterialGradient{S,<:RateCommutingMotion}) where {S} =
    MaterialGradient(S(), rate_of(tag.of))
rate_of(tag::MaterialDivergence{<:RateCommutingMotion}) =
    MaterialDivergence(rate_of(tag.of))
rate_of(tag::MaterialSecondGradient{S,<:RateCommutingMotion}) where {S} =
    MaterialSecondGradient(S(), rate_of(tag.of))

# Ḟ = (I + ∇_0 u)˙ = ∇_0 v.
rate_of(::DeformationGradientTensor) = MaterialGradient(Velocity())

function rate_of(tag, order::Integer)
    # A derivative of order k is k first derivatives taken in turn, so that the motion's
    # own rule applies at each one (ü is the rate of u̇ = v, which is a).
    if order == 0
        return tag
    else
        return rate_of(rate_of(tag), order - 1)
    end
end


# ---------------------------------------------------------------------------------------- #
# ---------------------------------- Matching input slots -------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    tag_matches(expected, supplied)

XXXX Return `true` when a vertex carrying the tag `supplied` may be bound to an input slot
of a constitutive law that declares `expected`.

A slot declares either a tag, which the vertex must carry exactly, or an abstract tag type,
which the vertex's tag must belong to: `Temperature()` accepts only a temperature, while
`AbstractFieldValue{ScalarField}` accepts a temperature, a pressure, or a scalar field
value of the user's own. A rate matches a rate of the same order whose quantity matches, so
that `RateOf(AbstractFieldValue{ScalarField})` accepts the first rate of any scalar field
value. The rates of the motion are tags of the motion (see [`rate_of`](@ref)), so a slot
for the acceleration declares `Acceleration()`.
"""
tag_matches(expected::AbstractQuantity, supplied::AbstractQuantity) = expected == supplied
tag_matches(expected::Type{<:AbstractQuantity}, supplied::AbstractQuantity) =
    supplied isa expected

function tag_matches(expected::RateOf, supplied::RateOf)
    # A rate matches when the quantities beneath it do, which (one wrapper being peeled
    # from each side at a time) also requires the two orders to agree.
    matches = tag_matches(expected.quantity, supplied.quantity)
    return matches
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Configurations ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    quantity_configuration(tag)

XXXX Return the configuration that the quantity tagged `tag` is measured per unit of.
This is
the configuration whose measure the quantity can be integrated against without a
pull-back.

Note that the Kirchhoff stress is a spatial tensor but is measured per unit *reference*
volume, which is why it belongs to the reference configuration here.
"""
quantity_configuration(::AbstractFieldValue) = ConfigurationIndependent()
quantity_configuration(::MaterialGradient) = ReferenceConfiguration()
quantity_configuration(::SpatialGradient) = CurrentConfiguration()
quantity_configuration(::MaterialDivergence) = ReferenceConfiguration()
quantity_configuration(::MaterialSecondGradient) = ReferenceConfiguration()
quantity_configuration(::DeformationGradientTensor) = ReferenceConfiguration()
quantity_configuration(::GreenLagrangeStrainTensor) = ReferenceConfiguration()
quantity_configuration(::InfinitesimalStrainTensor) = ReferenceConfiguration()
quantity_configuration(::CosseratStrainTensor) = ReferenceConfiguration()
quantity_configuration(::WrynessTensor) = ReferenceConfiguration()
quantity_configuration(::CosseratStress) = ReferenceConfiguration()
quantity_configuration(::CoupleStress) = ReferenceConfiguration()
quantity_configuration(::JacobianDeterminant) = ConfigurationIndependent()
quantity_configuration(::CauchyStress) = CurrentConfiguration()
quantity_configuration(::KirchhoffStress) = ReferenceConfiguration()
quantity_configuration(::FirstPiolaStress) = ReferenceConfiguration()
quantity_configuration(::SecondPiolaStress) = ReferenceConfiguration()
quantity_configuration(::HyperStress) = ReferenceConfiguration()
quantity_configuration(::MaterialFlux) = ReferenceConfiguration()
quantity_configuration(::SpatialFlux) = CurrentConfiguration()
quantity_configuration(::ReferenceVolumeDensity) = ReferenceConfiguration()
quantity_configuration(::SpatialVolumeDensity) = CurrentConfiguration()
quantity_configuration(::ReferenceTraction) = ReferenceConfiguration()
quantity_configuration(::SpatialTraction) = CurrentConfiguration()
quantity_configuration(::DoubleForce) = ReferenceConfiguration()
quantity_configuration(::EdgeForce) = ReferenceConfiguration()
quantity_configuration(::ReferenceNormalFlux) = ReferenceConfiguration()
quantity_configuration(::SpatialNormalFlux) = CurrentConfiguration()
quantity_configuration(::BoundaryPressure) = ConfigurationIndependent()
quantity_configuration(::ReferencePressure) = ReferenceConfiguration()
quantity_configuration(::SpatialPressure) = CurrentConfiguration()
quantity_configuration(tag::RateOf) = quantity_configuration(tag.quantity)

# Tags take part in the generic configuration bookkeeping of `configurations.jl`.
configuration(tag::AbstractQuantity) = quantity_configuration(tag)


# ---------------------------------------------------------------------------------------- #
# ------------------------ Transformations between configurations ------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractTransformationRule

Supertype of the rules by which a quantity is mapped between the current and reference
configurations. The rule is a property of the quantity's tensorial character, so users
write `PullBack(q)` and never name the rule themselves.
"""
abstract type AbstractTransformationRule end


"""
    PiolaVectorRule()

XXXX The Piola transform of a flux, ``q_0 = J F^{-1} q``.
"""
struct PiolaVectorRule <: AbstractTransformationRule end


"""
    PiolaStressRule()

XXXX The Piola transform of the Cauchy stress, ``P = J σ F^{-T}``.
"""
struct PiolaStressRule <: AbstractTransformationRule end


"""
    KirchhoffStressRule()

XXXX The map from the Kirchhoff stress to the first Piola–Kirchhoff stress, ``P = τ
F^{-T}``.
"""
struct KirchhoffStressRule <: AbstractTransformationRule end


"""
    CovariantRule()

XXXX The covariant map of a gradient: by the chain rule, ``F`` contracts the derivative
index
only, and the field's own indices are unchanged. For a scalar field this is
``∇_0 T = F^T ∇_x T``; for a vector field, with ``(∇v)_{ij} = ∂v_i/∂x_j``, it is
``∇_0 v = (∇_x v) F``. The push-forward contracts the same index with ``F^{-1}``
(``∇_x T = F^{-T} ∇_0 T``, ``∇_x v = (∇_0 v) F^{-1}``).
"""
struct CovariantRule <: AbstractTransformationRule end


"""
    VolumeDensityRule()

XXXX The map of a volume density, ``r_0 = J r``.
"""
struct VolumeDensityRule <: AbstractTransformationRule end


"""
    NansonRule()

XXXX The map of an area density by Nanson's formula, ``n \\, \\mathrm{d}a = J F^{-T} n_0 \\,
\\mathrm{d}a_0``.
"""
struct NansonRule <: AbstractTransformationRule end


"""
    transformation_rule(tag)

XXXX Return the rule by which the quantity tagged `tag` is pulled back to (or pushed forward
from) the reference configuration, or `nothing` if the quantity has no such map.
"""
transformation_rule(::AbstractQuantity) = nothing
transformation_rule(::SpatialFlux) = PiolaVectorRule()
transformation_rule(::MaterialFlux) = PiolaVectorRule()
transformation_rule(::CauchyStress) = PiolaStressRule()
transformation_rule(::KirchhoffStress) = KirchhoffStressRule()
transformation_rule(::SpatialGradient) = CovariantRule()
transformation_rule(::MaterialGradient) = CovariantRule()
transformation_rule(::SpatialVolumeDensity) = VolumeDensityRule()
transformation_rule(::ReferenceVolumeDensity) = VolumeDensityRule()
transformation_rule(::SpatialTraction) = NansonRule()
transformation_rule(::SpatialNormalFlux) = NansonRule()
transformation_rule(::SpatialPressure) = NansonRule()


"""
    pulled_back(tag)

XXXX Return the tag of the reference-configuration counterpart of the quantity tagged `tag`,
or `nothing` if it has none (for example because it already belongs to the reference
configuration).
"""
pulled_back(::AbstractQuantity) = nothing
pulled_back(::CauchyStress) = FirstPiolaStress()
pulled_back(::KirchhoffStress) = FirstPiolaStress()
pulled_back(::SpatialFlux) = MaterialFlux()
pulled_back(tag::SpatialGradient{S}) where {S} = MaterialGradient(S(), tag.of)
pulled_back(::SpatialVolumeDensity{S}) where {S} = ReferenceVolumeDensity{S}()
pulled_back(::SpatialTraction) = ReferenceTraction()
pulled_back(::SpatialNormalFlux) = ReferenceNormalFlux()
pulled_back(::SpatialPressure) = ReferenceTraction()
pulled_back(tag::AbstractFieldValue) = tag
pulled_back(tag::JacobianDeterminant) = tag
pulled_back(tag::RateOf) = rate_of(pulled_back(tag.quantity))


"""
    pushed_forward(tag)

XXXX Return the tag of the current-configuration counterpart of the quantity tagged
`tag`, or
`nothing` if it has none.
"""
pushed_forward(::AbstractQuantity) = nothing
pushed_forward(::FirstPiolaStress) = CauchyStress()
pushed_forward(::MaterialFlux) = SpatialFlux()
pushed_forward(tag::MaterialGradient{S}) where {S} = SpatialGradient(S(), tag.of)
pushed_forward(::ReferenceVolumeDensity{S}) where {S} = SpatialVolumeDensity{S}()
pushed_forward(::ReferenceTraction) = SpatialTraction()
pushed_forward(::ReferenceNormalFlux) = SpatialNormalFlux()
pushed_forward(::ReferencePressure) = SpatialTraction()
pushed_forward(tag::AbstractFieldValue) = tag
pushed_forward(tag::JacobianDeterminant) = tag
pushed_forward(tag::RateOf) = rate_of(pushed_forward(tag.quantity))



# ---------------------------------------------------------------------------------------- #
# ---------------------------- Canonical tags per assumption ----------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    canonical_quantity(assumption, tag)

XXXX Return the tag that `tag` is equivalent to under `assumption`.

Under [`FiniteStrain`](@ref) every tag is its own canonical form. Under
[`SmallStrain`](@ref) the distinction between configurations vanishes (``F ≈ I``,
``J ≈ 1``), so every stress measure collapses onto the Cauchy stress, every strain
measure onto the infinitesimal strain, and every spatial quantity onto its material
counterpart.
"""
canonical_quantity(::FiniteStrain, tag::AbstractQuantity) = tag
canonical_quantity(::SmallStrain, tag::AbstractQuantity) = tag
canonical_quantity(::SmallStrain, ::KirchhoffStress) = CauchyStress()
canonical_quantity(::SmallStrain, ::FirstPiolaStress) = CauchyStress()
canonical_quantity(::SmallStrain, ::SecondPiolaStress) = CauchyStress()
canonical_quantity(::SmallStrain, ::GreenLagrangeStrainTensor) =
    InfinitesimalStrainTensor()
canonical_quantity(::SmallStrain, ::DeformationGradientTensor) =
    MaterialGradient(Displacement())
canonical_quantity(::SmallStrain, tag::SpatialGradient{S}) where {S} =
    MaterialGradient(S(), tag.of)
canonical_quantity(::SmallStrain, ::SpatialFlux) = MaterialFlux()
canonical_quantity(::SmallStrain, ::SpatialVolumeDensity{S}) where {S} =
    ReferenceVolumeDensity{S}()
canonical_quantity(::SmallStrain, ::SpatialTraction) = ReferenceTraction()
canonical_quantity(::SmallStrain, ::SpatialNormalFlux) = ReferenceNormalFlux()
canonical_quantity(::SmallStrain, ::SpatialPressure) = ReferencePressure()
canonical_quantity(assumption::SmallStrain, tag::RateOf) =
    RateOf(canonical_quantity(assumption, tag.quantity))


"""
    requires_small_strain(tag)

XXXX Return `true` for quantities that are only meaningful under [`SmallStrain`](@ref),
such as
the infinitesimal strain.
"""
requires_small_strain(::AbstractQuantity) = false
requires_small_strain(::InfinitesimalStrainTensor) = true
requires_small_strain(tag::RateOf) = requires_small_strain(tag.quantity)


"""
    is_follower_quantity(tag)

XXXX Return `true` when the boundary quantity tagged `tag` is measured per unit current
area,
so that under finite strains it follows the deformation: its pull-back (by Nanson's
formula) depends on the motion.
"""
is_follower_quantity(tag::AbstractBoundaryQuantity) =
    quantity_configuration(tag) isa CurrentConfiguration


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Work conjugacy ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    is_conjugate_pair(assumption, a, b)

XXXX Return `true` when the canonical tags `a` and `b`, in that order, form a work-conjugate
pair under `assumption`. This is the table that [`are_conjugate`](@ref) consults; it is
written one way round and symmetrised there.

Pairs that hold under either assumption are listed in the two-argument table
`is_conjugate_pair(a, b)`; pairs that hold only under one assumption add a method with
that assumption as the first argument. The table is deliberately conservative: a pair
that is not listed is reported by the formulation verification, and adding a new physical
pairing means
adding a method here.
"""
is_conjugate_pair(::AbstractKinematicAssumption, a, b) = is_conjugate_pair(a, b)

# The material gradient of a field of the motion: ∇_0 u, or ∇_0 v in a velocity formulation.
const MotionGradient = MaterialGradient{VectorField,<:AbstractMotion}

# Under small strains ∇δu : σ = ε(δu) : σ, because σ is symmetric (and ∇δv : σ in a
# velocity formulation, as a virtual power).
is_conjugate_pair(::SmallStrain, ::MotionGradient, ::CauchyStress) = true


# Anything not listed below is not a conjugate pair.
is_conjugate_pair(a, b) = false

# Mechanical pairs: δF : P, ∇_0 δu : P, δE : S, ∇_x δu : σ, ∇_x δu : τ, δε : σ. The
# gradients are those of the motion (the displacement, or the velocity of a virtual power),
# not of any other vector field: ∇δω is paired with the couple stress below.
is_conjugate_pair(::DeformationGradientTensor, ::FirstPiolaStress) = true
is_conjugate_pair(::MotionGradient, ::FirstPiolaStress) = true
is_conjugate_pair(::GreenLagrangeStrainTensor, ::SecondPiolaStress) = true
is_conjugate_pair(::SpatialGradient{VectorField,<:AbstractMotion}, ::CauchyStress) = true
is_conjugate_pair(::SpatialGradient{VectorField,<:AbstractMotion}, ::KirchhoffStress) = true
is_conjugate_pair(::InfinitesimalStrainTensor, ::CauchyStress) = true

# Cosserat continua: δε : σ and δκ : m. Under small strains the wryness is the gradient of
# the micro-rotation, so its gradient may be paired with the couple stress directly.
is_conjugate_pair(::CosseratStrainTensor, ::CosseratStress) = true
is_conjugate_pair(::WrynessTensor, ::CoupleStress) = true
is_conjugate_pair(
    ::SmallStrain,
    ::MaterialGradient{VectorField,MicroRotation},
    ::CoupleStress,
) = true

# Second-gradient continua: ∇∇δu ⋮ hyperstress, or, discretised with an auxiliary gradient
# field ψ ≈ ∇u (a micromorphic formulation), ∇δψ ⋮ hyperstress.
is_conjugate_pair(::MaterialSecondGradient{VectorField,<:AbstractMotion}, ::HyperStress) =
    true
is_conjugate_pair(::MaterialGradient{TensorField}, ::HyperStress) = true

# Scalar transport: ∇δT · flux, in either configuration.
is_conjugate_pair(::MaterialGradient{ScalarField}, ::MaterialFlux) = true
is_conjugate_pair(::SpatialGradient{ScalarField}, ::SpatialFlux) = true

# Values against volume densities: δu · b, δT r, δT (stored content).
is_conjugate_pair(::AbstractFieldValue{S}, ::ReferenceVolumeDensity{S}) where {S} = true
is_conjugate_pair(::AbstractFieldValue{S}, ::SpatialVolumeDensity{S}) where {S} = true

# Mixed formulations: δp Div u, δp (J - 1), and δq · K⁻¹q (a gradient-like output of a
# resistivity law).
is_conjugate_pair(::AbstractFieldValue{ScalarField}, ::MaterialDivergence) = true
is_conjugate_pair(::AbstractFieldValue{ScalarField}, ::JacobianDeterminant) = true
is_conjugate_pair(::MaterialFlux, ::MaterialGradient{ScalarField}) = true

# Values against boundary loads, in the boundary terms that natural and Robin conditions
# become: δu · t, δu · (-p n), δT q_n.
is_conjugate_pair(::AbstractFieldValue{VectorField}, ::ReferenceTraction) = true
is_conjugate_pair(::AbstractFieldValue{VectorField}, ::SpatialTraction) = true
is_conjugate_pair(::AbstractFieldValue{VectorField}, ::ReferencePressure) = true
is_conjugate_pair(::AbstractFieldValue{VectorField}, ::SpatialPressure) = true
is_conjugate_pair(::AbstractFieldValue{ScalarField}, ::ReferenceNormalFlux) = true
is_conjugate_pair(::AbstractFieldValue{ScalarField}, ::SpatialNormalFlux) = true

# Interpolated scalar values against each other, as in penalty or compliance terms δp p/κ.
is_conjugate_pair(::AbstractFieldValue{ScalarField}, ::AbstractFieldValue{ScalarField}) =
    true


"""
    are_conjugate(assumption, test_tag, flux_tag)

XXXX Return `true` when the test-side quantity `test_tag` and the flux `flux_tag` of a
weak term
form a work-conjugate pair under `assumption`.

Both tags are first reduced to their canonical forms (so that, under small strains,
``ε : σ`` and ``∇u : P`` are recognised as the same pairing), and any time rates are
stripped (a rate has the conjugates of the quantity itself). The table is symmetric, which
is what lets stress-based mixed formulations pair an interpolated stress test function
with a strain.
"""
function are_conjugate(
    assumption::AbstractKinematicAssumption,
    test_tag::AbstractQuantity,
    flux_tag::AbstractQuantity,
)
    # Reduce both tags to the forms the table is written in.
    a = strip_rate(canonical_quantity(assumption, test_tag))
    b = strip_rate(canonical_quantity(assumption, flux_tag))

    # The table is written one way round, so we look the pair up in both orders.
    conjugate = is_conjugate_pair(assumption, a, b) || is_conjugate_pair(assumption, b, a)
    return conjugate
end
