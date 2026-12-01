#=
YYYY
Linear inertia.

The inertial force of a body whose mass per unit reference volume is constant in time, as
it is under the total Lagrangian approach (mass is conserved, and the reference volume does
not change). The density may still vary through the body, given on the binding (see
[`law_parameters`](@ref)). A density that changes with the solution (a porous body taking
in fluid) is a law of its own, with the inputs it depends on.
=#


@doc raw"""
    LinearInertia(; density)

XXXX The inertial force per unit reference volume ``f = ρ_0 \ddot{u}``, with ``ρ_0``
the mass per
unit reference volume. The law is affine in the acceleration, with a symmetric tangent; the
factor that relates the acceleration to the displacement belongs to the time integrator.

# Fields
- `ρ::T`: the density per unit reference volume (kg m⁻³).
"""
struct LinearInertia{T<:Real} <: AbstractLaw
    ρ::T
end


LinearInertia(; density::Real) = LinearInertia(density)


law_inputs(::LinearInertia) = (a = RateOf(FieldValue(VectorField())),)
law_parameters(law::LinearInertia) = (density = law.ρ,)
law_outputs(::LinearInertia) = (f = ReferenceVolumeDensity(VectorField()),)
is_affine(::LinearInertia) = true
tangent_depends_on_step(::LinearInertia) = false
tangent_is_symmetric(::LinearInertia) = true


function constitutive_update(law::LinearInertia, inputs, state_n, step::TimeStep)
    return ((f=law.ρ * inputs.a,), (f=(a=law.ρ,),), nothing)
end
