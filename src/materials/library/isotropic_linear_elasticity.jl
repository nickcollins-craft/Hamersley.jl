#=
YYYY
Isotropic linear elasticity under small strains.

The simplest law in the library: an infinitesimal strain in, a Cauchy stress out, affine
and with a symmetric (and constant) tangent. In two dimensions it is the plane-strain law,
since the out-of-plane strain is zero.
=#


@doc raw"""
    IsotropicLinearElasticity(; first_lame_parameter, shear_modulus)

XXXX Isotropic linear elasticity,

```math
σ = λ \operatorname{tr}(ε) I + 2 μ ε,
```

which derives from the stored energy
``Ψ = \tfrac{λ}{2} (\operatorname{tr} ε)^2 + μ \, ε : ε``.
The law is affine in ``ε``, so a problem built only from it (under small strains) is
linear.

# Fields
- `λ::T`: the first Lamé parameter (Pa).
- `μ::T`: the shear modulus (Pa).
"""
struct IsotropicLinearElasticity{T<:Real} <: AbstractLaw
    λ::T
    μ::T
end


function IsotropicLinearElasticity(; first_lame_parameter::Real, shear_modulus::Real)
    # We promote the two parameters to a common type so that the struct is concrete.
    λ, μ = promote(first_lame_parameter, shear_modulus)
    law = IsotropicLinearElasticity(λ, μ)
    return law
end


law_inputs(::IsotropicLinearElasticity) = (ε = InfinitesimalStrainTensor(),)
law_parameters(law::IsotropicLinearElasticity) =
    (first_lame_parameter = law.λ, shear_modulus = law.μ)
law_outputs(::IsotropicLinearElasticity) = (σ = CauchyStress(),)
is_affine(::IsotropicLinearElasticity) = true
tangent_depends_on_step(::IsotropicLinearElasticity) = false
tangent_is_symmetric(::IsotropicLinearElasticity) = true


function constitutive_update(
    law::IsotropicLinearElasticity,
    inputs,
    state_n,
    step::TimeStep,
)
    ε = inputs.ε
    C = elasticity_tensor(law, ε)
    σ = C ⊡ ε
    return ((σ=σ,), (σ=(ε=C,),), nothing)
end


"""
    elasticity_tensor(law, ε)

XXXX Return the elasticity tensor ``C = λ I ⊗ I + 2 μ \\mathbb{I}^\\text{sym}`` of `law`, of the
dimension and number type of the strain `ε`.
"""
function elasticity_tensor(
    law::IsotropicLinearElasticity,
    ::SymmetricTensor{2,dim,T},
) where {dim,T}
    I = one(SymmetricTensor{2,dim,T})
    C = law.λ * (I ⊗ I) + 2 * law.μ * one(SymmetricTensor{4,dim,T})
    return C
end
