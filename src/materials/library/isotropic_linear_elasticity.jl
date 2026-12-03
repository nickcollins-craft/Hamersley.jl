#=
This file contains the isotropic linear elastic small strain model in the Cauchy continuum.
=#


@doc raw"""
    IsotropicLinearElasticity(; bulk_modulus, shear_modulus)

Isotropic linear elasticity,

```math
\Psi = \tfrac{1}{2}C_{ijkl}^{e}ε_{ij}^{e}ε_{kl}^{e}
C_{ijkl}^{e} = (K - \tfrac{2}{3}G)\delta_{ij}\delta_{kl}+G(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk})
\sigma_{ij}=\tfrac{\partial\Psi}{\partialε_{ij}}=C_{ijkl}^{e}ε_{kl}^{e}
```
The constitutive law is affine in ``ε^{e}``, so a problem built using exclusively this law
is linear.

# Fields
- `K::T`: the bulk modulus.
- `G::T`: the shear modulus.
"""
struct IsotropicLinearElasticity{T<:Real} <: AbstractConstitutiveLaw
    K::T
    G::T
end


function IsotropicLinearElasticity(; bulk_modulus::Real, shear_modulus::Real)
    # We first promote the two parameters to a common type so that the type-stability can be exploited.
    K, G = promote(bulk_modulus, shear_modulus)
    # Then we declare the constitutive law with the promoted type.
    constitutive_law = IsotropicLinearElasticity(K, G)
    return constitutive_law
end


# Now we can declare the constitutive law inputs, parameters, and outputs.
constitutive_law_inputs(::IsotropicLinearElasticity) = (ε=InfinitesimalStrainTensor(),)
constitutive_law_parameters(constitutive_law::IsotropicLinearElasticity) =
    (bulk_modulus=constitutive_law.K, shear_modulus=constitutive_law.G)
constitutive_law_outputs(::IsotropicLinearElasticity) = (σ=CauchyStress(),)
# We can also declare the other properties of the constitutive law to ensure that the solver can exploit them.
is_affine(::IsotropicLinearElasticity) = true
tangent_depends_on_step(::IsotropicLinearElasticity) = false
tangent_is_symmetric(::IsotropicLinearElasticity) = true


function constitutive_update(
    constitutive_law::IsotropicLinearElasticity,
    inputs,
    state_n,
    step::TimeStep
)
    ε = inputs.ε
    # UP TO HERE, THIS SEEMS INEFFICIENT
    C = elasticity_tensor(constitutive_law, ε)
    σ = C ⊡ ε
    return ((σ=σ,), (σ=(ε=C,),), nothing)
end


"""
    elasticity_tensor(constitutive_law, ε)

Return the elasticity tensor ``C^e = (K - 2G/3)I⊗I + 2*G\\mathbb{I}^\\text{sym}`` of
`constitutive_law`,.
"""
function elasticity_tensor(
    constitutive_law::IsotropicLinearElasticity,
    ::SymmetricTensor{2,dim,T},
) where {dim,T}
    I = one(SymmetricTensor{2,dim,T})
    C =
        (constitutive_law.K - (2*constitutive_law.G/3))*(I⊗I) +
            2*constitutive_law.G*one(SymmetricTensor{4,dim,T})
    return C
end
