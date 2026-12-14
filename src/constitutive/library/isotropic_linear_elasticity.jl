#=
This file contains the isotropic linear elastic small strain model in the Cauchy continuum.
=#


@doc raw"""
    IsotropicLinearElasticity(; bulk_modulus, shear_modulus, density = nothing)

XXXX Isotropic linear elasticity,

```math
\begin{aligned}
\Psi &= \tfrac{1}{2}C_{ijkl}^{e}ε_{ij}^{e}ε_{kl}^{e},\\
C_{ijkl}^{e} &= (K - \tfrac{2}{3}G)\delta_{ij}\delta_{kl} + G(\delta_{ik}\delta_{jl}+\delta_{il}\delta_{jk}),\\
\sigma_{ij} &= \tfrac{\partial\Psi}{\partialε_{ij}}=C_{ijkl}^{e}ε_{kl}^{e}.
\end{aligned}
```
The constitutive law is affine in ``ε^{e}``, so a problem built using exclusively this law
is linear.

The density is optional. The law never reads it to compute the stress: it is there for the
inertial force of the body, which [`inertia`](@ref) builds from it, so a quasi-static
problem may leave it out.

# Fields
- `K::T`: the bulk modulus.
- `G::T`: the shear modulus.
- `ρ::R`: the density per unit reference volume (kg m⁻³), or `nothing` when it is not
  given.
"""
struct IsotropicLinearElasticity{T<:Real,R<:Union{Nothing,T}} <: AbstractConstitutiveLaw
    K::T
    G::T
    ρ::R
end


function IsotropicLinearElasticity(;
    bulk_modulus::Real,
    shear_modulus::Real,
    density::Union{Nothing,Real}=nothing,
)
    # We check if the density has been supplied:
    if density === nothing
        # We promote the two parameters, K and G, to a common type so that the
        # type-stability can be exploited.
        K, G = promote(bulk_modulus, shear_modulus)
        # Then we declare the constitutive law with the promoted type.
        constitutive_law = IsotropicLinearElasticity(K, G, nothing)
    else
        # We promote the three parameters to a common type so that the type-stability can
        # be exploited.
        K, G, ρ = promote(bulk_modulus, shear_modulus, density)
        # Then we declare the constitutive law with the promoted type.
        constitutive_law = IsotropicLinearElasticity(K, G, ρ)
    end
    return constitutive_law
end


# Now we can declare the constitutive law inputs
constitutive_law_inputs(::IsotropicLinearElasticity) = (ε=InfinitesimalStrainTensor(),)
# The parameters depend on whether the density is passed or not. A law without a density
# (its second type parameter is `Nothing`) declares only the moduli, so that a binding
# cannot give a varying density to it. The bound `T<:Real` must be repeated here: without
# it the method would not be more specific than the general one, and the two would be
# ambiguous.
constitutive_law_parameters(constitutive_law::IsotropicLinearElasticity{T,Nothing}) where {
    T<:Real,
} = (bulk_modulus=constitutive_law.K, shear_modulus=constitutive_law.G)
constitutive_law_parameters(constitutive_law::IsotropicLinearElasticity) = (
    bulk_modulus=constitutive_law.K,
    shear_modulus=constitutive_law.G,
    density=constitutive_law.ρ,
)
# The density, which the inertial force reads (it is `nothing` when it was not given).
density(constitutive_law::IsotropicLinearElasticity) = constitutive_law.ρ
# The output is the Cauchy stress tensor.
constitutive_law_outputs(::IsotropicLinearElasticity) = (σ=CauchyStress(),)
# We can also declare the other properties of the constitutive law to ensure that the solver
# can exploit them.
is_affine(::IsotropicLinearElasticity) = true
tangent_depends_on_step(::IsotropicLinearElasticity) = false
tangent_is_symmetric(::IsotropicLinearElasticity) = true


# Here we declare the constitutive update function, which is to say the function that
# produces the outputs specified by constitutive_law_outputs, given the inputs specified by
# constitutive_law_inputs. We input the constitutive law, the inputs, the state at the
# previous time step (this doesn't actually matter for this law, but it is the general
# form), and the time step (this is also unimportant in quasi-static systems, but it is
# important in dynamic systems).
function constitutive_update(
    constitutive_law::IsotropicLinearElasticity,
    inputs,
    state_n,
    step::TimeStep
)
    # We first compute the elasticity tensor, which is constant for this constitutive law.
    C = elasticity_tensor(constitutive_law)
    # Then we compute the Cauchy stress tensor
    σ = C ⊡ inputs.ε
    # We return in the form ((outputs,), (tangents,), state_new). As there is no state to
    # update, we return `nothing` for the new state.
    return ((σ=σ,), (σ=(ε=C,),), nothing)
end


"""
    elasticity_tensor(constitutive_law)

Return the elasticity tensor ``C^e = (K - 2G/3)\\delta_{ij}\\delta_{kl} +
G(\\delta_{ik}\\delta_{jl}+\\delta_{il}\\delta_{jk})`` of `constitutive_law`.
"""
function elasticity_tensor(constitutive_law::IsotropicLinearElasticity{T}) where {T}
    I = one(SymmetricTensor{2,3,T})
    C =
        (constitutive_law.K - (2*constitutive_law.G/3))*(I⊗I) +
            2*constitutive_law.G*one(SymmetricTensor{4,3,T})
    return C
end
