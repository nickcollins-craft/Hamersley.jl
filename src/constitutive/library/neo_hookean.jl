#=
YYYY
Compressible neo-Hookean hyperelasticity under finite strains.

The first finite-strain law in the library: a deformation gradient in, a first
Piola–Kirchhoff stress out. The stress and its (symmetric) tangent are the first and second
derivatives of the stored energy, taken by automatic differentiation, so that the two are
consistent by construction. In two dimensions it is the plane-strain law.
=#


@doc raw"""
    NeoHookean(; shear_modulus, first_lame_parameter, density = nothing)

XXXX A compressible neo-Hookean material, with stored energy

```math
Ψ(F) = \frac{μ}{2} (\operatorname{tr}(F^T F) - 3) - μ \ln J + \frac{λ}{2} (\ln J)^2,
\qquad J = \det F,
```

and first Piola–Kirchhoff stress ``P = ∂Ψ/∂F``. The law is nonlinear in ``F`` and its
tangent ``∂^2 Ψ / ∂F ∂F`` is symmetric.

The density is optional: the stress never reads it, and it is there for the inertial force
of the body, which [`inertia`](@ref) builds from it.

# Fields
- `μ::T`: the shear modulus (Pa).
- `λ::T`: the first Lamé parameter (Pa).
- `ρ::R`: the density per unit reference volume (kg m⁻³), or `nothing` when it is not
  given.

# References
Holzapfel, G. A. (2000), *Nonlinear Solid Mechanics*, Chapter 6.
"""
struct NeoHookean{T<:Real,R<:Union{Nothing,T}} <: AbstractConstitutiveLaw
    μ::T
    λ::T
    ρ::R
end


function NeoHookean(;
    shear_modulus::Real,
    first_lame_parameter::Real,
    density::Union{Nothing,Real}=nothing,
)
    # We promote the parameters given to a common type so that the struct is concrete; a
    # density that is not given stays `nothing`.
    if density === nothing
        μ, λ = promote(shear_modulus, first_lame_parameter)
        law = NeoHookean(μ, λ, nothing)
    else
        μ, λ, ρ = promote(shear_modulus, first_lame_parameter, density)
        law = NeoHookean(μ, λ, ρ)
    end
    return law
end


constitutive_law_inputs(::NeoHookean) = (F=DeformationGradientTensor(),)
# A law without a density declares only its moduli as parameters that may vary (the bound
# `T<:Real` keeps this method more specific than the general one).
constitutive_law_parameters(law::NeoHookean{T,Nothing}) where {T<:Real} =
    (shear_modulus=law.μ, first_lame_parameter=law.λ)
constitutive_law_parameters(law::NeoHookean) =
    (shear_modulus=law.μ, first_lame_parameter=law.λ, density=law.ρ)
density(law::NeoHookean) = law.ρ
constitutive_law_outputs(::NeoHookean) = (P=FirstPiolaStress(),)
tangent_is_symmetric(::NeoHookean) = true


"""
    stored_energy(law, F)

XXXX Return the stored energy ``Ψ(F)`` of `law`. The constant is chosen so that the energy
vanishes at ``F = I`` in the dimension of `F` (in plane strain, ``\\operatorname{tr}(F^T F)
- 2`` equals the three-dimensional ``\\operatorname{tr}(F^T F) - 3``).
"""
function stored_energy(law::NeoHookean, F::Tensor{2,dim}) where {dim}
    J = det(F)
    return law.μ / 2 * (tr(tdot(F)) - dim) - law.μ * log(J) + law.λ / 2 * log(J)^2
end


function constitutive_update(law::NeoHookean, inputs, state_n, step::TimeStep)
    F = inputs.F
    J = det(F)
    if !(J > 0)
        throw(
            ArgumentError(
                "the deformation gradient has det F = $J; a neo-Hookean material needs " *
                    "det F > 0",
            ),
        )
    end
    ∂P∂F, P = Tensors.hessian(G -> stored_energy(law, G), F, :all)
    return ((P=P,), (P=(F=∂P∂F,),), nothing)
end
