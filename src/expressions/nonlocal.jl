#=
YYYY
Nonlocal averages.

An integral-type nonlocal model replaces a local quantity ``e`` by its weighted average
over a neighbourhood,

```math
\\tilde{e}(X) = \\frac{∫_{Ω_0} α(|X - ξ|) \\, e(ξ) \\, \\mathrm{d}V_ξ}
                    {∫_{Ω_0} α(|X - ξ|) \\, \\mathrm{d}V_ξ},
```

as in nonlocal damage (Pijaudier-Cabot and Bažant) or Eringen's integral elasticity. In
the formulation graph the average is one more vertex: it carries the tag of what it
averages, depends on the same fields, and is affine whenever its input is, since averaging
is linear. Distances are measured in the reference configuration, as every integral is
under the total Lagrangian approach.

What makes it different is evaluation: its value at a quadrature point depends on the
values of its input at every quadrature point within the kernel's interaction radius, so
it cannot be evaluated one cell at a time. Assembly therefore runs in passes (see
`assembly/kernels.jl`): the inputs of every average are evaluated everywhere first, then
averaged with precomputed neighbour lists (see `discretisation/nonlocal.jl`), and only then
are the laws that consume the averages evaluated. The PDE alternative, an implicit-gradient
formulation (``\\tilde{e} - c ∇^2 \\tilde{e} = e``), needs none of this: it is an ordinary
field with its own equation.
=#


# ---------------------------------------------------------------------------------------- #
# ---------------------------------------- Kernels --------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractNonlocalKernel

Supertype of the weight functions ``α(r)`` of nonlocal averages.
"""
abstract type AbstractNonlocalKernel end


"""
    BellKernel(radius)

XXXX The bell-shaped kernel ``α(r) = (1 - r^2/R^2)^2`` for ``r < R``, and zero beyond, of
Pijaudier-Cabot and Bažant.

# Fields
- `R::Float64`: the interaction radius ``R``.

# References
Bažant, Z. P. and Jirásek, M. (2002), Nonlocal integral formulations of plasticity and
damage: survey of progress, *Journal of Engineering Mechanics* 128(11), 1119–1149.
"""
struct BellKernel <: AbstractNonlocalKernel
    R::Float64

    function BellKernel(radius::Real)
        # A kernel without a positive radius averages over nothing.
        if !(radius > 0)
            throw(ArgumentError("BellKernel needs a positive radius, got $radius"))
        end
        return new(Float64(radius))
    end
end


"""
    GaussianKernel(length; cutoff = 3.0)

XXXX The Gaussian kernel ``α(r) = \\exp(-r^2 / (2 ℓ^2))``, truncated at ``r = c ℓ`` so
that the
neighbourhood of a point is finite.

# Fields
- `ℓ::Float64`: the internal length ``ℓ``.
- `c::Float64`: the cutoff, in multiples of ``ℓ``.
"""
struct GaussianKernel <: AbstractNonlocalKernel
    ℓ::Float64
    c::Float64

    function GaussianKernel(length::Real; cutoff::Real=3.0)
        # Both the length and the cutoff must be positive for the neighbourhood to exist.
        if !(length > 0) || !(cutoff > 0)
            throw(
                ArgumentError(
                    "GaussianKernel needs a positive length and cutoff, got $length " *
                        "and $cutoff",
                ),
            )
        end
        return new(Float64(length), Float64(cutoff))
    end
end


"""
    interaction_radius(kernel)

XXXX Return the distance beyond which `kernel` vanishes: the radius of the
neighbourhood that
a point's average reads.
"""
interaction_radius(kernel::BellKernel) = kernel.R
interaction_radius(kernel::GaussianKernel) = kernel.c*kernel.ℓ


"""
    kernel_value(kernel, r)

XXXX Return ``α(r)`` for `kernel`.
"""
function kernel_value(kernel::BellKernel, r::Real)
    # (1 - r²/R²)² inside the radius, zero outside.
    if r >= kernel.R
        return 0.0
    end
    α = (1 - (r/kernel.R)^2)^2
    return α
end

function kernel_value(kernel::GaussianKernel, r::Real)
    # exp(-r²/2ℓ²) inside the cutoff, zero outside.
    if r >= interaction_radius(kernel)
        return 0.0
    end
    α = exp(-(r^2)/(2*kernel.ℓ^2))
    return α
end


"""
    kernel_integral(kernel, dimension)

XXXX Return ``∫ α(|x|) \\, \\mathrm{d}x`` over the whole space of dimension `dimension`: the
normalisation of an average far from the boundary. For the Gaussian kernel this is the
integral of the untruncated kernel, ``(2π)^{d/2} ℓ^d``, which the truncation at ``3ℓ``
changes by less than about 1 % in three dimensions.

# References
For the bell kernel, ``16R/15``, ``πR^2/3`` and ``32πR^3/105`` in one, two and three
dimensions.
"""
function kernel_integral(kernel::BellKernel, dimension::Integer)
    R = kernel.R
    if dimension == 1
        return 16*R/15
    elseif dimension == 2
        return π*R^2/3
    elseif dimension == 3
        return 32*π*R^3/105
    else
        throw(ArgumentError("nonlocal averages are defined in 1, 2 or 3 dimensions"))
    end
end

function kernel_integral(kernel::GaussianKernel, dimension::Integer)
    if !(1 <= dimension <= 3)
        throw(ArgumentError("nonlocal averages are defined in 1, 2 or 3 dimensions"))
    end
    integral = (2π)^(dimension/2)*kernel.ℓ^dimension
    return integral
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------- Treatment of the boundary ------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractBoundaryTreatment

Supertype of the ways an average treats the part of its neighbourhood that lies outside
the body.
"""
abstract type AbstractBoundaryTreatment end


"""
    Renormalised()

XXXX Divide by the integral of the kernel over the part of the neighbourhood inside the
body,
so that the average of a constant is that constant everywhere, including near the
boundary. This is the usual choice.
"""
struct Renormalised <: AbstractBoundaryTreatment end


"""
    Truncated()

XXXX Divide by the integral of the kernel over the whole space (see
[`kernel_integral`](@ref)),
so that near the boundary the average is reduced by the part of the neighbourhood that
lies outside the body. Eringen's integral elasticity is usually written this way.
"""
struct Truncated <: AbstractBoundaryTreatment end


# ---------------------------------------------------------------------------------------- #
# --------------------------------------- The vertex ------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    NonlocalAverage(vertex; kernel, boundary = Renormalised())

XXXX The nonlocal average of `vertex` with the weight function `kernel`, over the reference
configuration.

# Fields
- `vertex::N`: the vertex averaged.
- `kernel::K`: the [`AbstractNonlocalKernel`](@ref).
- `boundary::B`: the [`AbstractBoundaryTreatment`](@ref).

# Examples
```julia
equivalent = ConstitutiveClosure(equivalent_strain_law, (ε = InfinitesimalStrain(:u),))
ẽ = NonlocalAverage(output(equivalent, :e); kernel = BellKernel(0.01))
damage = ConstitutiveClosure(damage_law, (ε = InfinitesimalStrain(:u), ẽ = ẽ))
```
"""
struct NonlocalAverage{
    N<:AbstractVertex,
    K<:AbstractNonlocalKernel,
    B<:AbstractBoundaryTreatment,
} <: AbstractVertex
    vertex::N
    kernel::K
    boundary::B
end


NonlocalAverage(
    vertex::AbstractVertex;
    kernel::AbstractNonlocalKernel,
    boundary::AbstractBoundaryTreatment=Renormalised(),
) = NonlocalAverage(vertex, kernel, boundary)


# An average carries the tag of what it averages, depends on the same fields, and is as
# affine as its input, since averaging is linear.
quantity(average::NonlocalAverage, fields::Tuple) = quantity(average.vertex, fields)
vertex_fields(average::NonlocalAverage, assumption::AbstractKinematicAssumption) =
    vertex_fields(average.vertex, assumption)
is_affine(average::NonlocalAverage, assumption::AbstractKinematicAssumption) =
    is_affine(average.vertex, assumption)
subvertices(average::NonlocalAverage) = (average.vertex,)


# ---------------------------------------------------------------------------------------- #
# ------------------------------------- Lagged state ------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    StateOf(closure, variable; quantity)

XXXX The internal state variable `variable` of the law of the [`ConstitutiveClosure`](@ref)
called `closure` (see [`binding_name`](@ref): the law's own name, unless the closure was
given another), as it stood at the *previous* global iteration, tagged `quantity`.

This is how an integral-type model averages a quantity that its own local update produces,
as nonlocal plasticity averages its plastic strain: the yield function at a point reads
the average of the plastic strains of its neighbours, which come from their own return
mappings. The local problems are then coupled, and the coupling is resolved by iterating
it together with the global Newton iteration: each iteration averages the state of the
last one, and at convergence the average and the state agree. The lag is what keeps the
graph acyclic within an iteration, so the vertex reads stored data rather than the law's
current output, and it depends on no field of the current iterate (the law's own
dependence on its inputs carries the coupling).

The binding is named rather than given, because its inputs, which contain the average,
must exist before it does. When two bindings use the same law (nonlocal plasticity with
different parameters in two regions, say), each is given a name of its own,
`ConstitutiveClosure(…; name = :clay)`, and `StateOf(:clay, :κ; …)` refers to it. The
formulation verification resolves the name, and checks that the law declares the variable
with this tag (see [`constitutive_law_state`](@ref)), that it carries internal state, and
that the vertex is averaged.

The implicit-gradient form, with the nonlocal plastic strain as a field of its own,
needs none of this: the field breaks the cycle, and Newton's method solves the coupling
with a consistent tangent.

# Fields
- `closure::Symbol`: the name of the constitutive closure (see [`binding_name`](@ref)).
- `variable::Symbol`: the name of the state variable.
- `quantity::Q`: the quantity tag of the state variable.
"""
struct StateOf{Q<:AbstractQuantity} <: AbstractVertex
    closure::Symbol
    variable::Symbol
    quantity::Q
end


StateOf(closure::Symbol, variable::Symbol; quantity::AbstractQuantity) =
    StateOf(closure, variable, quantity)


# The lagged state carries its declared tag, depends on no field of the current iterate,
# and is not affine (it changes from iteration to iteration until the coupling converges).
quantity(vertex::StateOf, ::Tuple) = vertex.quantity
vertex_fields(::StateOf, ::AbstractKinematicAssumption) = Symbol[]
is_affine(::StateOf, ::AbstractKinematicAssumption) = false
subvertices(::StateOf) = ()
