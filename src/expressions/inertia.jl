#=
YYYY
The inertial force.

The inertial force per unit reference volume, ``f = ρ_0 a``, is the same for every material,
so it is not computed by each constitutive law: the framework builds it from the density
that a law holds, and the acceleration however the formulation obtains it. The stiffness and
the mass then stay separate terms, each with its own quadrature and its own caching, and a
law with a density needs no acceleration in a quasi-static problem.

The density comes from one of two sources. Most often it is a parameter of the law,
constant or varying through the body (given on the binding as any other parameter), and the
inertial force is affine in the acceleration: its tangent is the mass matrix, built once and
scaled by the integrator's factor. A law whose density evolves with its state or its inputs
(a porosity that plasticity stores, say) instead computes it as an output, which it names by
[`density_output`](@ref), and the inertial force reads that output. It is then no longer
affine, and the mass is rebuilt at every iteration, with the tangent ``a ⊗ ∂ρ_0/∂(\cdot)``
of the varying density as well as ``ρ_0 \, δa``.

Writing ``ρ_0 a`` assumes that the mass a body gains or loses moves with it. When mass
arrives with another velocity ``\hat{v}``, the balance of momentum gains a term
``\dot{ρ}_0 (v - \hat{v})``, which is not yet written.
=#


"""
    DensityParameter(constitutive)

XXXX The density that the law of the binding `constitutive` holds as a parameter: the value
the binding gives it, when it varies through the body, or the law's own
[`density`](@ref). It is not a vertex of the graph, since it depends on no field: it is read
only by the [`InertialForce`](@ref) that holds it.

# Fields
- `constitutive::C`: the binding whose law holds the density.
"""
struct DensityParameter{C<:ConstitutiveClosure}
    constitutive::C
end


@doc raw"""
    InertialForce(density, acceleration)

XXXX The inertial force per unit reference volume,

```math
f = ρ_0 a ,
```

with ``ρ_0`` the density per unit reference volume and ``a`` the acceleration. Construct it
with [`inertia`](@ref).

# Fields
- `density::S`: where the density comes from: a [`DensityParameter`](@ref), or a vertex
  carrying a scalar density per unit reference volume (an output of a law, say).
- `acceleration::A`: the vertex carrying the acceleration.
"""
struct InertialForce{S,A<:AbstractVertex} <: AbstractVertex
    density::S
    acceleration::A
end


@doc raw"""
    inertia(constitutive, acceleration)
    inertia(density, acceleration)

XXXX Return the inertial force ``f = ρ_0 a`` per unit reference volume, as a vertex for the
flux of a weak term.

Given a binding `constitutive`, the density is its law's: the output its law names by
[`density_output`](@ref), when its density evolves, and otherwise its parameter
[`density`](@ref), which the binding may vary through the body like any other parameter.
Given a vertex `density` instead, the density is the value of that vertex (a scalar per unit
reference volume, such as the output of a law that computes a porosity from the volume
ratio).

`acceleration` must carry [`Acceleration`](@ref): `Rate(Value(:u); order = 2)` of a
displacement field, or `Rate(Value(:v))` of a velocity field. The formulation verification
reports any other tag, and a law with no density.

# Examples
```julia
steel = ConstitutiveClosure(
    IsotropicLinearElasticity(bulk_modulus = K, shear_modulus = G, density = ρ),
    (ε = InfinitesimalStrain(:u),),
)
Term(Variation(InfinitesimalStrain(:u)), output(steel, :σ), ReferenceVolume())
Term(Variation(Value(:u)), inertia(steel, Rate(Value(:u); order = 2)), ReferenceVolume())
```
"""
function inertia(constitutive::ConstitutiveClosure, acceleration::AbstractVertex)
    # A law whose density evolves names the output that carries it, which the inertial force
    # then reads in place of the parameter.
    name = density_output(constitutive.constitutive_law)
    if name === nothing
        return InertialForce(DensityParameter(constitutive), acceleration)
    end
    return InertialForce(output(constitutive, name), acceleration)
end

inertia(density::AbstractVertex, acceleration::AbstractVertex) =
    InertialForce(density, acceleration)


"""
    density_label(density)

XXXX Return a short description of the density source `density`, for messages and reports.
"""
density_label(parameter::DensityParameter) =
    "the density of $(binding_description(parameter.constitutive))"
density_label(density::AbstractVertex) = vertex_label(density)


vertex_label(force::InertialForce) =
    "inertia($(density_label(force.density)), $(vertex_label(force.acceleration)))"


# The inertial force is a vector per unit reference volume, whatever its density and
# acceleration, so that it is conjugate to the variation of the displacement.
quantity(::InertialForce, ::Tuple) = ReferenceVolumeDensity(VectorField())


"""
    density_fields(density, assumption)

XXXX Return the fields that the density source `density` depends on: none for a parameter,
and those of the vertex otherwise.
"""
density_fields(::DensityParameter, ::AbstractKinematicAssumption) = Symbol[]
density_fields(density::AbstractVertex, assumption::AbstractKinematicAssumption) =
    vertex_fields(density, assumption)


function vertex_fields(force::InertialForce, assumption::AbstractKinematicAssumption)
    # The force depends on the fields of its acceleration, and on those of an evolving
    # density.
    fields = copy(vertex_fields(force.acceleration, assumption))
    for field in density_fields(force.density, assumption)
        push_unique!(fields, field)
    end
    return fields
end


"""
    density_is_constant(density, assumption)

XXXX Return `true` when the density source `density` does not change with the iterate: a
parameter always, and a vertex when it depends on no field and is affine (so that lagged
state, which changes from one iteration to the next, is not).
"""
density_is_constant(::DensityParameter, ::AbstractKinematicAssumption) = true
density_is_constant(density::AbstractVertex, assumption::AbstractKinematicAssumption) =
    isempty(vertex_fields(density, assumption)) && is_affine(density, assumption)


# The force is affine when its acceleration is and its density is constant. A density that
# follows the iterate multiplies the acceleration, and the product of two quantities that
# both vary is not affine.
is_affine(force::InertialForce, assumption::AbstractKinematicAssumption) =
    is_affine(force.acceleration, assumption) &&
        density_is_constant(force.density, assumption)


# A parameter is not a vertex, so only an evolving density appears beneath the force. This
# is what lets the traversals of the graph find the law that computes it (and so its state,
# its quadrature and its caching).
subvertices(force::InertialForce{<:DensityParameter}) = (force.acceleration,)
subvertices(force::InertialForce) = (force.density, force.acceleration)


"""
    density_depends_on_time(density)

XXXX Return `true` when the density source `density` is a parameter that the binding gives
as a prescription that may change in time, so that a mass built with it cannot be kept from
one step to the next. A vertex that computes the density is not a parameter: whatever its
law reads is found beneath it.
"""
function density_depends_on_time(parameter::DensityParameter)
    parameters = parameter.constitutive.parameters
    return haskey(parameters, :density) && depends_on_time(parameters.density)
end

density_depends_on_time(::AbstractVertex) = false


"""
    density_issues(parameter)

XXXX Return a vector of messages describing why the density that `parameter` reads cannot
be found: the law of its binding holds none.
"""
function density_issues(parameter::DensityParameter)
    binding = parameter.constitutive
    if density(binding.constitutive_law) === nothing
        return [
            "the inertial force reads the density of $(binding_description(binding)), " *
            "which has none; give the law one with `density = …`",
        ]
    end
    return String[]
end


"""
    inertia_issues(force, fields)

XXXX Return a vector of messages describing every way in which the inertial force `force`
cannot be evaluated: a density parameter that its law does not hold, a density vertex that
does not carry a scalar density per unit reference volume, or an acceleration that does not
carry [`Acceleration`](@ref) (a rate of the wrong order, say).
"""
function inertia_issues(force::InertialForce, fields::Tuple)
    issues = String[]

    # The density must exist, and a vertex that gives it must carry a scalar density.
    if force.density isa DensityParameter
        append!(issues, density_issues(force.density))
    else
        supplied = quantity(force.density, fields)
        expected = ReferenceVolumeDensity(ScalarField())
        if supplied !== nothing && !tag_matches(expected, supplied)
            source = density_label(force.density)
            push!(
                issues,
                "the inertial force reads its density from $source, which carries " *
                "$supplied rather than $expected",
            )
        end
    end

    # The acceleration however it is obtained, but not a rate of another order.
    supplied = quantity(force.acceleration, fields)
    if supplied !== nothing && !tag_matches(Acceleration(), supplied)
        push!(
            issues,
            "the inertial force expects $(Acceleration()) but its acceleration " *
            "$(vertex_label(force.acceleration)) carries $supplied",
        )
    end
    return issues
end


"""
    density_output_issues(constitutive_law)

XXXX Return a vector of messages describing why the output that `constitutive_law` names by
[`density_output`](@ref) cannot carry its density: the law has no such output, or the
output does not carry a scalar density per unit reference volume.
"""
function density_output_issues(constitutive_law::AbstractConstitutiveLaw)
    name = density_output(constitutive_law)
    if name === nothing
        return String[]
    end

    # The output must exist, and carry a scalar density per unit reference volume.
    law_name = constitutive_law_name(constitutive_law)
    outputs = constitutive_law_outputs(constitutive_law)
    expected = ReferenceVolumeDensity(ScalarField())
    prefix = "constitutive law $law_name names its density output $name"
    if !haskey(outputs, name)
        return ["$prefix, which it does not have"]
    elseif !tag_matches(expected, outputs[name])
        return ["$prefix, which carries $(outputs[name]) rather than $expected"]
    end
    return String[]
end
