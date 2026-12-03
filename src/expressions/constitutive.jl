#=
YYYY
Constitutive vertices.

A `Constitutive` binding connects a law (which declares the tags of its inputs and
outputs) to the vertices that feed each input. Each output of the binding is then a vertex
of
its own, `output(binding, :name)`, which can appear in weak terms, be pulled back, or feed
another law. Separating the law from its binding keeps materials independent of any
particular formulation.

The binding is also where a law meets a particular body, so it is where material
parameters that vary through that body are given: as prescriptions of the reference
position (and, if need be, the time), which replace the law's own values point by point.
The initial values of the law's internal state are given there too, for the same reason,
and so is the binding's name, by which messages and a lagged [`StateOf`](@ref) refer to it
when several bindings use the same law.
=#


"""
    Constitutive(law, inputs; name = law_name(law), parameters = (;), initial_state = (;))

XXXX The binding of `law` to the vertices that provide its inputs, with the material
parameters that vary through the body and the initial values of its internal state.

`name` identifies the binding in messages and to a [`StateOf`](@ref). It defaults to the
law's name, so it need only be given when two bindings of a problem use the same law
(steel and aluminium as two `IsotropicLinearElasticity` bindings, say).

`parameters` names some of the parameters the law declares ([`constitutive_law_parameters`](@ref)) and
gives each a value prescribed in space: a [`SpatiallyVarying`](@ref) function of the
reference position ``X``, or any other prescription (a [`Prescribed`](@ref) function of
``(X, t)`` for a parameter that also changes in time, a [`Tabulated`](@ref) history). At
each quadrature point the law is evaluated with these values in place of its own (see
[`with_parameters`](@ref)), at the end of the step. A parameter may not depend on the
current position, which would make it depend on the unknowns, nor be a [`Robin`](@ref)
value.

`initial_state` names some of the variables of the law's internal state (the keys of the
named tuple its [`initial_state`](@ref) returns) and gives each an initial value prescribed
in space, in the same way: an initial porosity or preconsolidation pressure that varies
with depth, say. Each is evaluated at the reference position of every quadrature point at
the initial time, and the variables not named keep the law's own initial values.

# Fields
- `law::L`: the constitutive law, holding the parameters that do not vary.
- `inputs::I`: a named tuple with one vertex per input slot of `law`.
- `name::Symbol`: the binding's name.
- `parameters::P`: a named tuple of the parameters that vary, each an
  [`AbstractPrescription`](@ref) (numbers and functions are converted, see
  [`prescription`](@ref)).
- `initial_state::S`: a named tuple of the state variables whose initial values vary, each
  an [`AbstractPrescription`](@ref).

# Examples
```julia
mechanics = Constitutive(
    NeoHookean(shear_modulus = 1.0, first_lame_parameter = 2.0),
    (F = DeformationGradient(:u),),
)
P = output(mechanics, :P)

# A shear modulus that grows linearly with depth below the surface y = 0.
graded = Constitutive(
    NeoHookean(shear_modulus = 1.0, first_lame_parameter = 2.0),
    (F = DeformationGradient(:u),);
    parameters = (shear_modulus = SpatiallyVarying(X -> 1.0 - 0.5*X[2]),),
)

# Two materials of the same law, told apart by name.
steel = Constitutive(elastic_steel, (ε = ε,); name = :steel)
aluminium = Constitutive(elastic_aluminium, (ε = ε,); name = :aluminium)
```
"""
struct Constitutive{L<:AbstractConstitutiveLaw,I<:NamedTuple,P<:NamedTuple,S<:NamedTuple}
    law::L
    inputs::I
    name::Symbol
    parameters::P
    initial_state::S
end


Constitutive(
    law::AbstractConstitutiveLaw,
    inputs::NamedTuple;
    name::Symbol=law_name(law),
    parameters::NamedTuple=NamedTuple(),
    initial_state::NamedTuple=NamedTuple(),
) = Constitutive(
    law,
    inputs,
    name,
    map(prescription, parameters),
    map(prescription, initial_state),
)


"""
    binding_name(constitutive)

XXXX Return the name of the binding `constitutive`: the one it was given, or its law's name.
"""
binding_name(constitutive::Constitutive) = constitutive.name


"""
    binding_description(constitutive)

XXXX Return how messages refer to the binding `constitutive`: `law NeoHookean` when it
goes by
its law's name, and `binding rubber (law NeoHookean)` when it has a name of its own.
"""
function binding_description(constitutive::Constitutive)
    law = law_name(constitutive.law)
    name = binding_name(constitutive)
    if name === law
        return "law $law"
    end
    return "binding $name (law $law)"
end


"""
    ConstitutiveOutput(constitutive, name)

XXXX The vertex carrying the output `name` of a [`Constitutive`](@ref) binding.
Construct it with
[`output`](@ref).

# Fields
- `constitutive::C`: the binding.
- `name::Symbol`: the name of the output.
"""
struct ConstitutiveOutput{C<:Constitutive} <: AbstractVertex
    constitutive::C
    name::Symbol
end


"""
    output(constitutive, name)

XXXX Return the vertex carrying the output `name` of `constitutive`.
"""
output(constitutive::Constitutive, name::Symbol) = ConstitutiveOutput(constitutive, name)


constitutive_law(vertex::ConstitutiveOutput) = vertex.constitutive.law


function quantity(vertex::ConstitutiveOutput, ::Tuple)
    # The output's tag is whatever the law declares for it.
    outputs = constitutive_law_outputs(constitutive_law(vertex))
    if haskey(outputs, vertex.name)
        return outputs[vertex.name]
    else
        return nothing
    end
end


"""
    dependency_inputs(vertex)

XXXX Return the input vertices that the output `vertex` depends on, according to the law's
per-output dependencies (see [`declared_dependencies`](@ref), under which an output the
declaration leaves out depends on every input). Unknown outputs or input slots contribute
nothing (the formulation verification reports them separately).
"""
function dependency_inputs(vertex::ConstitutiveOutput)
    # An output the law does not have depends on nothing.
    law = constitutive_law(vertex)
    if !haskey(constitutive_law_outputs(law), vertex.name)
        return AbstractVertex[]
    end

    # We keep only the declared slots that the binding actually supplies.
    bound_inputs = vertex.constitutive.inputs
    inputs = AbstractVertex[]
    for slot in declared_dependencies(law, vertex.name)
        if haskey(bound_inputs, slot)
            push!(inputs, bound_inputs[slot])
        end
    end
    return inputs
end


function vertex_fields(vertex::ConstitutiveOutput, assumption::AbstractKinematicAssumption)
    # An output depends on the fields of exactly those inputs it is declared to depend on,
    # which is what keeps structurally zero tangent blocks out of the sparsity pattern.
    fields = Symbol[]
    for input in dependency_inputs(vertex)
        for field in vertex_fields(input, assumption)
            if !(field in fields)
                push!(fields, field)
            end
        end
    end
    return fields
end


function is_affine(vertex::ConstitutiveOutput, assumption::AbstractKinematicAssumption)
    # An output is affine when the law is affine and every input it depends on is affine.
    law_is_affine = is_affine(constitutive_law(vertex))
    inputs_are_affine =
        all(input -> is_affine(input, assumption), dependency_inputs(vertex))
    return law_is_affine && inputs_are_affine
end


subvertices(vertex::ConstitutiveOutput) = Tuple(values(vertex.constitutive.inputs))


"""
    binding_issues(constitutive, fields)

XXXX Return a vector of messages describing every way in which the inputs bound in
`constitutive` fail to match the law's declared input slots.
"""
function binding_issues(constitutive::Constitutive, fields::Tuple)
    issues = String[]
    law = constitutive.law
    expected = constitutive_law_inputs(law)
    bound = constitutive.inputs

    # Every declared slot must be bound, to a vertex carrying the expected tag.
    for slot in keys(expected)
        if !haskey(bound, slot)
            push!(issues, "law $(law_name(law)) input $slot is not bound to any vertex")
            continue
        end
        supplied = quantity(bound[slot], fields)
        if supplied !== nothing && supplied != expected[slot]
            push!(
                issues,
                "law $(law_name(law)) input $slot expects $(expected[slot]) " *
                    "but is bound to a vertex carrying $supplied",
            )
        end
    end

    # Bindings must not name slots the law does not have.
    for slot in keys(bound)
        if !haskey(expected, slot)
            valid = join(string.(keys(expected)), ", ")
            push!(
                issues,
                "law $(law_name(law)) has no input $slot, please choose from: $valid",
            )
        end
    end

    append!(issues, parameter_issues(constitutive))
    append!(issues, initial_state_issues(constitutive))
    return issues
end


"""
    parameter_issues(constitutive)

XXXX Return a vector of messages describing every parameter given on `constitutive` that its
law does not declare as one that may vary, or whose value is not a prescription of the
reference position and time alone.
"""
function parameter_issues(constitutive::Constitutive)
    issues = String[]
    law = constitutive.law
    declared = constitutive_law_parameters(law)
    for (name, value) in pairs(constitutive.parameters)
        # The parameter must be one the law lets vary.
        if !haskey(declared, name)
            valid = isempty(declared) ? "none" : join(string.(keys(declared)), ", ")
            push!(
                issues,
                "law $(law_name(law)) has no parameter $name that may vary, please " *
                    "choose from: $valid",
            )
            continue
        end

        # A parameter is a given function of the material point: it must not depend on
        # the unknowns, through the current position or a trace.
        if depends_on_current_position(value)
            push!(
                issues,
                "parameter $name of law $(law_name(law)) depends on the current " *
                    "position; a material parameter may depend on the reference " *
                    "position and the time only",
            )
        elseif depends_on_trace(value)
            push!(
                issues,
                "parameter $name of law $(law_name(law)) is a Robin value; a material " *
                    "parameter may depend on the reference position and the time only",
            )
        end
    end
    return issues
end


"""
    initial_state_issues(constitutive)

XXXX Return a vector of messages describing every initial value given on `constitutive` that
does not name a variable of its law's internal state, or that is not a prescription of
the reference position and time alone.
"""
function initial_state_issues(constitutive::Constitutive)
    issues = String[]
    law = constitutive.law
    if isempty(constitutive.initial_state)
        return issues
    end

    # Initial values replace entries of the law's own initial state, which must therefore
    # exist and be a named tuple.
    default = initial_state(law)
    if !(default isa NamedTuple)
        push!(
            issues,
            "binding $(binding_name(constitutive)) gives initial values, but law " *
                "$(law_name(law)) has no internal state held as a named tuple",
        )
        return issues
    end
    for (variable, value) in pairs(constitutive.initial_state)
        if !haskey(default, variable)
            valid = join(string.(keys(default)), ", ")
            push!(
                issues,
                "law $(law_name(law)) has no state variable $variable, please choose " *
                    "from: $valid",
            )
        elseif depends_on_current_position(value) || depends_on_trace(value)
            push!(
                issues,
                "the initial value of $variable for binding " *
                    "$(binding_name(constitutive)) depends on the unknowns; it may " *
                    "depend on the reference position and the time only",
            )
        end
    end
    return issues
end


"""
    parameters_depend_on_time(constitutive)

XXXX Return `true` when some parameter given on `constitutive` may change in time (see
[`depends_on_time`](@ref)), so that a tangent built with it cannot be kept from one step to
the next.
"""
parameters_depend_on_time(constitutive::Constitutive) =
    any(depends_on_time, values(constitutive.parameters))
