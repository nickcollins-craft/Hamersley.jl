#=
YYYY
Constitutive closures.

The balance laws of a problem do not determine its fields until constitutive equations
close them: their weak terms need fluxes (a stress, a heat flux) that only a law can give in
terms of the fields. A `ConstitutiveClosure` binds a law (which declares the tags of its
inputs and outputs) to the vertices that feed each input, and so supplies them. Each output
of the binding is then a vertex of its own, `output(binding, :name)`, which can appear in
weak terms, be pulled back, or feed another law. Separating the law from its binding keeps
materials independent of any particular formulation.

The binding is also where a law meets a particular body, so it is where material
parameters that vary through that body are given: as prescriptions of the reference
position (and, if need be, the time), which replace the law's own values point by point.
The initial values of the law's internal state are given there too, for the same reason,
and so is the binding's name, by which messages and a lagged [`StateOf`](@ref) refer to it
when several bindings use the same law.
=#


"""
    ConstitutiveClosure(constitutive_law, inputs; name = constitutive_law_name(constitutive_law), parameters = (;), initial_state = (;))

XXXX The constitutive closure that binds `constitutive_law` to the vertices that provide its
inputs, with the material parameters that vary through the body and the initial values of
its internal state.

`name` identifies the binding in messages and to a [`StateOf`](@ref). It defaults to the
law's name, so it need only be given when two bindings of a problem use the same law (steel
and aluminium as two `IsotropicLinearElasticity` bindings, say).

`parameters` names some of the parameters the law declares
([`constitutive_law_parameters`](@ref)) and gives each a value prescribed in space: a
[`SpatiallyVarying`](@ref) function of the reference position ``X``, or any other
prescription (a [`Prescribed`](@ref) function of ``(X, t)`` for a parameter that also
changes in time, a [`Tabulated`](@ref) history). At each quadrature point the law is
evaluated with these values in place of its own (see [`with_parameters`](@ref)), at the end
of the step. A parameter may not depend on the current position, which would make it depend
on the unknowns, nor be a [`Robin`](@ref) value.

`initial_state` names some of the variables of the law's internal state (the keys of the
named tuple its [`initial_state`](@ref) returns) and gives each an initial value prescribed
in space, in the same way: an initial porosity or preconsolidation pressure that varies with
depth, say. Each is evaluated at the reference position of every quadrature point at the
initial time, and the variables not named keep the law's own initial values.

# Fields
- `constitutive_law::L`: the constitutive law, holding the parameters that do not vary.
- `inputs::I`: a named tuple with one vertex per input slot of `constitutive_law`.
- `name::Symbol`: the binding's name.
- `parameters::P`: a named tuple of the parameters that vary, each an
  [`AbstractPrescription`](@ref) (numbers and functions are converted, see
  [`prescription`](@ref)).
- `initial_state::S`: a named tuple of the state variables whose initial values vary, each
  an [`AbstractPrescription`](@ref).

# Examples
```julia
mechanics = ConstitutiveClosure(
    NeoHookean(shear_modulus = 1.0, first_lame_parameter = 2.0),
    (F = DeformationGradient(:u),),
)
P = output(mechanics, :P)

# A shear modulus that grows linearly with depth below the surface y = 0.
graded = ConstitutiveClosure(
    NeoHookean(shear_modulus = 1.0, first_lame_parameter = 2.0),
    (F = DeformationGradient(:u),);
    parameters = (shear_modulus = SpatiallyVarying(X -> 1.0 - 0.5*X[2]),),
)

# Two materials of the same law, told apart by name.
steel = ConstitutiveClosure(elastic_steel, (ε = ε,); name = :steel)
aluminium = ConstitutiveClosure(elastic_aluminium, (ε = ε,); name = :aluminium)
```
"""
struct ConstitutiveClosure{
    L<:AbstractConstitutiveLaw,I<:NamedTuple,P<:NamedTuple,S<:NamedTuple,
}
    constitutive_law::L
    inputs::I
    name::Symbol
    parameters::P
    initial_state::S
end


ConstitutiveClosure(
    constitutive_law::AbstractConstitutiveLaw,
    inputs::NamedTuple;
    name::Symbol=constitutive_law_name(constitutive_law),
    parameters::NamedTuple=NamedTuple(),
    initial_state::NamedTuple=NamedTuple(),
) = ConstitutiveClosure(
    constitutive_law,
    inputs,
    name,
    map(prescription, parameters),
    map(prescription, initial_state),
)


"""
    binding_name(constitutive)

XXXX Return the name of the binding `constitutive`: the one it was given, or its constitutive law's name.
"""
binding_name(constitutive::ConstitutiveClosure) = constitutive.name


"""
    binding_description(constitutive)

XXXX Return how messages refer to the binding `constitutive`: `constitutive law NeoHookean` when it
goes by
its constitutive law's name, and `binding rubber (constitutive law NeoHookean)` when it has a name of its own.
"""
function binding_description(constitutive::ConstitutiveClosure)
    constitutive_law = constitutive_law_name(constitutive.constitutive_law)
    name = binding_name(constitutive)
    if name === constitutive_law
        return "constitutive law $constitutive_law"
    end
    return "binding $name (constitutive law $constitutive_law)"
end


"""
    ConstitutiveOutput(constitutive, name)

XXXX The vertex carrying the output `name` of a [`ConstitutiveClosure`](@ref) binding.
Construct it with
[`output`](@ref).

# Fields
- `constitutive::C`: the binding.
- `name::Symbol`: the name of the output.
"""
struct ConstitutiveOutput{C<:ConstitutiveClosure} <: AbstractVertex
    constitutive::C
    name::Symbol
end


"""
    output(constitutive, name)

XXXX Return the vertex carrying the output `name` of `constitutive`.
"""
output(constitutive::ConstitutiveClosure, name::Symbol) =
    ConstitutiveOutput(constitutive, name)


constitutive_law(vertex::ConstitutiveOutput) = vertex.constitutive.constitutive_law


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
    # An output the constitutive law does not have depends on nothing. (We call the law
    # `law` here, since a local named `constitutive_law` would shadow the accessor.)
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
    # An output is affine when the constitutive law is affine and every input it depends on
    # is affine.
    law = constitutive_law(vertex)
    constitutive_law_is_affine = is_affine(law)
    inputs_are_affine =
        all(input -> is_affine(input, assumption), dependency_inputs(vertex))
    return constitutive_law_is_affine && inputs_are_affine
end


subvertices(vertex::ConstitutiveOutput) = Tuple(values(vertex.constitutive.inputs))


"""
    binding_issues(constitutive, fields)

XXXX Return a vector of messages describing every way in which the inputs bound in
`constitutive` fail to match the constitutive law's declared input slots, or its varying
parameters and initial state fail to match what the law declares.
"""
function binding_issues(constitutive::ConstitutiveClosure, fields::Tuple)
    # The inputs are checked against the law's slots, as a kinematic map's are against its
    # relation's (see `slot_issues`).
    constitutive_law = constitutive.constitutive_law
    issues = slot_issues(
        "constitutive law $(constitutive_law_name(constitutive_law))",
        constitutive_law_inputs(constitutive_law),
        constitutive.inputs,
        fields,
    )

    append!(issues, parameter_issues(constitutive))
    append!(issues, initial_state_issues(constitutive))
    return issues
end


"""
    slot_issues(owner, expected, bound, fields)

XXXX Return a vector of messages describing every way in which the vertices in the named
tuple `bound` fail to match the input slots in the named tuple `expected` of `owner` (a
constitutive law or a kinematic relation, named as messages refer to it): a slot left
unbound, a slot bound to a vertex whose tag it does not accept (see
[`tag_matches`](@ref)), or a vertex bound to a slot that `owner` does not have.
"""
function slot_issues(owner::String, expected::NamedTuple, bound::NamedTuple, fields::Tuple)
    issues = String[]

    # Every declared slot must be bound, to a vertex carrying a tag that the slot accepts
    # (the tag it declares, or one of the abstract type it declares).
    for slot in keys(expected)
        if !haskey(bound, slot)
            push!(issues, "$owner input $slot is not bound to any vertex")
            continue
        end
        supplied = quantity(bound[slot], fields)
        if supplied !== nothing && !tag_matches(expected[slot], supplied)
            push!(
                issues,
                "$owner input $slot expects $(expected[slot]) but is bound to a vertex " *
                    "carrying $supplied",
            )
        end
    end

    # Bindings must not name slots that the owner does not have.
    for slot in keys(bound)
        if !haskey(expected, slot)
            valid = join(string.(keys(expected)), ", ")
            push!(issues, "$owner has no input $slot, please choose from: $valid")
        end
    end
    return issues
end


"""
    parameter_issues(constitutive)

XXXX Return a vector of messages describing every parameter given on `constitutive` that its
law does not declare as one that may vary, or whose value is not a prescription of the
reference position and time alone.
"""
function parameter_issues(constitutive::ConstitutiveClosure)
    issues = String[]
    constitutive_law = constitutive.constitutive_law
    declared = constitutive_law_parameters(constitutive_law)
    for (name, value) in pairs(constitutive.parameters)
        # The parameter must be one the law lets vary.
        if !haskey(declared, name)
            valid = isempty(declared) ? "none" : join(string.(keys(declared)), ", ")
            push!(
                issues,
                "constitutive law $(constitutive_law_name(constitutive_law)) has no parameter $name that may vary, please " *
                    "choose from: $valid",
            )
            continue
        end

        # A parameter is a given function of the material point: it must not depend on
        # the unknowns, through the current position or a trace.
        if depends_on_current_position(value)
            push!(
                issues,
                "parameter $name of constitutive law $(constitutive_law_name(constitutive_law)) depends on the current " *
                    "position; a material parameter may depend on the reference " *
                    "position and the time only",
            )
        elseif depends_on_trace(value)
            push!(
                issues,
                "parameter $name of constitutive law $(constitutive_law_name(constitutive_law)) is a Robin value; a material " *
                    "parameter may depend on the reference position and the time only",
            )
        end
    end
    return issues
end


"""
    initial_state_issues(constitutive)

XXXX Return a vector of messages describing every initial value given on `constitutive` that
does not name a variable of its constitutive law's internal state, or that is not a
prescription of the reference position and time alone.
"""
function initial_state_issues(constitutive::ConstitutiveClosure)
    issues = String[]
    constitutive_law = constitutive.constitutive_law
    if isempty(constitutive.initial_state)
        return issues
    end

    # Initial values replace entries of the constitutive law's own initial state, which must therefore
    # exist and be a named tuple.
    default = initial_state(constitutive_law)
    if !(default isa NamedTuple)
        push!(
            issues,
            "binding $(binding_name(constitutive)) gives initial values, but constitutive law " *
                "$(constitutive_law_name(constitutive_law)) has no internal state held as a named tuple",
        )
        return issues
    end
    for (variable, value) in pairs(constitutive.initial_state)
        if !haskey(default, variable)
            valid = join(string.(keys(default)), ", ")
            push!(
                issues,
                "constitutive law $(constitutive_law_name(constitutive_law)) has no state variable $variable, please choose " *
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
parameters_depend_on_time(constitutive::ConstitutiveClosure) =
    any(depends_on_time, values(constitutive.parameters))


"""
    parameters_depend_on_time(vertex::ConstitutiveOutput)

XXXX Return `true` when some parameter given on the binding of `vertex`, and read by its
output (see [`declared_parameter_dependencies`](@ref)), may change in time. A density that
changes in time, which no output of the law reads, then leaves the stiffness cached.
"""
function parameters_depend_on_time(vertex::ConstitutiveOutput)
    parameters = vertex.constitutive.parameters
    names = declared_parameter_dependencies(constitutive_law(vertex), vertex.name)
    return any(name -> haskey(parameters, name) && depends_on_time(parameters[name]), names)
end
