#=
This file containss the structures necessary to define a placeholder constitutive law. This
is a law that properly declares the inputs, outputs and dependencies that it relies on, so
that tests of the formulation verification, trace derivation and coupling analysis can still
be performed even when the details of a constitutive law are not yet implemented.
=#


"""
    PlaceholderConstitutiveLaw(name; inputs, outputs, dependencies, affine = false,
                   symmetric_tangent = false, initial_state = nothing,
                   state_quantities = NamedTuple())

This constitutive law declares the various components that it needs to interface with other
parts of the code, but is otherwise empty and cannot be evaluated.

# Fields
- `name::Symbol`: a name for the constitutive law, that can be used in messages to make them
  more comprehensible.
- `inputs::NamedTuple`: input names that the constitutive law would expect.
- `outputs::NamedTuple`: output names that the constitutive law would produce.
- `dependencies::NamedTuple`: The pairing of outputs to the inputs that they depend on. In
  the case that this is omitted, every output is assumed to depend on every input (this is
  also the case for any output that the tuple omits (see [`declared_dependencies`](@ref))).
- `affine::Bool`: whether the constitutive law is affine in its inputs. Most realistic laws
  are not.
- `symmetric_tangent::Bool`: whether the constitutive law's tangent is symmetric (see
  [`tangent_is_symmetric`](@ref)). Most realistic laws are not.
- `state::S`: the initial internal state at a quadrature point, or `nothing` for a
  constitutive law without internal variables (see [`initial_state`](@ref)). This is what
  lets a constitutive law that has some sort of internal variable(s), such as Maxwell
  viscoelasticity with ``σ_n`` as its state, be declared before it can be evaluated.
- `state_quantities::SQ`: the state variables that other vertices (in the overall
  formulation sense) may read, (see [`constitutive_law_state`](@ref)).
"""
struct PlaceholderConstitutiveLaw{
    I<:NamedTuple,
    O<:NamedTuple,
    D<:NamedTuple,
    S,
    SQ<:NamedTuple
} <:
    AbstractConstitutiveLaw
    name::Symbol
    inputs::I
    outputs::O
    dependencies::D
    affine::Bool
    symmetric_tangent::Bool
    state::S
    state_quantities::SQ
end


function PlaceholderConstitutiveLaw(
    name::Symbol;
    inputs::NamedTuple,
    outputs::NamedTuple,
    dependencies::Union{NamedTuple,Nothing}=nothing,
    affine::Bool=false,
    symmetric_tangent::Bool=false,
    initial_state=nothing,
    state_quantities::NamedTuple=NamedTuple(),
)
    # When no dependencies are given, we assume that every output depends on every input.
    if dependencies === nothing
        output_names = keys(outputs)
        all_inputs = map(_ -> keys(inputs), output_names)
        dependency_declaration = NamedTuple{output_names}(all_inputs)
        # Otherwise, we use the dependencies as given in the declaration of the law.
    else
        dependency_declaration = dependencies
    end
    # Build the specific instance of the placeholder constitutive law and return it.
    constitutive_law = PlaceholderConstitutiveLaw(
        name,
        inputs,
        outputs,
        dependency_declaration,
        affine,
        symmetric_tangent,
        initial_state,
        state_quantities,
    )
    return constitutive_law
end

# Read in the various properties of the placeholder constitutive law, so that they can be
# used in the various tests of the formulation verification, trace derivation and coupling analysis.
constitutive_law_name(constitutive_law::PlaceholderConstitutiveLaw) = constitutive_law.name
constitutive_law_inputs(constitutive_law::PlaceholderConstitutiveLaw) =
    constitutive_law.inputs
constitutive_law_outputs(constitutive_law::PlaceholderConstitutiveLaw) =
    constitutive_law.outputs
output_dependencies(constitutive_law::PlaceholderConstitutiveLaw) =
    constitutive_law.dependencies
is_affine(constitutive_law::PlaceholderConstitutiveLaw) = constitutive_law.affine
tangent_is_symmetric(constitutive_law::PlaceholderConstitutiveLaw) =
    constitutive_law.symmetric_tangent
initial_state(constitutive_law::PlaceholderConstitutiveLaw) = constitutive_law.state
constitutive_law_state(constitutive_law::PlaceholderConstitutiveLaw) =
    constitutive_law.state_quantities
