#=
YYYY
Boundary vertices.

Natural conditions are compiled into boundary terms of the weak form, so that the
linearity, coupling and measure analyses (and, later, assembly) treat them exactly as they
treat every other term. These are the vertices those terms are built from: the trace of the
test function on the boundary, and the prescribed load.

A dead load is constant, so its term is affine and depends on no field. A follower load is
integrated over the current boundary, whose pull-back (Nanson's formula) depends on the
motion; that dependence belongs to the term's measure, not to the load. A load whose value
depends on the current position (a hydrostatic pressure on a deforming body) depends on the
motion through its value as well, and a Robin value depends affinely on its own trace.
=#


"""
    BoundaryTrace(field, trace)

XXXX The trace `trace` of `field` on the boundary: the test side of the boundary term of a
natural condition whose trace is not the value (``∂_{n_0} δu`` for a double force,
``δq \\cdot n_0`` for a pressure on a flux field).

# Fields
- `field::Symbol`: the name of the field.
- `trace::T`: the [`AbstractTrace`](@ref).
"""
struct BoundaryTrace{T<:AbstractTrace} <: AbstractFieldOperator
    field::Symbol
    trace::T
end


# Only the value trace carries a tag of its own: the field's.
quantity(operator::BoundaryTrace{ValueTrace}, fields::Tuple) =
    field_quantity(field_value_quantity, operator, fields)
quantity(::BoundaryTrace, ::Tuple) = nothing


"""
    BoundaryLoad(quantity, value, components, value_components, field, trace)

XXXX The load of a natural condition: the boundary quantity `quantity`, with the prescribed
value `value` (written for the components `value_components`), on the components
`components`, doing work against the trace `trace` of `field`.

A dead load depends on no field. A value that depends on the current position depends on
the motion under finite strains (under small strains the current and reference positions
coincide), and a [`Robin`](@ref) value depends, affinely, on the field whose trace it works
against.

# Fields
- `quantity::Q`: the [`AbstractBoundaryQuantity`](@ref) tag.
- `value::P`: the [`AbstractPrescription`](@ref).
- `components::C`: the [`AbstractComponentSelection`](@ref) of the loaded components.
- `value_components::V`: the [`AbstractComponentSelection`](@ref) the value is written
  for, which holds `components` (and more, when a later phase has narrowed the condition).
- `field::Symbol`: the field the load does work against.
- `trace::T`: the [`AbstractTrace`](@ref) the load does work against.
"""
struct BoundaryLoad{
    Q<:AbstractBoundaryQuantity,
    P<:AbstractPrescription,
    C<:AbstractComponentSelection,
    V<:AbstractComponentSelection,
    T<:AbstractTrace,
} <: AbstractVertex
    quantity::Q
    value::P
    components::C
    value_components::V
    field::Symbol
    trace::T
end


quantity(load::BoundaryLoad, ::Tuple) = load.quantity


function vertex_fields(load::BoundaryLoad, assumption::AbstractKinematicAssumption)
    fields = Symbol[]

    # A Robin value depends on the field whose trace it works against.
    if depends_on_trace(load.value)
        push!(fields, load.field)
    end

    # A value of the current position depends on the motion, under finite strains only.
    if assumption isa FiniteStrain && depends_on_current_position(load.value)
        push_unique!(fields, motion_field(assumption))
    end
    return fields
end


function is_affine(load::BoundaryLoad, assumption::AbstractKinematicAssumption)
    # A Robin value is affine in its trace; a value of the current position is not affine
    # in the motion.
    follows_position = depends_on_current_position(load.value)
    return !(assumption isa FiniteStrain && follows_position)
end


# A Robin value reads its trace, so the trace is a vertex beneath the load.
subvertices(load::BoundaryLoad) =
    depends_on_trace(load.value) ? (trace_operator(load.field, load.trace),) : ()


"""
    trace_operator(field, trace)

XXXX Return the vertex for `trace` of `field` on the boundary: the value itself for the value
trace, and a [`BoundaryTrace`](@ref) otherwise. Its variation is the test side of a
natural condition's boundary term, and a Robin value reads it.
"""
trace_operator(field::Symbol, ::ValueTrace) = Value(field)
trace_operator(field::Symbol, trace::AbstractTrace) = BoundaryTrace(field, trace)
