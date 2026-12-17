#=
YYYY
Evaluation at a quadrature point, through typed nodes.

An element kernel integrates each of its terms, ``∫ δ(\text{test}) : \text{flux}``, point
by point. At a point every vertex of the graph has a **value**, and a **variation**: its
derivative in the direction of one shape function of one field. The residual needs the
values of the fluxes and the variations of the test sides; the tangent needs, in addition,
the variations of the fluxes, which the chain rule builds vertex by vertex:

- a field operator varies as the same operator of the shape function (``δε = ∇^\text{sym}
  N_i``), and not at all along another field's shape functions;
- a law's output varies as the tangent the law returns, contracted with the variations of
  the inputs it depends on;
- a rate varies as the integrator's factor times the variation of its vertex, and a
  previous value does not vary.

The formulation graph holds a field's name as a value (`Value(:u).field`), so whether a
vertex varies along a field could only be decided at run time. Kernels are therefore built
from **lowered** nodes, which carry the field, the operator, a law's position and a rate's
order as type parameters (`FieldNode{:u,SymmetricGradientOperator}`). A variation that is
structurally zero is the singleton `Zero()`, chosen by dispatch, so empty blocks of the
tangent vanish when a kernel is compiled. Laws are lowered in dependency order, evaluated
once per point into a tuple, and read back by position. Nothing is generated: Julia
specialises the evaluation on these types, so the kernels are type-stable and do not
allocate per point (see "Kernel generation" on the quadrature and assembly design page).

Every field operator is evaluated lifted into three dimensions, following the problem's
dimensional reduction (see `lifting.jl`), so that every law, every flux and every test side
is three-dimensional whatever the dimension of the mesh. The loads of natural conditions
are lifted in the same way, so that they pair with the lifted test functions.
=#


"""
    FieldLevelOperator

The vertices evaluated directly from a field's coefficients: a value, a gradient, a
divergence, a small strain and a deformation gradient. Each is affine in its field, so its
variation does not depend on the solution, and its rates and previous values follow from
the field's history.
"""
const FieldLevelOperator =
    Union{Value,ReferenceGradient,Divergence,InfinitesimalStrain,DeformationGradient}


# ---------------------------------------------------------------------------------------- #
# ---------------------------------------- Zero ------------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    Zero()

XXXX A variation that is structurally zero. Its type is what removes an empty block of the
tangent when a kernel is compiled; its arithmetic absorbs it into sums and products.
"""
struct Zero end

Base.:+(::Zero, x) = x
Base.:+(x, ::Zero) = x
Base.:+(::Zero, ::Zero) = Zero()
Base.:*(::Number, ::Zero) = Zero()


# ---------------------------------------------------------------------------------------- #
# --------------------------------------- Operators -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    ValueOperator(), GradientOperator(), DivergenceOperator(),
    SymmetricGradientOperator(), DeformationGradientOperator()

XXXX The operators a field-level vertex applies to its field, as singletons that a
typed node
carries in its type.
"""
struct ValueOperator end
struct GradientOperator end
struct DivergenceOperator end
struct SymmetricGradientOperator end
struct DeformationGradientOperator end


"""
    operator_of(vertex)

XXXX Return the singleton operator that a field-level vertex applies to its field.
"""
operator_of(::Value) = ValueOperator()
operator_of(::ReferenceGradient) = GradientOperator()
operator_of(::Divergence) = DivergenceOperator()
operator_of(::InfinitesimalStrain) = SymmetricGradientOperator()
operator_of(::DeformationGradient) = DeformationGradientOperator()


"""
    operator_value(operator, lift, values, point, coefficients, order, X)

XXXX Return `operator` applied to the field with `coefficients` at `point`, lifted into
three
dimensions by `lift` at the reference position `X` (see [`lifted_operator`](@ref)).
`order` is the order of the time derivative the coefficients hold: a deformation gradient
``I + ∇u`` has the identity in its value but not in its rates.
"""
operator_value(operator, lift, values, point, coefficients, order, X) =
    lifted_operator(operator, lift, CoefficientSample(values, point, coefficients), X)

function operator_value(
    operator::DeformationGradientOperator,
    lift,
    values,
    point,
    coefficients,
    order,
    X,
)
    # The lifted gradient is three-dimensional, so F = I + ∇u has the identity on the axes
    # the mesh does not carry (F_33 = 1 in plane strain, F_θθ = 1 + u_r/r in axisymmetry).
    gradient =
        lifted_operator(operator, lift, CoefficientSample(values, point, coefficients), X)
    return order == 0 ? one(gradient) + gradient : gradient
end


"""
    shape_variation(operator, lift, values, point, index, X)

XXXX Return the variation of `operator` along the shape function `index` of its field: the
same
operator applied to the shape function, lifted into three dimensions by `lift` at the
reference position `X` (the lift is linear, so this is the variation of the lifted
quantity).
"""
shape_variation(operator, lift, values, point, index, X) =
    lifted_operator(operator, lift, ShapeSample(values, point, index), X)


# ---------------------------------------------------------------------------------------- #
# ----------------------------------------- Nodes ---------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    FieldNode{F,Op}()

XXXX A field-level operator `Op` applied to the field `F`.
"""
struct FieldNode{F,Op} end


"""
    LawOutputNode{K,Name}()

XXXX The output `Name` of the `K`-th law evaluated at the point.
"""
struct LawOutputNode{K,Name} end


"""
    RateNode{F,Op,Order}(integrator)

XXXX The time derivative of order `Order` of the operator `Op` of the field `F`,
integrated by
`integrator`.
"""
struct RateNode{F,Op,Order,I}
    integrator::I
end


"""
    PreviousNode{F,Op,Order}()

XXXX The time derivative of order `Order` (0 for the value) of the operator `Op` of the
field
`F`, at the start of the step.
"""
struct PreviousNode{F,Op,Order} end


"""
    DensityParameterNode(value)

XXXX The density that a law holds as a parameter: its value, when it is the same throughout
the body, or the prescription that the binding gives it, evaluated at each point's reference
position at the end of the step.
"""
struct DensityParameterNode{P}
    value::P
end


"""
    InertiaNode(density, acceleration)

XXXX The inertial force ``ρ_0 a``: the node of its density (a
[`DensityParameterNode`](@ref), or the node of a vertex that computes an evolving density)
and the node of its acceleration.
"""
struct InertiaNode{D,A}
    density::D
    acceleration::A
end


"""
    LoadNode{S}(quantity, value, indices, value_indices, trace, selection, normal_sign)

XXXX The load of a natural condition on a field of shape `S`: its quantity, its
prescribed value, the components it loads and the components its value is written for (for
a vector field, given as the physical axes those components lie along, since the load is
lifted into three dimensions to pair with the lifted test function), the node of the trace
that a Robin value works against (or `nothing`), the component selection it was written
with, and the normal sign of the problem's sign convention. The two sets of components
differ only for a condition that a later phase has narrowed: its value is evaluated on the
components it was written for, and applied on those it still loads.

# Fields
- `quantity::Q`: the [`AbstractBoundaryQuantity`](@ref) loaded.
- `value::P`: the prescribed value, an [`AbstractPrescription`](@ref).
- `indices::NTuple{N,Int}`: the physical axes of the loaded components.
- `value_indices::NTuple{M,Int}`: the physical axes of the components the value is written
  for (none for a normal traction, whose value is a scalar along the normal).
- `trace::T`: the node of the trace a Robin value works against, or `nothing`.
- `selection::C`: the component selection of the condition, by which a load on `Normal()`
  is laid along the normal rather than on the axes.
- `normal_sign::Int`: ``s``, the [`normal_sign`](@ref) of the problem's sign convention,
  which converts a normal quantity given by the user into the internal one.
"""
struct LoadNode{S,Q,P,N,M,T,C}
    quantity::Q
    value::P
    indices::NTuple{N,Int}
    value_indices::NTuple{M,Int}
    trace::T
    selection::C
    normal_sign::Int
end

LoadNode{S}(
    quantity::Q,
    value::P,
    indices::NTuple{N,Int},
    value_indices::NTuple{M,Int},
    trace::T,
    selection::C,
    normal_sign::Int,
) where {S,Q,P,N,M,T,C} = LoadNode{S,Q,P,N,M,T,C}(
    quantity,
    value,
    indices,
    value_indices,
    trace,
    selection,
    normal_sign,
)


"""
    LawNode(law, inputs, parameters, states)

XXXX A law to evaluate at every point: its compiled inputs, the prescriptions of its
parameters that vary through the body (an empty named tuple when none do), and its state
vectors at ``t_n`` and in the iterate with the layout of their points (or `nothing` for a
law without state).
"""
struct LawNode{L,In<:NamedTuple,Pa<:NamedTuple,S}
    law::L
    inputs::In
    parameters::Pa
    states::S
end


"""
    CompiledTerm{F}(test, flux, sign)

XXXX A term with its test side varied along the field `F`, its flux, and the sign with
which it
enters the residual.
"""
struct CompiledTerm{F,T,X}
    test::T
    flux::X
    sign::Float64
end

CompiledTerm{F}(test::T, flux::X, sign::Real) where {F,T,X} =
    CompiledTerm{F,T,X}(test, flux, Float64(sign))


# ---------------------------------------------------------------------------------------- #
# --------------------------------------- Lowering --------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    Lowering(problem, state, group_index)

XXXX The laws met while lowering the terms of one kernel, in the order they must be
evaluated:
a law is added after the laws its inputs read.
"""
struct Lowering
    problem::Problem
    state::StepState
    group_index::Int
    bindings::Vector{ConstitutiveClosure}
    nodes::Vector{Any}
end

Lowering(problem::Problem, state::StepState, group_index::Int) =
    Lowering(problem, state, group_index, ConstitutiveClosure[], Any[])


"""
    lower(vertex, lowering)

XXXX Return the typed node of `vertex`, adding the laws it reads to `lowering`.
"""
lower(vertex::FieldLevelOperator, ::Lowering) =
    FieldNode{operand_field(vertex),typeof(operator_of(vertex))}()

function lower(vertex::Rate{<:FieldLevelOperator}, lowering::Lowering)
    operator = vertex.vertex
    integrator = rate_integrator(lowering.problem, vertex)
    if integrator === nothing
        throw(ArgumentError("$(rate_label(vertex)) has no single time integrator"))
    end
    field = operand_field(operator)
    operator_type = typeof(operator_of(operator))
    return RateNode{field,operator_type,vertex.order,typeof(integrator)}(integrator)
end

lower(vertex::Previous{<:FieldLevelOperator}, lowering::Lowering) =
    previous_node(vertex.vertex, 0, lowering)

lower(vertex::Previous{<:Rate{<:FieldLevelOperator}}, lowering::Lowering) =
    previous_node(vertex.vertex.vertex, vertex.vertex.order, lowering)

function previous_node(operator, order::Int, lowering::Lowering)
    field = operand_field(operator)
    kept = length(field_entry(lowering.state, field).levels)
    if order + 1 > kept
        throw(ArgumentError("the history of field $field keeps no rate of order $order"))
    end
    return PreviousNode{field,typeof(operator_of(operator)),order}()
end

function lower(vertex::ConstitutiveOutput, lowering::Lowering)
    binding = vertex.constitutive
    position = findfirst(known -> isequal(known, binding), lowering.bindings)
    if position === nothing
        # A parameter the law cannot vary, or one that depends on the unknowns, would be
        # evaluated wrongly (or not at all), so we refuse it even if nothing verified it.
        issues = parameter_issues(binding)
        if !isempty(issues)
            throw(ArgumentError(join(issues, "; ")))
        end

        # The inputs first, so that the laws they read come earlier.
        inputs = map(input -> lower(input, lowering), binding.inputs)
        states = constitutive_law_states(binding, lowering)
        push!(lowering.bindings, binding)
        parameters = read_parameters(binding)
        node = LawNode(binding.constitutive_law, inputs, parameters, states)
        push!(lowering.nodes, node)
        position = length(lowering.bindings)
    end
    return LawOutputNode{position,vertex.name}()
end

"""
    read_parameters(binding)

XXXX Return the varying parameters of `binding` that some output of its law reads (see
[`parameter_dependencies`](@ref)). The others (a density that only the inertial force reads)
are not evaluated where the law is, so that they cost nothing there.
"""
function read_parameters(binding::ConstitutiveClosure)
    # The parameters that at least one output depends on.
    read = Symbol[]
    for names in values(parameter_dependencies(binding.constitutive_law))
        for name in names
            push_unique!(read, name)
        end
    end

    # The varying parameters among them, in the order the binding gives them.
    kept = Tuple(name for name in keys(binding.parameters) if name in read)
    return NamedTuple{kept}(Tuple(binding.parameters[name] for name in kept))
end


function lower(force::InertialForce, lowering::Lowering)
    # The density first, so that a law that computes it is evaluated before the force.
    density_node = lower_density(force.density, lowering)
    acceleration = lower(force.acceleration, lowering)
    return InertiaNode(density_node, acceleration)
end


"""
    lower_density(density, lowering)

XXXX Return the node of the density source `density`. A parameter is read from the binding,
or from the law, without evaluating the law; a vertex is lowered as any other, which adds
the law that computes it to `lowering`.
"""
function lower_density(parameter::DensityParameter, ::Lowering)
    # A missing density, or a prescription of it that depends on the unknowns, would be
    # evaluated wrongly (or not at all), so we refuse it even if nothing verified it.
    binding = parameter.constitutive
    issues = vcat(density_issues(parameter), parameter_issues(binding))
    if !isempty(issues)
        throw(ArgumentError(join(issues, "; ")))
    end

    # A density that varies through the body is the binding's; otherwise it is the law's.
    if haskey(binding.parameters, :density)
        return DensityParameterNode(binding.parameters.density)
    end
    return DensityParameterNode(density(binding.constitutive_law))
end

lower_density(density_vertex::AbstractVertex, lowering::Lowering) =
    lower(density_vertex, lowering)

# Traces other than the value (a normal gradient, a normal component) are not yet evaluated;
# kernels that would need them are refused before they are lowered.
function lower(trace::BoundaryTrace, ::Lowering)
    not_yet_implemented("the evaluation of the $(trace.trace) of $(trace.field)")
    return nothing
end

function lower(load::BoundaryLoad, lowering::Lowering)
    # The verification refuses a load on an undeclared field before we get here, so this
    # only protects against lowering a problem that was never verified.
    field = field_by_name(lowering.problem, load.field)
    if field === nothing
        throw(ArgumentError("cannot lower a load on the undeclared field $(load.field)"))
    end
    shape = field_shape(field)
    indices, value_indices = if shape isa ScalarField
        ((), ())
    else
        # The components are selected among the field's own, and then named by the
        # physical axes they lie along, on which the lifted load is laid out.
        reduction = dimensional_reduction(lowering.problem)
        axes = field_axes(field, reduction)
        load_axes(load.components, load.value_components, axes, load.field)
    end
    trace = if load.value isa Robin
        lower(trace_operator(load.field, load.trace), lowering)
    else
        nothing
    end

    # The normal sign converts the user's normal quantities into the internal ones, and a
    # tangential selection becomes the rule by which its tangent is found on the mesh.
    s = normal_sign(sign_convention(lowering.problem))
    selection = lowered_selection(
        load.components,
        load.value_components,
        dimensional_reduction(lowering.problem),
        field,
    )
    return LoadNode{typeof(shape)}(
        load.quantity,
        load.value,
        indices,
        value_indices,
        trace,
        selection,
        s,
    )
end


"""
    constitutive_law_states(binding, lowering)

XXXX Return the state vectors of the law of `binding` in the group being lowered, at
``t_n`` and
in the iterate, with the [`GroupPoints`](@ref) that lays them out (the points of the cells
its terms cover), or `nothing` for a law without state.
"""
function constitutive_law_states(binding::ConstitutiveClosure, lowering::Lowering)
    if initial_state(binding.constitutive_law) === nothing
        return nothing
    end
    index = findfirst(known -> isequal(known, binding), lowering.state.bindings)
    key = (lowering.group_index, something(index, 0))
    if !haskey(lowering.state.history.constitutive_law_states, key)
        description = binding_description(binding)
        throw(ArgumentError("$description has no state stored in this group"))
    end
    return (
        lowering.state.history.constitutive_law_states[key],
        lowering.state.iterate.constitutive_law_states[key],
        lowering.state.state_points[key],
    )
end


"""
    selected_indices(selection, count)

XXXX Return the indices of the components that `selection` selects among `count`.
"""
selected_indices(::AllComponents, count::Integer) = collect(1:count)
selected_indices(selection::SomeComponents, ::Integer) = collect(selection.indices)
selected_indices(selection::AllComponentsExcept, count::Integer) =
    setdiff(1:count, selection.indices)


"""
    load_axes(components, value_components, axes, field)

XXXX Return the physical axes of the components a load on a vector field called `field`
(whose components lie along `axes`) acts on, and of those its value is written for. A load
on `Normal()` or on `Tangential(...)` acts on every component, along the normal or a
tangent, and its value is a scalar written for none of them; any other load acts on the
components it selects (see [`selected_axes`](@ref)).
"""
load_axes(::Normal, ::Normal, axes::Tuple, field::Symbol) = (axes, ())
load_axes(::Tangential, ::Tangential, axes::Tuple, field::Symbol) = (axes, ())
load_axes(::FrameComponents, ::FrameComponents, axes::Tuple, field::Symbol) = (axes, ())

load_axes(components, value_components, axes::Tuple, field::Symbol) = (
    selected_axes(components, axes, field),
    selected_axes(value_components, axes, field),
)


"""
    selected_axes(selection, axes, field)

XXXX Return the physical axes along which the components that `selection` selects lie, for
a
vector field called `field` whose components lie along `axes`, throwing an `ArgumentError`
when it selects a component the field does not have.
"""
function selected_axes(selection, axes::Tuple, field::Symbol)
    indices = selected_indices(selection, length(axes))
    for k in indices
        if !(1 <= k <= length(axes))
            throw(
                ArgumentError(
                    "a load selects component $k of field $field, which has " *
                        "$(length(axes)) component(s), along the axes $axes",
                ),
            )
        end
    end
    return Tuple(axes[k] for k in indices)
end


# ---------------------------------------------------------------------------------------- #
# ---------------------------------------- Context --------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    PointContext

Everything the evaluation at one quadrature point reads, concretely typed: each field's
values and coefficients (and history levels) and how its quantities are lifted into three
dimensions ([`FieldLift`](@ref)), the laws and the results of those already evaluated at
the point, the step, the cell or facet the point is on (by which each law finds where its
state is stored), the point's reference position in the mesh's coordinates, and, on a
facet, its outward normal, lifted into three dimensions.
"""
struct PointContext{
    V<:NamedTuple,
    C<:NamedTuple,
    H<:NamedTuple,
    F<:NamedTuple,
    L<:Tuple,
    R<:Tuple,
    S,
    E,
    X,
    N,
}
    values::V
    point::Int
    coefficients::C
    history::H
    lifts::F
    laws::L
    results::R
    step::S
    entity::E
    position::X
    normal::N
end

with_result(context::PointContext, result) = PointContext(
    context.values,
    context.point,
    context.coefficients,
    context.history,
    context.lifts,
    context.laws,
    (context.results..., result),
    context.step,
    context.entity,
    context.position,
    context.normal,
)


# ---------------------------------------------------------------------------------------- #
# ----------------------------------- Values and laws ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    node_value(node, context)

XXXX Return the value of `node` at the point of `context`.
"""
node_value(::FieldNode{F,Op}, context::PointContext) where {F,Op} = operator_value(
    Op(),
    context.lifts[F],
    context.values[F],
    context.point,
    context.coefficients[F],
    0,
    context.position,
)

node_value(::LawOutputNode{K,Name}, context::PointContext) where {K,Name} =
    context.results[K][1][Name]

function node_value(node::RateNode{F,Op,Order}, context::PointContext) where {F,Op,Order}
    values, lift, X = context.values[F], context.lifts[F], context.position
    current =
        operator_value(Op(), lift, values, context.point, context.coefficients[F], 0, X)
    levels = history_levels(Op(), lift, values, context.point, context.history[F], X)
    return first(rate(node.integrator, Order, current, levels, context.step))
end

node_value(::PreviousNode{F,Op,Order}, context::PointContext) where {F,Op,Order} =
    operator_value(
        Op(),
        context.lifts[F],
        context.values[F],
        context.point,
        context.history[F][Order+1],
        Order,
        context.position,
    )

node_value(load::LoadNode, context::PointContext) = load_value(load, context)

# A density parameter is either a number, or a prescription evaluated at the end of the
# step, like every other parameter.
node_value(node::DensityParameterNode{<:Real}, ::PointContext) = node.value
node_value(node::DensityParameterNode, context::PointContext) =
    prescribed_value(node.value, context.position, end_time(context.step))

# The inertial force f = ρ_0 a.
node_value(node::InertiaNode, context::PointContext) =
    node_value(node.density, context) * node_value(node.acceleration, context)


"""
    history_levels(operator, lift, values, point, levels, X)

XXXX Return `operator` applied to each level of a field's history at `point`, lifted by
`lift`
at the reference position `X`, as a tuple.
"""
history_levels(operator, lift, values, point, levels::Tuple, X) = ntuple(
    k -> operator_value(operator, lift, values, point, levels[k], k - 1, X),
    Val(length(levels)),
)


"""
    evaluate_laws(laws, context, stores = Val(true))

XXXX Evaluate `laws` in order at the point of `context`, each reading the results of those
before it, and return the context with their results. A law whose parameters vary through
the body is evaluated with their values at the point (see [`point_law`](@ref)). A law with
state starts from its state at ``t_n`` and, when `stores` is `Val(true)`, writes its new
state into the iterate.
The kernels of cached pieces of the tangent evaluate laws only for their tangents, and
pass `Val(false)`, so that building a piece leaves the state alone.
"""
evaluate_laws(::Tuple{}, context::PointContext, stores::Val=Val(true)) = context

function evaluate_laws(laws::Tuple, context::PointContext, stores::Val=Val(true))
    node = first(laws)
    law = point_law(node.law, node.parameters, context)
    inputs = map(input -> node_value(input, context), node.inputs)
    slot = state_slot(node.states, context)
    state_n = node.states === nothing ? nothing : node.states[1][slot]
    outputs, tangents, state_new = constitutive_update(law, inputs, state_n, context.step)
    store_state!(stores, node.states, slot, state_new)
    result = (outputs, tangents)
    return evaluate_laws(Base.tail(laws), with_result(context, result), stores)
end

"""
    state_slot(states, context)

XXXX Return where the state of a law with `states` is stored for the point of
`context`, in the
layout of the law's own points, or `0` for a law without state. The layout is looked up by
the point's cell (or facet), a dictionary lookup per point and stateful law, which we
accept so that a law stores nothing where it does not act.
"""
state_slot(::Nothing, ::PointContext) = 0
state_slot(states::Tuple, context::PointContext) =
    point_slot(states[3], context.entity, context.point)


"""
    point_law(law, parameters, context)

XXXX Return `law` as it is at the point of `context`: with each of its `parameters` (a named
tuple of prescriptions) replaced by its value at the point's reference position, at the
end of the step, when the law is evaluated. A law with no varying parameters is returned
as it is, so that it costs nothing.
"""
point_law(law, ::NamedTuple{()}, ::PointContext) = law

function point_law(law, parameters::NamedTuple, context::PointContext)
    # Parameters are evaluated at t_{n+1}, like every other input of the update.
    X, time = context.position, end_time(context.step)
    values = map(parameter -> prescribed_value(parameter, X, time), parameters)
    return with_parameters(law, values)
end


store_state!(::Val, ::Nothing, slot, state_new) = nothing
store_state!(::Val{false}, ::Tuple, slot, state_new) = nothing

function store_state!(::Val{true}, states::Tuple, slot, state_new)
    states[2][slot] = state_new
    return nothing
end


# ---------------------------------------------------------------------------------------- #
# -------------------------------------- Variations -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    OrderOf{G,K}()

XXXX The direction of the variation that builds one cached piece of the tangent: along the
shape functions of the field `G`, through its time derivatives of order `K` alone (its
value, for ``K = 0``), with the integrator's factor left out. Summed over the orders, with
their factors ``a_K``, these pieces are the variation along `Val(G)`:

```math
\\frac{∂ r}{∂ x_G} = \\sum_K a_K \\, \\frac{∂ r}{∂ x_G^{(K)}}, \\qquad a_0 = 1 .
```
"""
struct OrderOf{G,K} end


"""
    Direction

A direction in which nodes are varied: `Val(G)`, along the field `G` with every rate scaled
by its integrator's factor, or [`OrderOf{G,K}`](@ref OrderOf), through derivatives of order
`K` alone.
"""
const Direction = Union{Val,OrderOf}

column_field(::Val{G}) where {G} = G
column_field(::OrderOf{G}) where {G} = G


"""
    node_variation(node, context, direction, index)

XXXX Return the variation of `node` at the point of `context` along the shape function
`index`
of the field of `direction` (a [`Direction`](@ref)), or `Zero()` when it is structurally
zero, which dispatch decides from the types alone.
"""
node_variation(::FieldNode{F,Op}, context::PointContext, ::Val{F}, index) where {F,Op} =
    field_shape_variation(Op(), Val(F), context, index)
node_variation(
    ::FieldNode{F,Op},
    context::PointContext,
    ::OrderOf{F,0},
    index,
) where {F,Op} = field_shape_variation(Op(), Val(F), context, index)
node_variation(::FieldNode, ::PointContext, ::Direction, index) = Zero()

function node_variation(
    node::RateNode{F,Op,Order},
    context::PointContext,
    field::Val,
    index,
) where {F,Op,Order}
    δ = node_variation(FieldNode{F,Op}(), context, field, index)
    return rate_factor(node.integrator, Order, context.step.Δt) * δ
end

# A cached piece takes a rate of its own order with a unit factor, and no other.
node_variation(
    ::RateNode{F,Op,Order},
    context::PointContext,
    ::OrderOf{F,Order},
    index,
) where {F,Op,Order} = field_shape_variation(Op(), Val(F), context, index)
node_variation(::RateNode, ::PointContext, ::OrderOf, index) = Zero()


"""
    field_shape_variation(operator, Val(F), context, index)

XXXX Return the variation of `operator` of the field `F` along its shape function `index`
at the
point of `context`, lifted into three dimensions (see [`shape_variation`](@ref)).
"""
field_shape_variation(operator, ::Val{F}, context::PointContext, index) where {F} =
    shape_variation(
        operator,
        context.lifts[F],
        context.values[F],
        context.point,
        index,
        context.position,
    )

node_variation(::PreviousNode, ::PointContext, ::Direction, index) = Zero()

function node_variation(
    ::LawOutputNode{K,Name},
    context::PointContext,
    field::Direction,
    index,
) where {K,Name}
    tangents = context.results[K][2][Name]
    inputs = context.laws[K].inputs
    return law_variation(keys(tangents), tangents, inputs, context, field, index)
end

# Only a Robin value depends on the solution, through the trace it works against.
node_variation(::LoadNode, ::PointContext, ::Direction, index) = Zero()

# A density parameter does not depend on the solution.
node_variation(::DensityParameterNode, ::PointContext, ::Direction, index) = Zero()

@doc raw"""
    node_variation(node::InertiaNode, context, direction, index)

XXXX Return the variation of the inertial force by the product rule,

```math
δf = ρ_0 \, δa + δρ_0 \, a ,
```

where the second term is present only for a density that depends on the solution. For a
density parameter it is `Zero()` by type, so the acceleration is not evaluated for it.
"""
function node_variation(
    node::InertiaNode,
    context::PointContext,
    direction::Direction,
    index,
)
    ρ = node_value(node.density, context)
    δa = node_variation(node.acceleration, context, direction, index)
    δρ = node_variation(node.density, context, direction, index)
    return ρ * δa + density_variation_term(δρ, node.acceleration, context)
end


"""
    density_variation_term(δρ, acceleration, context)

XXXX Return ``δρ_0 \\, a``, the part of the variation of the inertial force that comes from
a density that depends on the solution, or `Zero()` when `δρ` is structurally zero.
"""
density_variation_term(::Zero, acceleration, ::PointContext) = Zero()
density_variation_term(δρ, acceleration, context::PointContext) =
    δρ * node_value(acceleration, context)

function node_variation(
    load::LoadNode{S,Q,<:Robin},
    context::PointContext,
    field::Direction,
    index,
) where {S,Q}
    # δQ = σ_Q h δv, with the sign that makes a positive coefficient resist.
    δ = node_variation(load.trace, context, field, index)
    return robin_slope(load.value, load.quantity) * mask_components(δ, load.indices)
end

function node_variation(
    load::LoadNode{VectorField,Q,<:Robin{NormalTangential}},
    context::PointContext,
    field::Direction,
    index,
) where {Q}
    # δQ = σ_Q (c_n δv_n + c_t (δv - δv_n)), with δv_n = (δv · n_0) n_0.
    δ = node_variation(load.trace, context, field, index)
    return normal_tangential_variation(load, δ, context.normal)
end


"""
    normal_tangential_variation(load, δ, n)

XXXX Return the variation of the load of a Robin value with a [`NormalTangential`](@ref)
coefficient for the variation `δ` of its trace on a facet with lifted normal `n`, or
`Zero()` when `δ` is structurally zero.
"""
normal_tangential_variation(::LoadNode, ::Zero, ::Vec) = Zero()

function normal_tangential_variation(load::LoadNode, δ::Vec, n::Vec)
    σ_Q = residual_sign(load.quantity)
    δQ = σ_Q*normal_tangential_product(load.value.coefficient, n, δ)
    return mask_components(δQ, load.indices)
end


"""
    law_variation(names, tangents, inputs, context, field, index)

XXXX Return the sum over the input slots `names` of the law's tangent with respect to each,
contracted with the variation of that input. A tangent the law leaves out is a structural
zero, as its contract allows, so only the slots of `tangents` are visited.
"""
law_variation(::Tuple{}, tangents, inputs, context, field, index) = Zero()

function law_variation(names::Tuple, tangents, inputs, context, field, index)
    name = first(names)
    δ = node_variation(inputs[name], context, field, index)
    head = apply_tangent(tangents[name], δ)
    return head + law_variation(Base.tail(names), tangents, inputs, context, field, index)
end


"""
    apply_tangent(tangent, δ)

XXXX Return the tangent of an output with respect to an input, contracted with the
variation `δ`
of that input over all of `δ`'s indices: a product for a scalar, a single contraction for a
vector, a double contraction for a second-order tensor, and `Zero()` for a structural zero.
"""
apply_tangent(::Any, ::Zero) = Zero()
apply_tangent(::Number, ::Zero) = Zero()
apply_tangent(tangent::Number, δ) = tangent * δ
apply_tangent(tangent, δ::Number) = tangent * δ
apply_tangent(tangent::Number, δ::Number) = tangent * δ
apply_tangent(tangent::AbstractTensor, δ::Vec) = tangent ⋅ δ
apply_tangent(tangent::AbstractTensor, δ::SecondOrderTensor) = tangent ⊡ δ


"""
    pair(test, flux)

XXXX Return the work-conjugate pairing of a test-side variation and a flux: a product, a dot
product, or a double contraction.
"""
pair(test::Number, flux::Number) = test * flux
pair(test::Vec, flux::Vec) = test ⋅ flux
pair(test::SecondOrderTensor, flux::SecondOrderTensor) = test ⊡ flux


# ---------------------------------------------------------------------------------------- #
# --------------------------------- Selections of loads --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    lowered_selection(selection, reduction)

XXXX Return what a load keeps of the component selection `selection` of its condition, on a
mesh placed by `reduction`: a [`Tangential`](@ref) selection becomes the
[`AbstractTangentRule`](@ref) that finds its tangent, and any other selection is kept as
it is.
"""
lowered_selection(selection::AbstractComponentSelection, ::AbstractDimensionalReduction) =
    selection

function lowered_selection(
    selection::Tangential,
    reduction::AbstractDimensionalReduction,
)
    axes = mesh_axes(reduction)
    if selection.direction !== nothing
        return ShearDirection(Vec{PHYSICAL_DIMENSION}(selection.direction))
    elseif length(axes) == 2
        return InPlaneTangent{axes[1],axes[2]}()
    else
        return NoTangent()
    end
end

# The selection of a load also knows the components its value was written for, and the
# field it acts on, which only frame components need.
lowered_selection(
    selection::AbstractComponentSelection,
    ::AbstractComponentSelection,
    reduction::AbstractDimensionalReduction,
    ::Field,
) = lowered_selection(selection, reduction)

function lowered_selection(
    selection::FrameComponents,
    written::FrameComponents,
    reduction::AbstractDimensionalReduction,
    field::Field,
)
    # The frame has as many components as the field; the load acts on some of them and
    # its value is written for some (the same, unless a later phase took some over).
    count = component_count(field, reduction)
    acting = Tuple(selected_indices(selection.components, count))
    value = Tuple(selected_indices(written.components, count))
    axes = mesh_axes(reduction)
    rule = frame_tangent_rule(selection.frame, reduction)
    return FrameRule{axes,acting,value}(rule)
end


"""
    FrameRule{A,K,V}(rule)

XXXX The lowered form of [`FrameComponents`](@ref): the [`AbstractTangentRule`](@ref) `rule`
that finds the first tangent ``t_1`` of the frame, on a mesh whose axes are `A` (by which
the position of a point is lifted), with the frame components `K` that the load acts on and
the frame components `V` its value is written for, each a tuple of indices among 1 (the
normal), 2 (``t_1``) and 3 (``t_2 = N \\times t_1``).
"""
struct FrameRule{A,K,V,R<:AbstractTangentRule}
    rule::R
end

FrameRule{A,K,V}(rule::R) where {A,K,V,R<:AbstractTangentRule} = FrameRule{A,K,V,R}(rule)


# ---------------------------------------------------------------------------------------- #
# ----------------------------------------- Loads ---------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    load_value(load, context)

XXXX Return the value of the load of a natural condition at the point of `context`, as
it pairs with the lifted test function, in the internal representation (tension positive,
outward normals): a flux on a scalar field as given (an outward flux), a traction on the
axes of the loaded components (its value read on the components it was written for), a
normal traction as ``s \\, τ_n \\, n_0`` and a pressure as ``-p \\, n_0``, with the
lifted normal ``n_0`` and the normal sign ``s`` of the problem's sign convention (see
[`convention_factor`](@ref)).
"""
function load_value(load::LoadNode, context::PointContext)
    time = end_time(context.step)
    trace = selected_trace(load, context)
    value = load_prescribed_value(load, context.position, time, trace)
    return shaped_load(load, value, context)
end

@doc raw"""
    load_value(load::LoadNode{VectorField,Q,<:Robin{NormalTangential}}, context)

XXXX Return the load of a Robin value with a [`NormalTangential`](@ref) coefficient at the
point of `context`,

```math
Q = σ_Q \left( c_n \, w_n + c_t \, (w - w_n) \right) + f \, Q_0 ,
\qquad w = v - v_\text{ref} , \quad w_n = (w \cdot n_0) \, n_0 ,
```

laid out on the physical axes, with the lifted trace ``v`` and the lifted reference normal
``n_0``. The split acts on every component, so the reference and the offset are expanded
from the components they are written for onto the axes.
"""
function load_value(
    load::LoadNode{VectorField,Q,P,N,M},
    context::PointContext,
) where {Q,P<:Robin{NormalTangential},N,M}
    X = context.position
    time = end_time(context.step)
    robin = load.value

    # The trace, its reference and the offset, all on the physical axes.
    v = node_value(load.trace, context)
    v_ref = expanded_value(prescribed_value(robin.reference, X, time), load, Val(M))
    Q_0 = expanded_value(prescribed_value(robin.offset, X, time), load, Val(M))

    # Q = σ_Q (c_n w_n + c_t (w - w_n)) + f Q_0, with the sign that makes a positive
    # coefficient resist, and the offset converted from the user's convention.
    σ_Q = residual_sign(load.quantity)
    f = convention_factor(load)
    split = normal_tangential_product(robin.coefficient, context.normal, v - v_ref)
    Q_val = σ_Q*split + f*Q_0
    return mask_components(Q_val, load.indices)
end


"""
    expanded_value(value, load, Val(M))

XXXX Return `value`, written for the `M` components the value of `load` is written for, as
a three-dimensional vector on the physical axes those components lie along, and zero on the
others.
"""
expanded_value(value, load::LoadNode, ::Val{M}) where {M} =
    expand_components(load_entries(value, Val(M)), load.value_indices)


"""
    load_prescribed_value(load, X, t, trace)

XXXX Return the value of the prescription of `load` at the reference position `X` and the
time `t`, converted from the user's sign convention into the internal one by
[`convention_factor`](@ref), before it is shaped. A [`Robin`](@ref) value is evaluated
through [`robin_value`](@ref), with the quantity of the load (which decides the sign that
makes its coefficient resist) and the value `trace` of the trace it works against; only
its offset is converted, since its coefficient is physical and does not flip.
"""
load_prescribed_value(load::LoadNode, X, t, trace) =
    scaled_value(convention_factor(load), prescribed_value(load.value, X, t; trace=trace))

load_prescribed_value(load::LoadNode{S,Q,<:Robin}, X, t, trace) where {S,Q} = robin_value(
    load.value,
    load.quantity,
    X,
    t,
    trace;
    offset_factor=convention_factor(load),
)


"""
    convention_factor(load)

XXXX Return the factor that converts a value of `load` from the user's sign convention into
the internal one: the normal sign ``s`` (see [`normal_sign`](@ref)) for a normal quantity,
which the user measures along ``s \\, n_0`` and the residual along the outward normal
``n_0`` (a normal flux, and a traction on the `Normal()` component), and ``1`` for
everything else. A traction on the axes has no inwards or outwards, and a pressure is
compressive positive under every convention, so neither is converted.
"""
convention_factor(::LoadNode) = 1

convention_factor(
    load::LoadNode{ScalarField,<:Union{ReferenceNormalFlux,SpatialNormalFlux}},
) = load.normal_sign

convention_factor(load::LoadNode{VectorField,Q,P,N,M,T,<:Normal}) where {Q,P,N,M,T} =
    load.normal_sign


"""
    scaled_value(factor, value)

XXXX Return `value` (a number, or a tuple or vector of numbers) multiplied by `factor`.
"""
scaled_value(factor::Integer, value::Number) = factor*value
scaled_value(factor::Integer, value::Tuple) = map(entry -> factor*entry, value)
scaled_value(factor::Integer, value::AbstractVector) = factor .* value

shaped_load(::LoadNode{ScalarField}, value, ::PointContext) = Float64(value)

# A normal traction lies along the lifted normal, on the components the load still acts on.
shaped_load(
    load::LoadNode{VectorField,Q,P,N,M,T,<:Normal},
    value,
    context::PointContext,
) where {Q,P,N,M,T} = mask_components(Float64(value) * context.normal, load.indices)

# A shear traction lies along the tangent its rule gives, on the components the load still
# acts on. The tangent is found from the user's normal ν = s N (see `user_normal`), so that
# the in-plane tangent of a reduced mesh follows the right-hand rule about it; a shear
# direction projects the same way onto either normal.
shaped_load(
    load::LoadNode{VectorField,Q,P,N,M,T,<:AbstractTangentRule},
    value,
    context::PointContext,
) where {Q,P,N,M,T} = mask_components(
    Float64(value) * tangent_vector(load.selection, user_normal(load, context)),
    load.indices,
)

# A load in a frame is laid out over the frame components its value is written for, kept
# on those the load still acts on, and turned onto the physical axes. The frame is built
# on the user's normal ν, so it is right-handed under either convention.
function shaped_load(
    load::LoadNode{VectorField,Q,P,N,M,T,<:FrameRule},
    value,
    context::PointContext,
) where {Q,P,N,M,T}
    c = frame_entries(load.selection, value)

    # t = c_1 ν + c_2 t_1 + c_3 t_2, with ν = s N and t_2 = ν × t_1.
    ν = user_normal(load, context)
    X = lifted_position(load.selection, context.position)
    t_1 = first_tangent(load.selection.rule, ν, X)
    t_2 = ν × t_1
    t = c[1] * ν + c[2] * t_1 + c[3] * t_2
    return mask_components(t, load.indices)
end


@doc raw"""
    user_normal(load, context)

XXXX Return the normal as the user of `load` sees it at the point of `context`, ``ν = s \,
N``, with ``N`` the lifted outward reference normal and ``s`` the [`normal_sign`](@ref) of
the convention: outwards under `TensionPositive()`, inwards under `CompressionPositive()`.
Tangents and frames are built on it, so that the right-hand rule holds about the normal the
user's components are measured along.
"""
user_normal(load::LoadNode, context::PointContext) = load.normal_sign * context.normal

"""
    frame_entries(rule, value)

XXXX Return the value `value` of a load in a frame, written for the frame components `V`
of the [`FrameRule`](@ref) `rule`, as the three frame components ``(c_1, c_2, c_3)``, zero
on the components it is not written for and on those the load no longer acts on (outside
`K`).
"""
function frame_entries(::FrameRule{A,K,V}, value) where {A,K,V}
    entries = load_entries(value, Val(length(V)))
    c = Vec{PHYSICAL_DIMENSION}(
        k -> (k in K && k in V) ? entries[findfirst(==(k), V)] : 0.0,
    )
    return c
end


"""
    lifted_position(rule, X)

XXXX Return the position `X`, in the coordinates of a mesh whose axes are those of the
[`FrameRule`](@ref) `rule`, lifted into three dimensions.
"""
lifted_position(::FrameRule{A}, X::Vec) where {A} = embed_vector(X, Val(A))


# Protect against a pressure on the normal or tangential components, which `vertex_issue`
# refuses before any kernel is built (a pressure acts along the normal, on every
# component).
function shaped_load(
    ::LoadNode{
        VectorField,
        <:Union{ReferencePressure,SpatialPressure},
        P,
        N,
        M,
        T,
        <:Union{Normal,AbstractTangentRule,FrameRule},
    },
    value,
    context::PointContext,
) where {P,N,M,T}
    throw(ArgumentError("a pressure acts on every component, not on the normal one"))
end

shaped_load(
    ::LoadNode{VectorField,<:Union{ReferencePressure,SpatialPressure}},
    value,
    context::PointContext,
) = -Float64(value) * context.normal

function shaped_load(
    load::LoadNode{VectorField,Q,P,N,M},
    value,
    context::PointContext,
) where {Q,P,N,M}
    # The value is laid out over the components it was written for; we keep only those
    # the load still acts on (all of them, unless a later phase has narrowed it).
    entries = load_entries(value, Val(M))
    written = expand_components(entries, load.value_indices)
    return mask_components(written, load.indices)
end


"""
    load_entries(value, Val(N))

XXXX Return the `N` prescribed entries of a load on `N` components as a tuple of `Float64`.
"""
load_entries(value::Number, ::Val{1}) = (Float64(value),)

function load_entries(value, ::Val{N}) where {N}
    if length(value) != N
        throw(ArgumentError("a load on $N components was given $(length(value)) values"))
    end
    return ntuple(k -> Float64(value[k]), Val(N))
end


"""
    expand_components(entries, indices)

XXXX Return the three-dimensional vector holding `entries` on the physical axes `indices`
and
zero on the others.
"""
expand_components(entries::NTuple{N,Float64}, indices::NTuple{N,Int}) where {N} =
    Vec{PHYSICAL_DIMENSION}(k -> component_entry(k, entries, indices))

function component_entry(k::Int, entries::Tuple, indices::Tuple)
    for (entry, index) in zip(entries, indices)
        if index == k
            return entry
        end
    end
    return 0.0
end


"""
    selected_trace(load, context)

XXXX Return the trace a Robin load works against on the components its value is written
for (a
number for a scalar field or one component, a tuple otherwise), so that it lines up with
the value's reference and offset, or `nothing` for any other load. The trace is lifted, so
its components are read on the axes they lie along.
"""
selected_trace(::LoadNode{S,Q,P,N,M,Nothing}, ::PointContext) where {S,Q,P,N,M} = nothing

selected_trace(
    load::LoadNode{ScalarField,Q,P,N,M,<:FieldNode},
    context::PointContext,
) where {Q,P,N,M} = node_value(load.trace, context)

function selected_trace(
    load::LoadNode{VectorField,Q,P,N,M,<:FieldNode},
    context::PointContext,
) where {Q,P,N,M}
    trace = node_value(load.trace, context)
    if M == 1
        return trace[load.value_indices[1]]
    end
    return ntuple(k -> trace[load.value_indices[k]], Val(M))
end


"""
    mask_components(δ, indices)

XXXX Return `δ` with the components not in `indices` set to zero.
"""
mask_components(::Zero, ::Tuple) = Zero()
mask_components(δ::Number, ::Tuple) = δ
mask_components(δ::Vec{dim}, indices::Tuple) where {dim} =
    Vec{dim}(k -> k in indices ? δ[k] : zero(δ[k]))


# ---------------------------------------------------------------------------------------- #
# ----------------------------------------- Support -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    evaluation_issues(problem, member)

XXXX Return a description of everything in the term of `member` that cannot yet be
evaluated,
so that a kernel is refused when it is built rather than part-way through an assembly.
"""
function evaluation_issues(problem::Problem, member::GroupTerm)
    term = member.term
    assumption = kinematic_assumption(problem)
    issues = String[]

    # The test side must be a field operator, so that its variation is constant.
    tested = term_test(term).vertex
    if !(tested isa FieldLevelOperator)
        push!(issues, "a test side $(vertex_label(tested))")
    end

    # The measure must be referential, or coincide with it.
    measure = term_measure(term)
    if measure_transformation_rule(measure) !== nothing && assumption isa FiniteStrain
        push!(issues, "a $(nameof(typeof(measure))) measure under finite strains")
    end

    # Every vertex of the flux must be one the evaluation knows.
    for vertex in collect_vertices(term_flux(term))
        reason = vertex_issue(vertex, assumption)
        if reason !== nothing
            push!(issues, reason)
        end
    end
    return unique!(issues)
end


"""
    vertex_issue(vertex, assumption)

XXXX Return why `vertex` cannot yet be evaluated under `assumption`, or `nothing` when
it can.
"""
vertex_issue(
    vertex::AbstractVertex,
    ::AbstractKinematicAssumption
) = "a $(nameof(typeof(vertex))) vertex"
vertex_issue(::FieldLevelOperator, ::AbstractKinematicAssumption) = nothing
vertex_issue(::ConstitutiveOutput, ::AbstractKinematicAssumption) = nothing
vertex_issue(::InertialForce, ::AbstractKinematicAssumption) = nothing
vertex_issue(::Rate{<:FieldLevelOperator}, ::AbstractKinematicAssumption) = nothing
vertex_issue(::Previous{<:FieldLevelOperator}, ::AbstractKinematicAssumption) = nothing
vertex_issue(::Previous{<:Rate{<:FieldLevelOperator}}, ::AbstractKinematicAssumption) =
    nothing
vertex_issue(
    vertex::Rate,
    ::AbstractKinematicAssumption
) = "$(rate_label(vertex)), a rate of a derived quantity"
vertex_issue(
    vertex::Previous,
    ::AbstractKinematicAssumption
) = "$(previous_label(vertex)), a previous value of a derived quantity"

function vertex_issue(load::BoundaryLoad, assumption::AbstractKinematicAssumption)
    quantity = load.quantity
    supported = Union{
        ReferenceTraction,
        SpatialTraction,
        ReferencePressure,
        SpatialPressure,
        ReferenceNormalFlux,
        SpatialNormalFlux,
    }
    if !(quantity isa supported)
        return "a $quantity load"
    elseif assumption isa FiniteStrain && is_follower_quantity(quantity)
        return "a follower load ($quantity) under finite strains"
    elseif depends_on_current_position(load.value) && assumption isa FiniteStrain
        return "a load that depends on the current position"
    elseif quantity isa Union{ReferencePressure,SpatialPressure} &&
        (!selects_all(load.components) || load.value isa Robin)
        return "a pressure on some components, or with a Robin value"
    elseif load.components isa Normal
        return normal_load_issue(load)
    elseif load.components isa Tangential
        return tangential_load_issue(load)
    elseif load.components isa FrameComponents
        return frame_load_issue(load)
    elseif !(load.components isa Union{AllComponents,SomeComponents,AllComponentsExcept})
        return "a load on $(nameof(typeof(load.components))) components"
    elseif !(
        load.value_components isa Union{AllComponents,SomeComponents,AllComponentsExcept}
    )
        return "a load written on $(nameof(typeof(load.value_components))) components"
    elseif load.value isa Robin && !(load.trace isa ValueTrace)
        return "a Robin value on the $(load.trace) trace"
    elseif load.value isa Robin{NormalTangential} &&
        (!(quantity isa Union{ReferenceTraction,SpatialTraction}) ||
        !(load.components isa AllComponents))
        return "a NormalTangential coefficient on anything but every component of a " *
               "traction"
    end
    return nothing
end


"""
    normal_load_issue(load)

XXXX Return why the kernels cannot evaluate `load`, a load on the `Normal()` component of
its trace, or `nothing` when they can. A normal traction is a scalar along the reference
normal, so it must be a traction (a [`ReferenceTraction`](@ref), or a
[`SpatialTraction`](@ref) under small strains, where the two agree; under finite strains a
spatial traction is already refused as a follower load), on the whole contraction (not on
components of it, which only a tensor trace has), written for the normal component, and
without a [`Robin`](@ref) value (a normal spring is a [`NormalTangential`](@ref)
coefficient on every component).
"""
function normal_load_issue(load::BoundaryLoad)
    if !(load.quantity isa Union{ReferenceTraction,SpatialTraction})
        return "a $(load.quantity) load on the normal component"
    elseif !selects_all(load.components.components)
        return "a load on components of the normal contraction"
    elseif !(load.value_components isa Normal)
        return "a load on the normal component, written on " *
               "$(nameof(typeof(load.value_components))) components"
    elseif load.value isa Robin
        return "a Robin value on the normal component (a normal spring is a " *
               "NormalTangential coefficient on every component)"
    end
    return nothing
end


"""
    tangential_load_issue(load)

XXXX Return why the kernels cannot evaluate `load`, a load on the [`Tangential`](@ref)
components of its trace, or `nothing` when they can. A shear traction is a scalar along a
tangent, so it must be a traction (a [`ReferenceTraction`](@ref), or a
[`SpatialTraction`](@ref) under small strains), written for the tangential components it
loads (the tangential part of a traction written on the axes, which is what remains when a
later phase takes its normal component, is not yet evaluated), and without a
[`Robin`](@ref) value (an isotropic shear spring is a [`NormalTangential`](@ref)
coefficient on every component).
"""
function tangential_load_issue(load::BoundaryLoad)
    if !(load.quantity isa Union{ReferenceTraction,SpatialTraction})
        return "a $(load.quantity) load on the tangential components"
    elseif !(load.value_components isa Tangential)
        return "a load on the tangential components, written on " *
               "$(nameof(typeof(load.value_components))) components"
    elseif load.value isa Robin
        return "a Robin value on the tangential components (a shear spring is a " *
               "NormalTangential coefficient on every component)"
    end
    return nothing
end


"""
    frame_load_issue(load)

XXXX Return a description of what cannot yet be evaluated in the load `load` on
[`FrameComponents`](@ref), or `nothing`: only a traction, written in the same frame, and
without a [`Robin`](@ref) value (a coefficient diagonal in a frame is not yet built).
"""
function frame_load_issue(load::BoundaryLoad)
    if !(load.quantity isa Union{ReferenceTraction,SpatialTraction})
        return "a $(load.quantity) load on frame components"
    elseif !(load.value_components isa FrameComponents) ||
        !isequal(load.value_components.frame, load.components.frame)
        return "a load on frame components, written on other components"
    elseif load.value isa Robin
        return "a Robin value on frame components (a coefficient diagonal in a frame " *
               "is not yet built)"
    end
    return nothing
end
