#=
YYYY
Essential conditions and the constraint handler.

An essential condition constrains the trial space: the degrees of freedom that carry its
trace on its region are given the prescribed value, and the test functions vanish there.
Hamersley imposes these by elimination through Ferrite's `ConstraintHandler`, which knows
where each degree of freedom sits on a facet, an edge or a vertex, and how to apply the
constraints to a matrix and a vector.

This file turns the essential conditions of every phase into such a handler. Each condition
is resolved against the mesh: its region becomes a Ferrite set (facets, vertices, or the
edges where two facet sets meet), its symbolic component selection becomes the indices of
the field's components, and its value becomes a callback of the reference position and the
time, laid out on the components it still applies (a condition narrowed by a later phase
keeps the layout it was written with). A field defined on only part of the body needs
nothing special: Ferrite adds a condition to each sub-handler that carries the field, on
the entities of its own cells, so a condition acts on the part of its region that bounds
the field's domain.

A handler is built once per distinct set of essential conditions, and closed. Its values
are then written at every step by `update_essential_values!`, which also resolves the
values that read the solution (a `Hold()`, a `PrescribedRate`) and refuses two conditions
that give one degree of freedom different values. Phases that inherit their essential
conditions unchanged share one handler. What a cached factorisation depends on is the set
of constrained degrees of freedom (and the coefficients of any affine constraints), not
the handler, so each handler records a hash of these for the `FactorisationKey`.

`Normal()` and `Tangential()` selections become rows at the nodes of their facet sets,
solved node by node for every condition of the phase at once, and imposed as affine
constraints between the components at each node (see the section on them below).
=#


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Regions on a grid --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    region_entities(grid, region)

This function looks in `grid` to find the entities (nodes, facets, edges) that `region` specifies. Specifically, it looks for the `FacetIndex` set of a [`FacetSet`](@ref), the `VertexIndex` set of a [`VertexSet`](@ref), and, for an [`EdgeSet`](@ref) given as the meeting of two facet sets, the `EdgeIndex` set of the edges they share (see [`shared_edges`](@ref)).
"""
region_entities(grid::Ferrite.AbstractGrid, region::FacetSet) =
    Ferrite.getfacetset(grid, String(region.name))

region_entities(grid::Ferrite.AbstractGrid, region::VertexSet) =
    Ferrite.getvertexset(grid, String(region.name))

function region_entities(grid::Ferrite.AbstractGrid, region::EdgeSet)
    # Ferrite doesn't have native edge sets, so we have to work them out from where two facet sets meet. If there isn't anything that can sensibly work, throw an error
    if region.between === nothing
        throw(ArgumentError("the grid cannot provide $(region_label(region))"))
    end
    # Otherwise, get the two facet set names
    first_name, second_name = region.between
    # The entities are the shared edges of the facet sets
    entities = shared_edges(
        grid,
        Ferrite.getfacetset(grid, String(first_name)),
        Ferrite.getfacetset(grid, String(second_name)),
    )
    return entities
end


"""
    shared_edges(grid, first_facets, second_facets)

XXXX Return, as an ordered set of `EdgeIndex`, the edges of a three-dimensional `grid` that
lie on a facet of `first_facets` and on a facet of `second_facets`.

An edge is identified by the pair of vertices at its ends, so that the same edge seen from
two cells is one edge. Every cell that sees a shared edge through either facet set
contributes its own `EdgeIndex`: when the field is defined on part of the body, Ferrite
keeps only the entities of the cells that carry it, so the edge must be reachable from
each of them. Ferrite constrains a degree of freedom reached twice only once.
"""
function shared_edges(grid::Ferrite.AbstractGrid, first_facets, second_facets)
    first_edges = facet_edges(grid, first_facets)
    second_edges = facet_edges(grid, second_facets)

    # The edges on both sets, each with every local edge of every cell that reaches it.
    entities = Ferrite.OrderedSet{Ferrite.EdgeIndex}()
    for key in keys(first_edges)
        if haskey(second_edges, key)
            union!(entities, first_edges[key])
            union!(entities, second_edges[key])
        end
    end
    return entities
end


"""
    facet_edges(grid, facets)

XXXX Return a dictionary from each edge of the `facets` of a three-dimensional `grid`,
identified by the sorted pair of vertices at its ends, to the `EdgeIndex` of every cell's
local edge that is that edge on one of the `facets`. A local edge of a cell lies on a facet
when both of its vertices are vertices of the facet.
"""
function facet_edges(grid::Ferrite.AbstractGrid, facets)
    edges = Dict{Tuple{Int,Int},Vector{Ferrite.EdgeIndex}}()
    for (cell_index, local_facet) in facets
        cell = Ferrite.getcells(grid, cell_index)
        facet_vertices = Ferrite.facets(cell)[local_facet]

        # The cell's edges whose two ends are vertices of the facet lie on it.
        for (local_edge, edge_vertices) in enumerate(Ferrite.edges(cell))
            if all(in(facet_vertices), edge_vertices)
                key = minmax(edge_vertices[1], edge_vertices[2])
                push!(
                    get!(edges, key, Ferrite.EdgeIndex[]),
                    Ferrite.EdgeIndex(cell_index, local_edge),
                )
            end
        end
    end
    return edges
end


"""
    entity_cell(entity)

XXXX Return the cell of a Ferrite boundary entity (a `FacetIndex`, `EdgeIndex` or
`VertexIndex`), the first of the pair it holds.
"""
entity_cell(entity) = first(Tuple(entity))


# ---------------------------------------------------------------------------------------- #
# ------------------------------------- Values on a grid --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    EssentialValue(prescription, positions, written)

XXXX The value of an essential condition as Ferrite calls it, ``(X, t) ↦`` the values of the
components the condition applies, with ``X`` the reference position in the mesh's
coordinates (the position a natural load is given) and ``t`` the time.

The prescription is written for the components the condition was written with (`written`
of them); a later phase may have narrowed the condition to some of those, so `positions`
says where in the written value each applied component sits. Values on the global axes
mean the same under either sign convention, so no sign is applied here.

# Fields
- `prescription::P`: the [`AbstractPrescription`](@ref) of the condition.
- `positions::NTuple{N,Int}`: for each applied component, its position in the value.
- `written::Int`: the number of components the value is written for.
"""
struct EssentialValue{P<:AbstractPrescription,N} <: Function
    prescription::P
    positions::NTuple{N,Int}
    written::Int
end

function (value::EssentialValue{P,N})(X, t) where {P,N}
    # The prescription gives one entry per written component (a number for one).
    v = prescribed_value(value.prescription, X, t)
    if length(v) != value.written
        throw(
            ArgumentError(
                "an essential value written for $(value.written) component(s) gave " *
                    "$(length(v)) value(s) at X = $X, t = $t: $(repr(v))",
            ),
        )
    end

    # Only the components the condition still applies are handed to Ferrite.
    applied = ntuple(k -> Float64(entry(v, value.positions[k])), Val(N))
    return applied
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------- Conditions and their phases ---------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    NodeRow(condition, coefficients, weights)

XXXX One scalar constraint at a node, ``a \\cdot u = b``, with ``u`` the field's components
at the node and ``b = w \\cdot v`` the weighted entries of the condition's value ``v`` there
(before a `Hold()` or a `PrescribedRate` turns it into the value of the step, see
[`resolve_rows!`](@ref)).

# Fields
- `condition::Int`: the position of the condition in its phase.
- `coefficients::Vector{Float64}`: ``a``, one per component of the field.
- `weights::Vector{Float64}`: ``w``, one per entry of the value as it is written.
"""
struct NodeRow
    condition::Int
    coefficients::Vector{Float64}
    weights::Vector{Float64}
end


"""
    AffineNode(field, X, dofs, rows, dependent, pivots, redundant, inverse, entries, slots)

XXXX The constraints of every `Normal()` and `Tangential()` condition of a phase at one node,
solved together: the rows ``A u = b`` of every condition, and which components of ``u``
they make dependent (see [`solve_node`](@ref)).

The components are split into the dependent ones ``D`` (one per pivot row), the ones that
other conditions prescribe, and the free ones. The pivot rows give ``u_D = A_{DD}^{-1}
(b_p - A_{pR} u_R)``, with ``R`` every other component, which is one Ferrite
`AffineConstraint` per dependent component; the rest of the rows are redundant, and must
hold for the prescribed values (they are checked at every step).

# Fields
- `field::Symbol`: the field.
- `X::Vec{D,Float64}`: the reference position of the node.
- `dofs::Vector{Int}`: the global degree of freedom of each component at the node.
- `rows::Vector{NodeRow}`: every row at the node, in the order of the phase's conditions.
- `dependent::Vector{Int}`: the dependent components.
- `pivots::Vector{Int}`: the row that makes each dependent component dependent.
- `redundant::Vector{Int}`: the rows that are not pivots.
- `inverse::Matrix{Float64}`: ``A_{DD}^{-1}``.
- `slots::Vector{Int}`: the position of each dependent degree of freedom in the handler,
  filled once it is closed.
"""
struct AffineNode{D}
    field::Symbol
    X::Ferrite.Vec{D,Float64}
    dofs::Vector{Int}
    rows::Vector{NodeRow}
    dependent::Vector{Int}
    pivots::Vector{Int}
    redundant::Vector{Int}
    inverse::Matrix{Float64}
    slots::Vector{Int}
end


"""
    PeriodicGroup(field, components, offset, constrained, masters, offsets, slots)

XXXX The periodic pairs of a phase on one field and one set of components, imposed together
(see [`build_periodic!`](@ref)): each constrained degree of freedom follows its master,
``u_c = u_m + (\\bar{G} \\, (X_c - X_m))_k`` with ``k`` its component.

# Fields
- `field::Symbol`: the field.
- `components::Vector{Int}`: the components paired.
- `offset::Union{Nothing,MacroGradient}`: the offset of the pairs, shared by all of them.
- `constrained::Vector{Int}`: the constrained degree of freedom of each pair.
- `masters::Vector{Int}`: the master of each pair.
- `offsets::Vector{Tuple{Int,Vector{Float64}}}`: for each pair, the component of its
  degrees of freedom and ``X_c - X_m``.
- `slots::Vector{Int}`: the position of each constrained degree of freedom in the handler,
  filled once it is closed.
"""
struct PeriodicGroup
    field::Symbol
    components::Vector{Int}
    offset::Union{Nothing,MacroGradient}
    constrained::Vector{Int}
    masters::Vector{Int}
    offsets::Vector{Tuple{Int,Vector{Float64}}}
    slots::Vector{Int}
end


"""
    MovedPin(group, pair, master_slot)

XXXX A Cartesian condition that prescribes the constrained degree of freedom of a periodic
pair (a pinned point that the pairing makes follow another), moved onto the pair's
master: the master gets the pinned value less the pair's offset. When the master is
prescribed as well (`master_slot` is 0), the two must agree, which is checked instead.

# Fields
- `group::Int`, `pair::Int`: the periodic group and the pair in it.
- `master_slot::Int`: the position of the master's constraint in the handler, or 0.
"""
mutable struct MovedPin
    group::Int
    pair::Int
    master_slot::Int
end


"""
    ConditionConstraint(condition, field, components, dofs, reaction_dofs, probe, dirichlet,
                        rows)

XXXX One essential condition of a phase, resolved against the mesh.

A condition on Cartesian components is a Ferrite `Dirichlet`, and keeps a handler of its
own (`probe`) that evaluates its value at its degrees of freedom, so that two conditions
that share one can be compared. A `Normal()` or `Tangential()` condition is a set of rows
at nodes (see [`AffineNode`](@ref)).

# Fields
- `condition::AbstractEssentialCondition`: the condition, as it applies in the phase
  (possibly narrowed by
  the phase to some of the components it was written with).
- `field::Symbol`: the field whose degrees of freedom it constrains (after the template's
  translation).
- `components::Vector{Int}`: the indices of the field's components it constrains, among
  those the field has (one per axis it lies along, or one for a scalar). For a normal or
  tangential selection, the components its pivot rows make dependent.
- `dofs::Vector{Int}`: the global degrees of freedom it constrains, sorted: those of its
  `Dirichlet`, or those its pivot rows make dependent.
- `reaction_dofs::Vector{Int}`: the degrees of freedom whose residual makes up its
  reaction, sorted: `dofs` for Cartesian components, and every component of its nodes for a
  normal or tangential selection (the reaction there has a direction of its own).
- `probe::Union{Nothing,Ferrite.ConstraintHandler}`: the handler of its `Dirichlet` alone.
- `dirichlet::Union{Nothing,Ferrite.Dirichlet}`: its `Dirichlet`.
- `rows::Vector{Tuple{Int,Int}}`: for a normal or tangential selection, its rows, as the
  positions of the node in the phase and of the row at the node.
"""
struct ConditionConstraint
    condition::AbstractEssentialCondition
    field::Symbol
    components::Vector{Int}
    dofs::Vector{Int}
    reaction_dofs::Vector{Int}
    probe::Union{Nothing,Ferrite.ConstraintHandler}
    dirichlet::Union{Nothing,Ferrite.Dirichlet}
    rows::Vector{Tuple{Int,Int}}
end

is_cartesian(constraint::ConditionConstraint) = constraint.dirichlet !== nothing


"""
    PhaseConstraints(conditions, handler, nodes, periodic, pins, constrained_dofs_hash)

XXXX The essential conditions that apply in one or more phases, resolved against the mesh,
and the closed Ferrite `ConstraintHandler` that imposes them.

# Fields
- `conditions::Vector{ConditionConstraint}`: the conditions, in the order of the phase.
- `handler::Ferrite.ConstraintHandler`: the closed handler; its values are written by
  [`update_essential_values!`](@ref).
- `nodes::Vector{AffineNode}`: the nodes of the normal and tangential selections.
- `periodic::Vector{PeriodicGroup}`: the periodic pairs, grouped by field and components.
- `pins::Vector{MovedPin}`: the pins moved from a paired degree of freedom to its master.
- `constrained_dofs_hash::UInt`: a hash of the set of constrained degrees of freedom and
  of the coefficients of the affine constraints, which is what a [`FactorisationKey`](@ref)
  records (see [`constrained_dofs_hash`](@ref)).
"""
struct PhaseConstraints
    conditions::Vector{ConditionConstraint}
    handler::Ferrite.ConstraintHandler
    nodes::Vector{AffineNode}
    periodic::Vector{PeriodicGroup}
    pins::Vector{MovedPin}
    constrained_dofs_hash::UInt
end


"""
    ProblemConstraints(phases)

XXXX The constraints of every phase of a problem on a degree-of-freedom handler, built by
[`build_constraints`](@ref). Phases whose essential conditions are the same share one
[`PhaseConstraints`](@ref) object.

# Fields
- `phases::Vector{PhaseConstraints}`: the constraints of each phase, in schedule order.
"""
struct ProblemConstraints
    phases::Vector{PhaseConstraints}
end


"""
    phase_constraints(constraints, phase)

XXXX Return the [`PhaseConstraints`](@ref) of the phase at position `phase`.
"""
phase_constraints(constraints::ProblemConstraints, phase::Integer) =
    constraints.phases[phase]


"""
    constrained_dofs_hash(constraints)

XXXX Return the hash of the set of degrees of freedom that `constraints` (a
[`PhaseConstraints`](@ref)) constrains, and of the coefficients of its affine constraints.
Two phases that constrain the same degrees of freedom in the same way have the same hash,
so moving between them keeps a cached factorisation, whatever the values; freeing or
fixing a component changes it.
"""
constrained_dofs_hash(constraints::PhaseConstraints) = constraints.constrained_dofs_hash


"""
    essential_conditions(conditions)

XXXX Return the essential conditions among `conditions`, in order: every
[`EssentialBC`](@ref) and [`PeriodicBC`](@ref); rigid ties will join them.
"""
essential_conditions(conditions) = AbstractEssentialCondition[
    bc for bc in conditions if bc isa AbstractEssentialCondition
]


# ---------------------------------------------------------------------------------------- #
# ------------------------------------------ Building ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    build_constraints(problem, dofhandler)

XXXX Build the constraints of every phase of `problem` on `dofhandler` (built by
[`build_dofhandler`](@ref) for the same problem and grid): one
[`PhaseConstraints`](@ref) for each distinct list of essential conditions, shared by the
phases that have it.

The problem is assumed to have passed the formulation verification and the grid check,
which report undeclared fields, missing sets, malformed selections and values of the wrong
shape where the shape is known without the mesh. Every value that does not read the
solution is evaluated once, at ``t = 0``, so a function that gives a value of the wrong
length is reported here, with the position and time at which it did (and a function must
accept ``t = 0``), and so are conditions that give one degree of freedom different values
(see [`update_essential_values!`](@ref)).
"""
function build_constraints(problem::Problem, dofhandler::Ferrite.DofHandler)
    phases = PhaseConstraints[]
    built = Pair{Vector{AbstractEssentialCondition},PhaseConstraints}[]
    for conditions in resolved_phases(problem.schedule)
        essential = essential_conditions(conditions)

        # A phase whose essential conditions are those of an earlier one shares its
        # handler, so that inheriting them unchanged costs nothing.
        index = findfirst(pair -> isequal(first(pair), essential), built)
        if index === nothing
            constraints = build_phase_constraints(problem, dofhandler, essential)
            push!(built, essential => constraints)
        else
            constraints = last(built[index])
        end
        push!(phases, constraints)
    end
    return ProblemConstraints(phases)
end


"""
    build_phase_constraints(problem, dofhandler, conditions)

XXXX Build the [`PhaseConstraints`](@ref) of the essential `conditions` of one phase and
close its Ferrite `ConstraintHandler`.

Each condition is first planned against the mesh (see [`condition_plan`](@ref)): as a
Ferrite `Dirichlet`, or as the frames of the nodes of a normal or tangential selection.
The `Dirichlet`s are added first, then the periodic pairs (see
[`build_periodic!`](@ref)). The rows of every normal and tangential selection are
then gathered node by node, and each node is solved once for all of them (see
[`solve_node`](@ref)), never making a degree of freedom that a `Dirichlet` prescribes
dependent. Finally the values that do not read the solution are written at ``t = 0``,
which checks their shapes and that no two conditions disagree.
"""
function build_phase_constraints(
    problem::Problem,
    dofhandler::Ferrite.DofHandler,
    conditions::Vector{AbstractEssentialCondition},
)
    handler = Ferrite.ConstraintHandler(dofhandler)
    plans = Any[
        bc isa PeriodicBC ? nothing : condition_plan(problem, dofhandler, bc) for
        bc in conditions
    ]
    resolved = Vector{ConditionConstraint}(undef, length(conditions))

    # The conditions imposed by Ferrite's Dirichlet come first, in the phase's order.
    prescribed = Set{Int}()
    for (k, plan) in enumerate(plans)
        if plan isa Ferrite.Dirichlet
            Ferrite.add!(handler, plan)
            resolved[k] = cartesian_constraint(dofhandler, conditions[k], plan)
            union!(prescribed, resolved[k].dofs)
        end
    end

    # The periodic pairs then make one side of each pair follow the other; a pin on the
    # constrained side is moved onto its master (see `build_periodic!`).
    periodic, pins, paired = build_periodic!(handler, problem, dofhandler, conditions, resolved, prescribed)
    union!(prescribed, paired)

    # The rows of the normal and tangential selections, gathered node by node (a node is
    # known by the degree of freedom of its first component).
    grid = Ferrite.get_grid(dofhandler)
    D = Ferrite.getspatialdim(grid)
    gathered = Dict{Int,Int}()
    frames = NodeFrame{D}[]
    node_rows = Vector{NodeRow}[]
    for (k, plan) in enumerate(plans)
        plan isa NormalTangentialPlan || continue
        for frame in plan.frames
            slot = get!(gathered, first(frame.dofs)) do
                push!(frames, frame)
                push!(node_rows, NodeRow[])
                length(frames)
            end
            append!(node_rows[slot], selection_rows(plan, frame, k))
        end
    end

    # Each node is solved for all its rows at once.
    nodes = AffineNode[]
    for (frame, rows) in zip(frames, node_rows)
        if any(in(paired), frame.dofs)
            not_yet_implemented(
                "a Normal() or Tangential() condition on a point of a periodic boundary " *
                    "(field $(plans[first(rows).condition].field) at X = $(frame.X))",
            )
        end
        node = solve_node(plans[first(rows).condition].field, frame, rows, prescribed)
        for constraint in node_constraints(node)
            Ferrite.add!(handler, constraint)
        end
        push!(nodes, node)
    end
    for (k, plan) in enumerate(plans)
        if plan isa NormalTangentialPlan
            resolved[k] = selection_constraint(conditions[k], plan, nodes, k)
        end
    end
    Ferrite.close!(handler)

    # The position of every dependent degree of freedom in the closed handler.
    for node in nodes, dof in node.dofs[node.dependent]
        push!(node.slots, handler.dofmapping[dof])
    end
    for group in periodic, dof in group.constrained
        push!(group.slots, handler.dofmapping[dof])
    end
    for pin in pins
        if pin.master_slot == -1
            pin.master_slot = handler.dofmapping[periodic[pin.group].masters[pin.pair]]
        end
    end

    # The constrained set, and the coefficients of the affine constraints that condense
    # the tangent, are what a cached factorisation depends on; the values are not.
    hash_value = hash((handler.prescribed_dofs, handler.dofcoefficients))
    constraints = PhaseConstraints(resolved, handler, nodes, periodic, pins, hash_value)

    # The values that do not read the solution are checked now.
    update_essential_values!(constraints, 0.0, BuildValues())
    return constraints
end


"""
    condition_plan(problem, dofhandler, bc)

XXXX Return how the essential condition `bc` of `problem` is imposed on `dofhandler`: a
Ferrite `Dirichlet` for Cartesian components (see [`cartesian_dirichlet`](@ref)), or a
[`NormalTangentialPlan`](@ref) for a `Normal()` or `Tangential()` selection.

The condition is imposed on the field and trace it acts on after the template's
translation. Only the value trace is imposed so far; other traces need an interpolation
that carries them, and throw [`NotYetImplemented`](@ref).
"""
function condition_plan(problem::Problem, dofhandler::Ferrite.DofHandler, bc::EssentialBC)
    # Only the identity translation exists so far, so the value's layout (written for the
    # field the condition names) and the translated selection agree.
    if !(problem.template isa NoTemplate)
        not_yet_implemented("essential conditions under a formulation template")
    end
    target_name, trace, selection = translated_condition(problem, bc)
    field = field_by_name(problem, target_name)
    if field === nothing
        throw(ArgumentError("an essential condition targets undeclared field $target_name"))
    end

    # The interpolation must carry the trace as degrees of freedom: a strong imposition on
    # Cartesian components, or an affine one on normal and tangential selections.
    imposition = essential_imposition(field, trace, selection)
    if !(trace isa ValueTrace) || imposition isa WeakImposition
        not_yet_implemented("the strong imposition of the $trace of field $target_name")
    end
    if imposition isa AffineImposition
        return normal_tangential_plan(problem, dofhandler, bc, field, selection)
    end
    return cartesian_dirichlet(problem, dofhandler, bc, field, selection)
end


"""
    cartesian_dirichlet(problem, dofhandler, bc, field, selection)

XXXX Return the Ferrite `Dirichlet` that imposes the essential condition `bc` on the
Cartesian components `selection` of `field`: on the entities of its region, on the indices
of the components it applies, with an [`EssentialValue`](@ref) laid out on the components
the value was written for. A `Hold()` is evaluated as zero, and a `PrescribedRate` as its
rate; both are turned into the value of the step afterwards (see
[`resolve_cartesian!`](@ref)).
"""
function cartesian_dirichlet(
    problem::Problem,
    dofhandler::Ferrite.DofHandler,
    bc::EssentialBC,
    field::Field,
    selection::AbstractComponentSelection,
)
    # The components applied, and where each sits in the value as it was written.
    name = field_name(field)
    count = component_count(field, dimensional_reduction(problem))
    applied = essential_components(selection, count, name)
    written = essential_components(bc_value_components(bc), count, name)
    positions = value_positions(applied, written, name)
    value = EssentialValue(evaluated_prescription(bc_value(bc), length(written)), positions, length(written))

    # The region becomes the Ferrite set of its entities.
    entities = region_entities(Ferrite.get_grid(dofhandler), bc_region(bc))
    return Ferrite.Dirichlet(name, entities, value, applied)
end


"""
    evaluated_prescription(prescription, written)

XXXX Return the prescription that is evaluated at ``(X, t)`` for a condition whose value is
`prescription`, written for `written` entries: the prescription itself, the rate of a
[`PrescribedRate`](@ref), and zeros for a [`Hold`](@ref).
"""
evaluated_prescription(prescription::AbstractPrescription, ::Int) = prescription
evaluated_prescription(rate::PrescribedRate, ::Int) = rate.rate
evaluated_prescription(::Hold, written::Int) =
    Constant(written == 1 ? 0.0 : ntuple(_ -> 0.0, written))


"""
    value_positions(applied, written, field)

XXXX Return, as a tuple, the position of each component of `applied` among the components
`written` that a value of `field` is laid out on, throwing an `ArgumentError` when the value
does not hold one of them.
"""
function value_positions(applied::Vector{Int}, written::Vector{Int}, field::Symbol)
    positions = ntuple(k -> findfirst(==(applied[k]), written), length(applied))
    if any(isnothing, positions)
        throw(
            ArgumentError(
                "an essential condition on field $field applies components $applied, " *
                    "which its value (written for $written) does not hold",
            ),
        )
    end
    return ntuple(k -> something(positions[k]), length(applied))
end


"""
    essential_components(selection, count, field)

XXXX Return the indices of the components of `field` (which has `count`) that `selection`
selects, throwing an `ArgumentError` when it selects one the field does not have (a
component off the axes the field lies along, under a dimensional reduction).
"""
function essential_components(selection::AbstractComponentSelection, count::Int, field::Symbol)
    indices = selected_indices(selection, count)
    for k in indices
        if !(1 <= k <= count)
            throw(
                ArgumentError(
                    "an essential condition selects component $k of field $field, which " *
                        "has $count component(s)",
                ),
            )
        end
    end
    return collect(Int, indices)
end


"""
    cartesian_constraint(dofhandler, bc, dirichlet)

XXXX Return the [`ConditionConstraint`](@ref) of the essential condition `bc`, imposed by
`dirichlet`. Its degrees of freedom are found by closing a handler that holds `dirichlet`
alone (its probe), so that they are those Ferrite constrains, wherever on the entities they
sit; a degree of freedom shared with another condition belongs to both.
"""
function cartesian_constraint(
    dofhandler::Ferrite.DofHandler,
    bc::EssentialBC,
    dirichlet::Ferrite.Dirichlet,
)
    probe = Ferrite.ConstraintHandler(dofhandler)
    Ferrite.add!(probe, dirichlet)
    Ferrite.close!(probe)
    dofs = sort!(copy(probe.prescribed_dofs))
    return ConditionConstraint(
        bc,
        dirichlet.field_name,
        copy(dirichlet.components),
        dofs,
        dofs,
        probe,
        dirichlet,
        Tuple{Int,Int}[],
    )
end


"""
    cartesian_values(constraint, prescription, t)

XXXX Return the value `prescription` (written as the value of the Cartesian condition
`constraint` is) at the degrees of freedom of `constraint`, in the order of its `dofs`, at
the time `t`: what the `initial` value or rate of a `PrescribedRate` is there. A handler
holding a copy of the condition's `Dirichlet` with this value evaluates it.
"""
function cartesian_values(
    constraint::ConditionConstraint,
    prescription::AbstractPrescription,
    t::Real,
)
    dirichlet = something(constraint.dirichlet)
    layout = dirichlet.f::EssentialValue
    value = EssentialValue(
        evaluated_prescription(prescription, layout.written),
        layout.positions,
        layout.written,
    )
    handler = Ferrite.ConstraintHandler(constraint.probe.dh)
    Ferrite.add!(
        handler,
        Ferrite.Dirichlet(dirichlet.field_name, dirichlet.facets, value, dirichlet.components),
    )
    Ferrite.close!(handler)
    Ferrite.update!(handler, t)
    return Float64[handler.inhomogeneities[handler.dofmapping[dof]] for dof in constraint.dofs]
end


# ---------------------------------------------------------------------------------------- #
# ---------------------------- Normal and tangential selections -------------------------- #
# ---------------------------------------------------------------------------------------- #

#=
YYYY
A `Normal()` selection prescribes ``u \cdot ν`` with ``ν = s N`` the user's normal (the
outward reference normal ``N`` times the normal sign ``s`` of the sign convention), so that
``u \cdot N = s \, v`` for a value ``v``. A `Tangential()` selection prescribes what is left
of ``u`` once its normal part is taken away, ``(I - N \otimes N) u = (I - N \otimes N) τ``
for a value ``τ`` on the field's components (on the global axes, so the same under either
convention), as one row ``t_i \cdot u = t_i \cdot τ`` for each tangent ``t_i`` of an
orthonormal basis of the tangent plane. On a flat face both are exact for any deformation,
since a rigid plane's normal does not change.

Each node has a normal of its own: the normals of the set's facets that meet there,
evaluated at the node and weighted by the facets' area elements, then normalised. On a flat
set this is the normal of the set; on a curved one it is the usual averaged nodal normal,
and the constraint holds at the nodes only. A set with a kink (a set wrapped around a
corner) has no sensible average there, and the grid check reports it
(`essential_normal_set_issues`), asking for one condition per face; conditions that meet at
a node are solved together.

Every row at a node, from every condition of the phase, is solved at once. Rows are taken
in the phase's order; each eliminates one component, the free one with the largest
coefficient once the earlier pivots have been eliminated from it, and a row with nothing
left to eliminate is redundant. A component that a `Dirichlet` prescribes is never made
dependent, but may be read. The dependent components then follow as

```math
u_D = A_{DD}^{-1} \left( b_p - A_{pR} \, u_R \right) ,
```

with ``p`` the pivot rows and ``R`` every other component, one `AffineConstraint` per
dependent component. Their coefficients depend on the geometry alone, so they are fixed when
the handler is closed; their inhomogeneities ``A_{DD}^{-1} b_p`` are written at every step,
so values may change in time. A redundant row must hold for the values the other conditions
prescribe; it is checked at every step, and a row that does not hold is a conflict between
conditions.
=#


"""
    NodeFrame(X, dofs, n)

XXXX A point of a facet set that carries degrees of freedom of a field, with its normal: its
reference position in the mesh's coordinates, the global degree of freedom of each of the
field's components there, and the outward reference normal at the node on the field's
components (component `c` along the axis that component `c` of the field lies along).

# Fields
- `X::Vec{D,Float64}`: the reference position.
- `dofs::Vector{Int}`: the degree of freedom of each component, in the field's order.
- `n::Vector{Float64}`: the normal, on the field's components.
"""
struct NodeFrame{D}
    X::Ferrite.Vec{D,Float64}
    dofs::Vector{Int}
    n::Vector{Float64}
end


"""
    NormalTangentialPlan(condition, field, selection, s, frames)

XXXX A `Normal()` or `Tangential()` essential condition on a facet set, planned as rows at
the nodes of the set (see [`selection_rows`](@ref)).

# Fields
- `condition::EssentialBC`: the condition.
- `field::Symbol`: the field it constrains.
- `selection::Union{Normal,Tangential}`: the selection.
- `s::Int`: the normal sign of the problem's sign convention.
- `frames::Vector{NodeFrame{D}}`: the nodes of the set that carry the field.
"""
struct NormalTangentialPlan{D}
    condition::EssentialBC
    field::Symbol
    selection::Union{Normal,Tangential}
    s::Int
    frames::Vector{NodeFrame{D}}
end


"""
    normal_tangential_plan(problem, dofhandler, bc, field, selection)

XXXX Plan the essential condition `bc` on the `Normal()` or `Tangential()` selection
`selection` of the vector field `field`, on the nodes of its facet set, each with its
normal (see [`facet_node_frames`](@ref)).
"""
function normal_tangential_plan(
    problem::Problem,
    dofhandler::Ferrite.DofHandler,
    bc::EssentialBC,
    field::Field,
    selection::Union{Normal,Tangential},
)
    # The selections contract a vector field with the normal of a facet set.
    region = bc_region(bc)
    name = field_name(field)
    label = "a $(nameof(typeof(selection)))() selection of field $name"
    if !(field_shape(field) isa VectorField)
        not_yet_implemented("essential $label, which is not a vector field")
    end
    if !(region isa FacetSet)
        throw(ArgumentError("$label needs a facet set, not $(region_label(region))"))
    end
    grid = Ferrite.get_grid(dofhandler)
    reduction = dimensional_reduction(problem)
    axes = field_axes(field, reduction)
    frames = facet_node_frames(dofhandler, name, region_entities(grid, region), reduction, axes)

    # The normal must lie along the field's axes, or the selection would constrain a part
    # of the motion the field does not carry.
    for frame in frames
        length_n = sqrt(sum(abs2, frame.n))
        if abs(length_n - 1.0) > FRAME_TOLERANCE
            not_yet_implemented(
                "$label on $(region_label(region)), whose normal at X = $(frame.X) leaves " *
                    "the axes $axes the field lies along",
            )
        end
    end
    if selection isa Tangential && length(axes) < 2
        throw(ArgumentError("$label has no tangential component, since it has one axis"))
    end
    s = normal_sign(sign_convention(problem))
    return NormalTangentialPlan(bc, name, selection, s, frames)
end


"""
    facet_node_frames(dofhandler, field, facets, reduction, axes)

XXXX Return the points of the facets `facets` that carry degrees of freedom of `field`,
once each, as [`NodeFrame`](@ref)s. These are the points where Ferrite's `Dirichlet` would
place its values (the interpolation's `dirichlet_facetdof_indices`), at the reference
positions the cell's geometry maps them to, with the degree of freedom of each component
laid out as Ferrite lays out a vectorised interpolation, and with the normal at the node:
the sum of the area-weighted normals of the facets that meet there (Ferrite's
`weighted_normal` at the node), lifted by `reduction`, taken on the field's `axes` and
normalised. Only the cells that carry the field are visited, so a field defined on part of
the body has the points of its domain.
"""
function facet_node_frames(
    dofhandler::Ferrite.DofHandler,
    field::Symbol,
    facets,
    reduction::AbstractDimensionalReduction,
    axes::Tuple,
)
    grid = Ferrite.get_grid(dofhandler)
    D = Ferrite.getspatialdim(grid)
    positions = Ferrite.Vec{D,Float64}[]
    node_dofs = Vector{Int}[]
    sums = Ferrite.Vec{3,Float64}[]
    seen = Dict{Int,Int}()
    for subhandler in dofhandler.subdofhandlers
        if !(field in subhandler.field_names)
            continue
        end

        # The field's interpolation on this subdomain, as a scalar one per component.
        interpolation = Ferrite.getfieldinterpolation(subhandler, field)
        count = Ferrite.n_components(interpolation)
        scalar = interpolation isa Ferrite.VectorizedInterpolation ?
            interpolation.ip : interpolation
        offset = first(Ferrite.dof_range(subhandler, field)) - 1
        ξ = Ferrite.reference_coordinates(scalar)
        facet_dofs = Ferrite.dirichlet_facetdof_indices(scalar)

        for (cell_index, local_facet) in facets
            if !(cell_index in subhandler.cellset)
                continue
            end
            cell = Ferrite.getcells(grid, cell_index)
            geometry = Ferrite.geometric_interpolation(typeof(cell))
            shape = Ferrite.getrefshape(cell)
            coordinates = Ferrite.getcoordinates(grid, cell_index)
            cell_dofs = Ferrite.celldofs(dofhandler, cell_index)

            # Each scalar degree of freedom on the facet is a point with one degree of
            # freedom per component, and a normal from every facet that reaches it.
            for local_dof in facet_dofs[local_facet]
                dofs = Int[cell_dofs[(local_dof - 1) * count + c + offset] for c in 1:count]
                J = sum(
                    Ferrite.otimes(
                        coordinates[g],
                        Ferrite.reference_shape_gradient(geometry, ξ[local_dof], g),
                    ) for g in eachindex(coordinates)
                )
                weighted = something(
                    lift_normal(reduction, Ferrite.weighted_normal(J, shape, local_facet)),
                )
                slot = get(seen, first(dofs), 0)
                if slot == 0
                    X = sum(
                        Ferrite.reference_shape_value(geometry, ξ[local_dof], g) *
                        coordinates[g] for g in eachindex(coordinates)
                    )
                    push!(positions, X)
                    push!(node_dofs, dofs)
                    push!(sums, weighted)
                    seen[first(dofs)] = length(positions)
                else
                    sums[slot] += weighted
                end
            end
        end
    end

    # The normal of each node is the direction of its sum, on the field's axes.
    frames = NodeFrame{D}[]
    for (X, dofs, total) in zip(positions, node_dofs, sums)
        N = total / norm(total)
        push!(frames, NodeFrame{D}(X, dofs, Float64[N[axis] for axis in axes]))
    end
    return frames
end


"""
    tangent_basis(n)

XXXX Return an orthonormal basis of the plane normal to the unit vector `n` (of two or
three components): ``(-n_2, n_1)`` in two dimensions, and in three the projection of the
axis along which `n` is smallest, then the cross product of `n` with it.
"""
function tangent_basis(n::Vector{Float64})
    if length(n) == 2
        return [[-n[2], n[1]]]
    end
    e = zeros(3)
    e[argmin(abs.(n))] = 1.0
    t_1 = e - (e' * n) * n
    t_1 ./= norm(t_1)
    t_2 = [
        n[2] * t_1[3] - n[3] * t_1[2],
        n[3] * t_1[1] - n[1] * t_1[3],
        n[1] * t_1[2] - n[2] * t_1[1],
    ]
    return [t_1, t_2]
end


"""
    selection_rows(plan, frame, k)

XXXX Return the rows of the normal or tangential selection `plan` (the condition at position
`k` of its phase) at the node `frame`: ``n \\cdot u = s v`` for `Normal()`, and ``t_i \\cdot
u = t_i \\cdot τ`` for each tangent of `Tangential()` (see [`tangent_basis`](@ref)).
"""
selection_rows(plan::NormalTangentialPlan, frame::NodeFrame, k::Int) =
    selection_rows(plan.selection, plan, frame, k)

selection_rows(::Normal, plan::NormalTangentialPlan, frame::NodeFrame, k::Int) =
    [NodeRow(k, copy(frame.n), [Float64(plan.s)])]

selection_rows(::Tangential, ::NormalTangentialPlan, frame::NodeFrame, k::Int) =
    [NodeRow(k, t, copy(t)) for t in tangent_basis(frame.n)]


"""
    PIVOT_TOLERANCE

XXXX The size, relative to the row it is taken from, below which what is left of a row at a
node once the earlier pivots are eliminated counts as nothing: the row is then redundant.
"""
const PIVOT_TOLERANCE = 1.0e-8


"""
    solve_node(field, frame, rows, prescribed)

XXXX Solve the `rows` at the node `frame` of `field` for the components they make dependent,
never one whose degree of freedom is in `prescribed`, and return the
[`AffineNode`](@ref). Rows are taken in order; each is reduced by the earlier pivots, and
its pivot is the free component with the largest coefficient left. A row with nothing left
is redundant.
"""
function solve_node(field::Symbol, frame::NodeFrame, rows::Vector{NodeRow}, prescribed::Set{Int})
    count = length(frame.dofs)
    A = reduce(vcat, [row.coefficients' for row in rows])
    free = [c for c in 1:count if !(frame.dofs[c] in prescribed)]

    # Gaussian elimination by rows, with the pivot chosen among the free components.
    reduced = Vector{Float64}[]
    dependent = Int[]
    pivots = Int[]
    redundant = Int[]
    for r in eachindex(rows)
        v = copy(A[r, :])
        for (q, c) in zip(eachindex(pivots), dependent)
            v .-= (v[c] / reduced[q][c]) .* reduced[q]
        end
        candidates = [c for c in free if !(c in dependent)]
        scale = maximum(abs, A[r, :])
        if isempty(candidates) || maximum(c -> abs(v[c]), candidates) <= PIVOT_TOLERANCE * scale
            push!(redundant, r)
            continue
        end
        c = candidates[argmax([abs(v[c]) for c in candidates])]
        push!(reduced, v)
        push!(dependent, c)
        push!(pivots, r)
    end
    inverse = isempty(pivots) ? zeros(0, 0) : inv(A[pivots, dependent])
    return AffineNode(
        field,
        frame.X,
        frame.dofs,
        rows,
        dependent,
        pivots,
        redundant,
        inverse,
        Int[],
    )
end


"""
    node_constraints(node)

XXXX Return the Ferrite `AffineConstraint`s of the [`AffineNode`](@ref) `node`, one per
dependent component, ``u_{D_i} = -\\sum_{c ∉ D} (A_{DD}^{-1} A_{pc})_i \\, u_c`` with a zero
inhomogeneity, which is written at every step.
"""
function node_constraints(node::AffineNode)
    constraints = Ferrite.AffineConstraint{Float64,Int}[]
    others = [c for c in eachindex(node.dofs) if !(c in node.dependent)]
    A = reduce(vcat, [row.coefficients' for row in node.rows])
    for (i, d) in enumerate(node.dependent)
        entries = Pair{Int,Float64}[]
        for c in others
            coefficient = -sum(node.inverse[i, j] * A[p, c] for (j, p) in enumerate(node.pivots))
            if abs(coefficient) > PIVOT_TOLERANCE
                push!(entries, node.dofs[c] => coefficient)
            end
        end
        push!(constraints, Ferrite.AffineConstraint(node.dofs[d], entries, 0.0))
    end
    return constraints
end


"""
    selection_constraint(bc, plan, nodes, k)

XXXX Return the [`ConditionConstraint`](@ref) of the normal or tangential selection `bc`
(the condition at position `k` of its phase), planned as `plan`, once its rows have been
solved at `nodes`: the components and degrees of freedom its pivot rows make dependent, and
every degree of freedom of its nodes for its reaction.
"""
function selection_constraint(
    bc::EssentialBC,
    plan::NormalTangentialPlan,
    nodes::Vector{AffineNode},
    k::Int,
)
    rows = Tuple{Int,Int}[]
    components = Set{Int}()
    dofs = Int[]
    reaction_dofs = Int[]
    for (i, node) in enumerate(nodes)
        mine = [r for r in eachindex(node.rows) if node.rows[r].condition == k]
        isempty(mine) && continue
        append!(rows, [(i, r) for r in mine])
        append!(reaction_dofs, node.dofs)
        for (q, p) in enumerate(node.pivots)
            if p in mine
                push!(components, node.dependent[q])
                push!(dofs, node.dofs[node.dependent[q]])
            end
        end
    end
    return ConditionConstraint(
        bc,
        plan.field,
        sort!(collect(components)),
        sort!(dofs),
        sort!(unique!(reaction_dofs)),
        nothing,
        nothing,
        rows,
    )
end


"""
    condition_row_values(constraints, k, x)

XXXX Return ``a \\cdot x`` for every row of the normal or tangential condition at position
`k` of `constraints`, with ``x`` read from the global vector `x` at the row's node: what a
`Hold()` holds, from the committed solution.
"""
function condition_row_values(constraints::PhaseConstraints, k::Int, x::AbstractVector)
    values = Float64[]
    for (i, r) in constraints.conditions[k].rows
        node = constraints.nodes[i]
        push!(values, sum(node.rows[r].coefficients .* x[node.dofs]))
    end
    return values
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------------ Periodic pairs ------------------------------ #
# ---------------------------------------------------------------------------------------- #

#=
YYYY
A periodic condition makes the value of its field on one facet set follow the value at
the matching points of another, ``u_c = u_m + (\bar{G} (X_c - X_m))_k``. Ferrite's
`PeriodicDirichlet` finds the pairs of degrees of freedom, and untangles the chains that
arise where pairs meet (the corners of a box, whose four nodes all follow one), provided
every pair of a field is handed to it at once; so the periodic conditions of a phase are
grouped by field and components, and each group is one `PeriodicDirichlet`, added to a
scratch handler only to read its pairs off. The pairs are then added to the phase's
handler as affine constraints whose inhomogeneities (the offsets) are written at every
step, as the values of the normal and tangential selections are.

Ferrite constrains the side of a pair it calls the mirror to the other. A Cartesian
condition on a constrained point (the usual pin of a corner, which removes a rigid
translation) would be overridden by the pairing, so it is moved onto the master instead:
the master gets the pinned value less the offset, and the pinned point follows.
=#


"""
    build_periodic!(handler, problem, dofhandler, conditions, resolved, prescribed)

XXXX Add the periodic pairs of the essential `conditions` of a phase to `handler`, grouped by
field and components (one Ferrite `PeriodicDirichlet` per group), record a
[`ConditionConstraint`](@ref) for each periodic condition in `resolved`, and move the
Cartesian conditions on constrained points (those in `prescribed`) onto their masters.
Return the [`PeriodicGroup`](@ref)s, the [`MovedPin`](@ref)s and the set of degrees of
freedom that the pairs constrain or read.

The pairs of one group must share their offset (one macroscopic gradient per field), and
two groups may not share a degree of freedom (a field paired on different components on
different sets would need their pairs untangled together), which throws.
"""
function build_periodic!(
    handler::Ferrite.ConstraintHandler,
    problem::Problem,
    dofhandler::Ferrite.DofHandler,
    conditions::Vector{AbstractEssentialCondition},
    resolved::Vector{ConditionConstraint},
    prescribed::Set{Int},
)
    groups = PeriodicGroup[]
    pins = MovedPin[]
    paired = Set{Int}()
    grid = Ferrite.get_grid(dofhandler)
    reduction = dimensional_reduction(problem)

    # The periodic conditions, grouped by field and components.
    group_keys = Tuple{Symbol,Vector{Int}}[]
    members = Vector{Int}[]
    for (k, bc) in enumerate(conditions)
        bc isa PeriodicBC || continue
        if !(problem.template isa NoTemplate)
            not_yet_implemented("periodic conditions under a formulation template")
        end
        name, _, selection = translated_condition(problem, bc)
        field = something(field_by_name(problem, name))
        if field_domain(field) !== nothing
            not_yet_implemented(
                "periodic conditions on field $name, which is defined on part of the body",
            )
        end
        components = essential_components(selection, component_count(field, reduction), name)
        index = findfirst(==((name, components)), group_keys)
        if index === nothing
            push!(group_keys, (name, components))
            push!(members, [k])
        else
            push!(members[index], k)
        end
    end

    for ((name, components), positions) in zip(group_keys, members)
        offsets = unique([conditions[k].offset for k in positions])
        if length(offsets) > 1
            throw(
                ArgumentError(
                    "the periodic conditions on components $components of field $name " *
                        "have different offsets; the pairs of one field share one " *
                        "macroscopic gradient, so give them the same MacroGradient (two " *
                        "functions written separately are never the same)",
                ),
            )
        end

        # Every pair of the group is handed to Ferrite at once, which untangles chains.
        facet_map = Ferrite.PeriodicFacetPair[]
        facets = Ferrite.OrderedSet{Ferrite.FacetIndex}()
        for k in positions
            bc = conditions[k]
            mirror = Ferrite.getfacetset(grid, String(bc.mirror.name))
            image = Ferrite.getfacetset(grid, String(bc.image.name))
            Ferrite.collect_periodic_facets!(facet_map, grid, mirror, image, bc.transform)
            union!(facets, mirror, image)
        end
        scratch = Ferrite.ConstraintHandler(dofhandler)
        Ferrite.add!(scratch, Ferrite.PeriodicDirichlet(name, facet_map, nothing, copy(components)))
        Ferrite.close!(scratch)

        # Each pair, with the component of its degrees of freedom and X_c - X_m.
        located = facet_dof_positions(dofhandler, name, facets)
        constrained = Int[]
        masters = Int[]
        pair_offsets = Tuple{Int,Vector{Float64}}[]
        for (i, c) in enumerate(scratch.prescribed_dofs)
            m, _ = only(something(scratch.dofcoefficients[i]))
            if c in paired || m in paired
                not_yet_implemented(
                    "periodic conditions on field $name that pair different components " *
                        "on sets that meet",
                )
            end
            X_c, component = located[c]
            X_m, _ = located[m]
            push!(constrained, c)
            push!(masters, m)
            push!(pair_offsets, (component, collect(Float64, X_c - X_m)))
        end
        group = PeriodicGroup(name, components, only(offsets), constrained, masters, pair_offsets, Int[])
        push!(groups, group)

        # The pairs become affine constraints; a pin on a constrained point moves.
        for (p, (c, m)) in enumerate(zip(constrained, masters))
            Ferrite.add!(handler, Ferrite.AffineConstraint(c, [m => 1.0], 0.0))
            if c in prescribed
                push!(pins, MovedPin(length(groups), p, m in prescribed ? 0 : -1))
            end
        end
        union!(paired, constrained, masters)

        # Each condition constrains the pairs whose constrained point lies on its sets.
        for k in positions
            bc = conditions[k]
            own = Ferrite.OrderedSet{Ferrite.FacetIndex}()
            union!(
                own,
                Ferrite.getfacetset(grid, String(bc.mirror.name)),
                Ferrite.getfacetset(grid, String(bc.image.name)),
            )
            on_sets = keys(facet_dof_positions(dofhandler, name, own))
            dofs = sort!([c for c in constrained if c in on_sets])
            resolved[k] = ConditionConstraint(
                bc,
                name,
                components,
                dofs,
                dofs,
                nothing,
                nothing,
                Tuple{Int,Int}[],
            )
        end
    end

    # A master that a moved pin fixes gets a constraint of its own, once.
    given = Set{Int}()
    for pin in pins
        m = groups[pin.group].masters[pin.pair]
        if pin.master_slot == -1 && !(m in given)
            Ferrite.add!(handler, Ferrite.AffineConstraint(m, Pair{Int,Float64}[], 0.0))
            push!(given, m)
        end
    end
    return groups, pins, paired
end


"""
    facet_dof_positions(dofhandler, field, facets)

XXXX Return a dictionary from each degree of freedom of `field` on the facets `facets` to its
reference position and the component it belongs to, as Ferrite lays out a vectorised
interpolation.
"""
function facet_dof_positions(dofhandler::Ferrite.DofHandler, field::Symbol, facets)
    grid = Ferrite.get_grid(dofhandler)
    D = Ferrite.getspatialdim(grid)
    located = Dict{Int,Tuple{Ferrite.Vec{D,Float64},Int}}()
    for subhandler in dofhandler.subdofhandlers
        field in subhandler.field_names || continue
        interpolation = Ferrite.getfieldinterpolation(subhandler, field)
        count = Ferrite.n_components(interpolation)
        scalar = interpolation isa Ferrite.VectorizedInterpolation ?
            interpolation.ip : interpolation
        offset = first(Ferrite.dof_range(subhandler, field)) - 1
        ξ = Ferrite.reference_coordinates(scalar)
        facet_dofs = Ferrite.dirichlet_facetdof_indices(scalar)
        for (cell_index, local_facet) in facets
            cell_index in subhandler.cellset || continue
            cell = Ferrite.getcells(grid, cell_index)
            geometry = Ferrite.geometric_interpolation(typeof(cell))
            coordinates = Ferrite.getcoordinates(grid, cell_index)
            cell_dofs = Ferrite.celldofs(dofhandler, cell_index)
            for local_dof in facet_dofs[local_facet]
                X = sum(
                    Ferrite.reference_shape_value(geometry, ξ[local_dof], g) *
                    coordinates[g] for g in eachindex(coordinates)
                )
                for c in 1:count
                    located[cell_dofs[(local_dof - 1) * count + c + offset]] = (X, c)
                end
            end
        end
    end
    return located
end


"""
    periodic_gradient(group, t)

XXXX Return the macroscopic gradient of the periodic `group` at the time `t`, a matrix with
a row per component of the field and a column per coordinate of the mesh, or `nothing`
when the group has no offset.
"""
function periodic_gradient(group::PeriodicGroup, t::Real)
    group.offset === nothing && return nothing
    D = isempty(group.offsets) ? 0 : length(last(first(group.offsets)))
    G = prescribed_value(group.offset.value, Ferrite.Vec{D}(ntuple(_ -> 0.0, D)), t)
    rows = maximum(first, group.offsets; init=0)
    if !(G isa AbstractMatrix) || size(G, 2) != D || size(G, 1) < rows
        throw(
            ArgumentError(
                "the offset of a periodic condition on field $(group.field) is a matrix " *
                    "with a row per component of the field and $D columns, one per " *
                    "coordinate of the mesh; got $(repr(G)) at t = $t",
            ),
        )
    end
    return G
end


"""
    pair_offset(group, G, p)

XXXX Return the offset of the pair `p` of the periodic `group` under the gradient `G`
(``(\\bar{G} (X_c - X_m))_k``), or zero without one.
"""
function pair_offset(group::PeriodicGroup, G, p::Int)
    G === nothing && return 0.0
    component, ΔX = group.offsets[p]
    return sum(G[component, j] * ΔX[j] for j in eachindex(ΔX))
end


"""
    write_periodic_values!(constraints, written, t)

XXXX Write the offsets of the periodic pairs of `constraints` at the time `t` into its
handler, and the values of the masters that moved pins fix (the pinned value, from
`written`, less the pair's offset), checking that a master fixed twice is fixed alike.
"""
function write_periodic_values!(
    constraints::PhaseConstraints,
    written::Dict{Int,Tuple{Float64,Int}},
    t::Real,
)
    handler = constraints.handler
    gradients = [periodic_gradient(group, t) for group in constraints.periodic]
    for (group, G) in zip(constraints.periodic, gradients), p in eachindex(group.slots)
        handler.affine_inhomogeneities[group.slots[p]] = pair_offset(group, G, p)
    end

    fixed = Dict{Int,Float64}()
    for pin in constraints.pins
        group = constraints.periodic[pin.group]
        c = group.constrained[pin.pair]
        m = group.masters[pin.pair]
        haskey(written, c) || continue
        value = first(written[c]) - pair_offset(group, gradients[pin.group], pin.pair)
        previous = pin.master_slot == 0 ? (haskey(written, m) ? first(written[m]) : nothing) :
            get(fixed, m, nothing)
        if previous !== nothing
            if !isapprox(previous, value; rtol=1.0e-10, atol=1.0e-14)
                throw(
                    ArgumentError(
                        "the points of field $(group.field) that a periodic condition " *
                            "pairs are fixed to $(first(written[c])) and $previous at " *
                            "t = $t, which the pairing (offset included) does not allow",
                    ),
                )
            end
        elseif pin.master_slot > 0
            handler.affine_inhomogeneities[pin.master_slot] = value
            fixed[m] = value
        end
    end
    return nothing
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------------ Runtime ------------------------------------- #
# ---------------------------------------------------------------------------------------- #

#=
YYYY
The values of a phase are written into its handler by Hamersley rather than by
`Ferrite.update!`, since some of them are not functions of ``(X, t)``: a `Hold()` is read
from the committed solution, a `PrescribedRate` is integrated with the history of its
field, and the inhomogeneities of the affine constraints of normal and tangential
selections change with their values. At every update:

1. each Cartesian condition evaluates its value at its degrees of freedom (through its own
   probe handler, so that Ferrite places the values on facets, edges and vertices), a
   resolver turns it into the value of the step, and it is written into the handler; a
   degree of freedom that two conditions give different values is an error;
2. each node of the normal and tangential selections evaluates its rows, the resolver turns
   them into values of the step, and the inhomogeneities of its affine constraints are
   written; a redundant row that the prescribed values do not satisfy is an error;
3. the effective inhomogeneities of the affine constraints are formed, as `Ferrite.update!`
   forms them, from those inhomogeneities and the prescribed values of the degrees of
   freedom they read.

This relies on the fields of Ferrite's `ConstraintHandler` (`inhomogeneities`,
`affine_inhomogeneities`, `dofcoefficients` and `dofmapping`), as of Ferrite 1.7.

A resolver says how a value that reads the solution becomes the value of a step. The plain
one (`PlainValues`) refuses them; the one used while building (`BuildValues`) skips them;
the state layer has the one that a step uses, with the step, the history and the held
values (`StepValues`).
=#


"""
    AbstractValueResolver

XXXX Supertype of the ways the values of the essential conditions of a phase that read the
solution (a `Hold()`, a `PrescribedRate`) become the values of a step. A resolver has
methods of [`resolves`](@ref), [`resolve_cartesian!`](@ref) and [`resolve_rows!`](@ref).
"""
abstract type AbstractValueResolver end


"""
    PlainValues()

XXXX The resolver for phases whose values are all functions of ``(X, t)``; it refuses a
`Hold()` or a `PrescribedRate`, which need the step's history.
"""
struct PlainValues <: AbstractValueResolver end


"""
    BuildValues()

XXXX The resolver used while the constraints are built: values that read the solution are
skipped, and the rest are checked at ``t = 0``.
"""
struct BuildValues <: AbstractValueResolver end


"""
    resolves(resolver, constraints, k)

XXXX Return `true` when `resolver` gives a value to the condition at position `k` of
`constraints` (a [`PhaseConstraints`](@ref)); a condition it does not resolve is neither
written nor compared.
"""
resolves(::AbstractValueResolver, ::PhaseConstraints, ::Int) = true
resolves(::BuildValues, constraints::PhaseConstraints, k::Int) =
    !reads_solution(bc_value(constraints.conditions[k].condition))

function resolves(::PlainValues, constraints::PhaseConstraints, k::Int)
    condition = constraints.conditions[k].condition
    if reads_solution(bc_value(condition))
        throw(
            ArgumentError(
                "the essential condition on field $(bc_field(condition)) on " *
                    "$(region_label(bc_region(condition))) has a " *
                    "$(nameof(typeof(bc_value(condition)))) value, which needs the history " *
                    "of the step to be resolved",
            ),
        )
    end
    return true
end


"""
    resolve_cartesian!(resolver, constraints, k, values)

XXXX Turn the evaluated `values` of the Cartesian condition at position `k` of
`constraints`, at its degrees of freedom (in the order of its `dofs`), into the values of
the step. A value that does not read the solution is the value of the step.
"""
resolve_cartesian!(::AbstractValueResolver, ::PhaseConstraints, ::Int, values) = values


"""
    resolve_rows!(resolver, constraints, k, values)

XXXX Turn the evaluated right-hand sides `values` of the rows of the normal or tangential
condition at position `k` of `constraints` (in the order of its `rows`) into those of the
step.
"""
resolve_rows!(::AbstractValueResolver, ::PhaseConstraints, ::Int, values) = values


"""
    update_essential_values!(constraints, t, resolver = PlainValues())

XXXX Write the values of every essential condition of `constraints` (a
[`PhaseConstraints`](@ref)) at the time `t` into its handler, with the values that read the
solution resolved by `resolver` (see the comment at the head of this section). This is
done at the start of every step, at ``t_{n+1}``, before the values are applied to the
iterate.

Throws an `ArgumentError` when two conditions give one degree of freedom different values
(where two constrained regions meet), naming both: exclude the shared points from one of
the regions.
"""
function update_essential_values!(
    constraints::PhaseConstraints,
    t::Real,
    resolver::AbstractValueResolver=PlainValues(),
)
    handler = constraints.handler
    written = Dict{Int,Tuple{Float64,Int}}()

    # Cartesian conditions, in the phase's order.
    for (k, constraint) in enumerate(constraints.conditions)
        if !is_cartesian(constraint) || !resolves(resolver, constraints, k)
            continue
        end
        probe = something(constraint.probe)
        Ferrite.update!(probe, t)
        values = Float64[probe.inhomogeneities[probe.dofmapping[dof]] for dof in constraint.dofs]
        resolve_cartesian!(resolver, constraints, k, values)
        for (dof, value) in zip(constraint.dofs, values)
            if haskey(written, dof)
                previous, other = written[dof]
                if !isapprox(previous, value; rtol=1.0e-10, atol=1.0e-14)
                    conflicting_values(constraints, other, k, previous, value, t)
                end
            end
            written[dof] = (value, k)
            handler.inhomogeneities[handler.dofmapping[dof]] = value
        end
    end

    # The offsets of the periodic pairs, and the masters that moved pins fix.
    write_periodic_values!(constraints, written, t)

    # The rows of the normal and tangential selections, node by node.
    right_sides = [zeros(length(node.rows)) for node in constraints.nodes]
    skipped = falses(length(constraints.nodes))
    for (k, constraint) in enumerate(constraints.conditions)
        (isempty(constraint.rows) || constraint.condition isa PeriodicBC) && continue
        if !resolves(resolver, constraints, k)
            for (i, _) in constraint.rows
                skipped[i] = true
            end
            continue
        end
        prescription = evaluated_prescription(bc_value(constraint.condition), 1)
        values = Float64[]
        for (i, r) in constraint.rows
            node = constraints.nodes[i]
            push!(values, row_value(prescription, node.rows[r], node.X, t))
        end
        resolve_rows!(resolver, constraints, k, values)
        for ((i, r), value) in zip(constraint.rows, values)
            right_sides[i][r] = value
        end
    end
    for (i, node) in enumerate(constraints.nodes)
        write_node_values!(handler, node, right_sides[i], written, skipped[i], t)
    end

    # The effective inhomogeneities of the affine constraints, as Ferrite forms them.
    effective_inhomogeneities!(handler)
    return constraints
end


"""
    row_value(prescription, row, X, t)

XXXX Return the right-hand side ``w \\cdot v`` of `row` at the node `X` and the time `t`,
with ``v`` the value of `prescription` there (zero for a `Hold()`, whose value is resolved
afterwards).
"""
function row_value(prescription::AbstractPrescription, row::NodeRow, X, t)
    if prescription isa Constant && all(iszero, prescription.value)
        return 0.0
    end
    v = prescribed_value(prescription, X, t)
    if length(v) != length(row.weights)
        throw(
            ArgumentError(
                "the value of a Normal() or Tangential() selection is written for " *
                    "$(length(row.weights)) component(s), but gave $(length(v)) value(s) " *
                    "at X = $X, t = $t: $(repr(v))",
            ),
        )
    end
    return sum(row.weights[c] * Float64(entry(v, c)) for c in eachindex(row.weights))
end


"""
    write_node_values!(handler, node, b, written, skipped, t)

XXXX Write the inhomogeneities ``A_{DD}^{-1} b_p`` of the affine constraints of `node` into
`handler`, from the right-hand sides `b` of its rows, and check that its redundant rows
hold for the values that other conditions prescribe (`written`, by degree of freedom).
A node with rows that were not resolved (`skipped`) is written but not checked.
"""
function write_node_values!(
    handler::Ferrite.ConstraintHandler,
    node::AffineNode,
    b::Vector{Float64},
    written::Dict{Int,Tuple{Float64,Int}},
    skipped::Bool,
    t::Real,
)
    b_p = b[node.pivots]
    for (i, slot) in enumerate(node.slots)
        handler.affine_inhomogeneities[slot] =
            sum(node.inverse[i, j] * b_p[j] for j in eachindex(b_p); init=0.0)
    end
    isempty(node.redundant) && return nothing

    # The redundant rows, with the free components at zero and the prescribed ones at their
    # values; a prescribed value not yet known (a Hold() while building) skips the check.
    u = zeros(length(node.dofs))
    for (c, dof) in enumerate(node.dofs)
        if !(c in node.dependent) && haskey(handler.dofmapping, dof)
            if !haskey(written, dof)
                skipped = true
            else
                u[c] = first(written[dof])
            end
        end
    end
    skipped && return nothing
    A_p = reduce(vcat, [node.rows[p].coefficients' for p in node.pivots]; init=zeros(0, length(u)))
    others = [c for c in eachindex(u) if !(c in node.dependent)]
    if !isempty(node.dependent)
        u[node.dependent] = node.inverse * (b_p - A_p[:, others] * u[others])
    end
    for r in node.redundant
        a = node.rows[r].coefficients
        residual = sum(a .* u) - b[r]
        scale = abs(b[r]) + sum(abs.(a .* u))
        if abs(residual) > 1.0e-10 * scale + 1.0e-14
            throw(
                ArgumentError(
                    "the essential conditions of field $(node.field) at X = $(node.X) " *
                        "cannot all hold at t = $t: a Normal() or Tangential() condition " *
                        "there is fixed by the others, which give it $(sum(a .* u)) " *
                        "rather than $(b[r]); exclude the point from one of the regions",
                ),
            )
        end
    end
    return nothing
end


"""
    effective_inhomogeneities!(handler)

XXXX Form the effective inhomogeneity of every affine constraint of `handler` from its own
and the prescribed values of the degrees of freedom it reads, as `Ferrite.update!` does:
``h_i = b_i + \\sum_j w_j g_j`` over the entries ``j`` that are themselves prescribed,
which Ferrite allows only for a constraint without entries of its own; those are formed
first, so that the order of the degrees of freedom does not matter.
"""
function effective_inhomogeneities!(handler::Ferrite.ConstraintHandler)
    # A constraint without entries (the master of a moved pin, or a row that fixes a
    # component alone) may be read by another, so these are formed first.
    for i in eachindex(handler.prescribed_dofs, handler.dofcoefficients)
        coefficients = handler.dofcoefficients[i]
        if coefficients !== nothing && isempty(coefficients)
            handler.inhomogeneities[i] = something(handler.affine_inhomogeneities[i])
        end
    end
    for i in eachindex(handler.prescribed_dofs, handler.dofcoefficients)
        coefficients = handler.dofcoefficients[i]
        (coefficients === nothing || isempty(coefficients)) && continue
        h = something(handler.affine_inhomogeneities[i])
        for (dof, w) in coefficients
            j = get(handler.dofmapping, dof, 0)
            j == 0 && continue
            h += handler.inhomogeneities[j] * w
        end
        handler.inhomogeneities[i] = h
    end
    return handler
end


"""
    conflicting_values(constraints, first, second, a, b, t)

XXXX Throw the `ArgumentError` of two Cartesian conditions (at positions `first` and
`second` of `constraints`) that give a degree of freedom the values `a` and `b` at the time
`t`.
"""
function conflicting_values(constraints::PhaseConstraints, first::Int, second::Int, a, b, t)
    describe(k) = begin
        bc = constraints.conditions[k].condition
        "the condition on field $(bc_field(bc)) on $(region_label(bc_region(bc)))"
    end
    throw(
        ArgumentError(
            "$(describe(first)) and $(describe(second)) give a degree of freedom they " *
                "share the values $a and $b at t = $t; exclude the shared points from one " *
                "of the regions",
        ),
    )
end


"""
    apply_essential_values!(solution, constraints, t, resolver = PlainValues())

XXXX Overwrite the constrained entries of `solution` with the values of the essential
conditions of `constraints` at the time `t` (and the dependent entries of every affine
constraint with theirs), resolved by `resolver`. With the iterate set this way at the start
of a step, every Newton correction vanishes on the constrained degrees of freedom, so that
the solvers only ever apply homogeneous constraints (`Ferrite.apply_zero!`).
"""
function apply_essential_values!(
    solution::AbstractVector,
    constraints::PhaseConstraints,
    t::Real,
    resolver::AbstractValueResolver=PlainValues(),
)
    update_essential_values!(constraints, t, resolver)
    Ferrite.apply!(solution, constraints.handler)
    return solution
end


"""
    condition_reaction(residual, constraint)

XXXX Return the entries of the global `residual` at the degrees of freedom that make up the
reaction of the essential condition `constraint` (a [`ConditionConstraint`](@ref)), in the
order of its `reaction_dofs`. The residual must be read before the constraints are applied
to it, which zeroes the constrained entries. At a converged state the free entries vanish,
and these are the reactions: the forces (or fluxes) the condition exerts to hold its
values, with the sign of the residual, which is the internal virtual work less the loads
acting on the body.

For a `Normal()` or `Tangential()` selection these are every component at its nodes, on the
global axes: the reaction at a node is the residual there, which points along the normal
(or lies in the tangent plane). Where another condition constrains a component at the same
node, the residual there holds both reactions.
"""
condition_reaction(residual::AbstractVector, constraint::ConditionConstraint) =
    residual[constraint.reaction_dofs]
