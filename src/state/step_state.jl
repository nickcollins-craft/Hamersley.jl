#=
The state of a step.

While a step from ``t_n`` to ``t_{n+1}`` is solved, every value the assembly reads has one
of three roles (see the time-integration design page):

- **history**: the converged past (each field's value at ``t_n`` and whichever rates its
  integrator keeps, and the internal state of every law at ``t_n``). It is fixed for the
  whole step, read through views that cannot be written, and changed only by `commit!`.
- **iterate**: what Newton's method replaces (the solution vector, and the law states that
  the current solution implies). Every derivative is taken with respect to it alone.
- **lagged**: copies of the iterate held fixed while it changes, and refreshed outside the
  Newton iteration (the law states that `StateOf` reads, refreshed every iteration).

A cut-back discards the iterate and the lagged values and leaves the history alone, so
rolling back never has to restore anything.

Law states live at the points of one integration group (see `integration_groups.jl`), and
are indexed by group, by cell (or facet) and by point. The verification makes sure that
each law with state is read by one group per subdomain.
=#


# ---------------------------------------------------------------------------------------- #
# ---------------------------------- Read-only arrays ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    ReadOnlyArray(parent)

A view of `parent` that can be read but not written, so that a kernel writing to the
history throws an `ArgumentError` rather than silently corrupting the next step.

# Fields
- `parent::A`: the array viewed.
"""
struct ReadOnlyArray{T,N,A<:AbstractArray{T,N}} <: AbstractArray{T,N}
    parent::A
end

Base.size(array::ReadOnlyArray) = size(array.parent)
Base.setindex!(::ReadOnlyArray, value, indices...) = throw(
    ArgumentError(
        "this array is read-only: the history is written only when a step is committed",
    ),
)
Base.IndexStyle(::Type{<:ReadOnlyArray{T,N,A}}) where {T,N,A} = IndexStyle(A)
Base.@propagate_inbounds Base.getindex(array::ReadOnlyArray, index::Int) =
    array.parent[index]
Base.@propagate_inbounds function Base.getindex(
    array::ReadOnlyArray{T,N},
    indices::Vararg{Int,N},
) where {T,N}
    return array.parent[indices...]
end


# ---------------------------------------------------------------------------------------- #
# ---------------------------------------- Layout ---------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    GroupPoints(entities, position, points)

Where the quadrature points of one integration group are stored: every cell (or facet) that
some term of the group covers, and the number of points on each.

# Fields
- `entities::Vector{E}`: the cells (`Int`) or facets (`Ferrite.FacetIndex`), in order.
- `position::Dict{E,Int}`: the position of each entity in `entities`.
- `points::Int`: the number of points per entity.
"""
struct GroupPoints{E}
    entities::Vector{E}
    position::Dict{E,Int}
    points::Int
end


function GroupPoints(group::IntegrationGroup)
    # Terms of one group may cover different parts of the subdomain; the group stores the
    # points of all of them, once.
    points = points_per_entity(group)
    if group.on_facets
        facets = unique!(reduce(vcat, [member.facets for member in group.terms]))
        return GroupPoints(sort!(facets; by=facet -> facet.idx), points)
    else
        cells = unique!(reduce(vcat, [member.cells for member in group.terms]))
        return GroupPoints(sort!(cells), points)
    end
end

function GroupPoints(entities::Vector{E}, points::Integer) where {E}
    position = Dict{E,Int}(entity => index for (index, entity) in enumerate(entities))
    return GroupPoints{E}(entities, position, Int(points))
end


"""
    point_slot(points, entity, point)

Return the position, in the storage of a group, of the quadrature point `point` of the
cell or facet `entity`.
"""
point_slot(points::GroupPoints{E}, entity::E, point::Integer) where {E} =
    (points.position[entity] - 1) * points.points + point

point_count(points::GroupPoints) = length(points.entities) * points.points


"""
    FieldLevels(field, integrator, dofs, levels)

The history of one field: its value at ``t_n`` and the rates its integrator keeps, over its
own degrees of freedom.

# Fields
- `field::Symbol`: the name of the field.
- `integrator::AbstractTimeIntegrator`: the field's integrator (`QuasiStatic()` for a
  field without one, whose history is its value alone).
- `dofs::Vector{Int}`: the field's global degrees of freedom.
- `levels::Vector{Vector{Float64}}`: `levels[k + 1]` is the time derivative of order
  ``k`` at ``t_n``, over `dofs`.
"""
struct FieldLevels
    field::Symbol
    integrator::AbstractTimeIntegrator
    dofs::Vector{Int}
    levels::Vector{Vector{Float64}}
end


"""
    StateKey

The key of the states of one law in one group: `(group, binding)`, the positions of the
integration group and of the binding among the stateful bindings of the problem.
"""
const StateKey = Tuple{Int,Int}


# ---------------------------------------------------------------------------------------- #
# --------------------------------------- The state -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    StepHistory(t_n, fields, law_states)

The converged state at the start of the step.

# Fields
- `t_n::Base.RefValue{Float64}`: the time at the start of the step.
- `fields::Vector{FieldLevels}`: the history of every field, in declaration order.
- `law_states::Dict{StateKey,Vector}`: the state of every law with state, per group, at
  every point.
"""
struct StepHistory
    t_n::Base.RefValue{Float64}
    fields::Vector{FieldLevels}
    law_states::Dict{StateKey,Vector}
end


"""
    StepIterate(solution, law_states)

The current Newton iterate.

# Fields
- `solution::Vector{Float64}`: the global solution vector at the end of the step.
- `law_states::Dict{StateKey,Vector}`: the law states the current solution implies,
  written by the laws as they are evaluated.
"""
struct StepIterate
    solution::Vector{Float64}
    law_states::Dict{StateKey,Vector}
end


"""
    StepLagged(law_states)

Copies of the iterate held fixed while it changes.

# Fields
- `law_states::Dict{StateKey,Vector}`: the states of the laws that a [`StateOf`](@ref)
  reads, as they stood when the current iteration began.
"""
struct StepLagged
    law_states::Dict{StateKey,Vector}
end


"""
    StepState(problem, grid; dofhandler = build_dofhandler(problem, grid), t_0 = 0.0)

The state of a step of `problem` on `grid`, set to its initial value at the time `t_0`:
zero solution and rates, and every law at its [`initial_state`](@ref). How initial values
and rates are declared is not yet decided (see the time-integration design page).

# Fields
- `groups::Vector{IntegrationGroup}`: the integration groups of the problem on the grid.
- `points::Vector{GroupPoints}`: where each group's points are stored.
- `bindings::Vector{Constitutive}`: the bindings of laws with state.
- `history::StepHistory`, `iterate::StepIterate`, `lagged::StepLagged`: the three roles.
"""
struct StepState
    groups::Vector{IntegrationGroup}
    points::Vector{GroupPoints}
    bindings::Vector{Constitutive}
    history::StepHistory
    iterate::StepIterate
    lagged::StepLagged
end


function StepState(
    problem::Problem,
    grid::Ferrite.AbstractGrid;
    dofhandler::Ferrite.DofHandler=build_dofhandler(problem, grid),
    t_0::Real=0.0,
)
    # The history of derived quantities needs the value types that compiled kernels give.
    requirements = history_requirements(problem)
    if !isempty(requirements.points)
        not_yet_implemented(
            "storing the history of derived quantities at quadrature points " *
            "(PointHistory), which needs the value types of the compiled kernels",
        )
    end

    groups = integration_groups(problem, grid)
    points = GroupPoints[GroupPoints(group) for group in groups]
    bindings = Constitutive[
        binding for binding in problem_constitutive(problem) if
        initial_state(binding.law) !== nothing
    ]

    # Every law with state gets its initial state at every point of every group that
    # reads it.
    history_states = Dict{StateKey,Vector}()
    for (group_index, group) in enumerate(groups)
        for (binding_index, binding) in enumerate(bindings)
            name = law_name(binding.law)
            reads = vertex -> reads_law_state(vertex, binding, name)
            if any(member -> term_reads(member.term, reads), group.terms)
                initial = initial_state(binding.law)
                count = point_count(points[group_index])
                history_states[(group_index, binding_index)] =
                    [deepcopy(initial) for _ in 1:count]
            end
        end
    end

    # The lag only concerns laws whose state some StateOf reads.
    lagged_names = Symbol[
        vertex.law for vertex in problem_vertices(problem) if vertex isa StateOf
    ]
    lagged_keys = [
        key for key in keys(history_states) if
        law_name(bindings[last(key)].law) in lagged_names
    ]

    fields = FieldLevels[
        field_levels(problem, dofhandler, entry) for entry in requirements.fields
    ]
    history = StepHistory(Ref(Float64(t_0)), fields, history_states)
    iterate = StepIterate(
        zeros(Ferrite.ndofs(dofhandler)),
        Dict{StateKey,Vector}(key => deepcopy(value) for (key, value) in history_states),
    )
    lagged = StepLagged(
        Dict{StateKey,Vector}(key => deepcopy(history_states[key]) for key in lagged_keys),
    )
    return StepState(groups, points, bindings, history, iterate, lagged)
end


"""
    field_levels(problem, dofhandler, entry)

Return the [`FieldLevels`](@ref) of the field of the [`FieldHistory`](@ref) `entry`, with
every level kept at zero.
"""
function field_levels(
    problem::Problem,
    dofhandler::Ferrite.DofHandler,
    entry::FieldHistory,
)
    # Integrators keep consecutive orders from the value up; anything else is a mistake in
    # the history requirements.
    if entry.orders != collect(0:maximum(entry.orders))
        message = "field $(entry.field) keeps orders $(entry.orders), not 0 to k"
        throw(ArgumentError(message))
    end
    integrator = something(field_integrator(problem, entry.field), QuasiStatic())
    dofs = field_dofs(dofhandler, entry.field)
    levels = [zeros(length(dofs)) for _ in entry.orders]
    return FieldLevels(entry.field, integrator, dofs, levels)
end


# ---------------------------------------------------------------------------------------- #
# --------------------------------------- Access ----------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    start_time(state)

Return the time ``t_n`` at the start of the step `state` is at.
"""
start_time(state::StepState) = state.history.t_n[]


"""
    field_entry(state, field)

Return the [`FieldLevels`](@ref) of the field called `field`.
"""
function field_entry(state::StepState, field::Symbol)
    position = findfirst(entry -> entry.field === field, state.history.fields)
    if position === nothing
        valid = join(string.(entry.field for entry in state.history.fields), ", ")
        throw(ArgumentError("there is no field $field, please choose from: $valid"))
    end
    return state.history.fields[position]
end


"""
    history_level(state, field, order)

Return, read-only, the time derivative of order `order` of `field` at the start of the
step, over the field's degrees of freedom.
"""
function history_level(state::StepState, field::Symbol, order::Integer)
    entry = field_entry(state, field)
    if !(0 <= order < length(entry.levels))
        throw(
            ArgumentError(
                "the history of field $field keeps orders 0 to " *
                "$(length(entry.levels) - 1), not $order",
            ),
        )
    end
    return ReadOnlyArray(entry.levels[order + 1])
end


"""
    history_law_state(state, key)

Return, read-only, the states at ``t_n`` of the law and group of `key`.
"""
history_law_state(state::StepState, key::StateKey) =
    ReadOnlyArray(state.history.law_states[key])


"""
    iterate_law_state(state, key)

Return the states of the law and group of `key` in the current iterate, which the law
overwrites as it is evaluated.
"""
iterate_law_state(state::StepState, key::StateKey) = state.iterate.law_states[key]


"""
    lagged_law_state(state, key)

Return, read-only, the states of the law and group of `key` as they stood when the current
iteration began, as a [`StateOf`](@ref) reads them.
"""
lagged_law_state(state::StepState, key::StateKey) =
    ReadOnlyArray(state.lagged.law_states[key])


# ---------------------------------------------------------------------------------------- #
# -------------------------------------- Lifecycle --------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    copy_states!(destination, source)

Overwrite every state in `destination` with a copy of the one under the same key in
`source`, copying mutable states so that the two never share them.
"""
function copy_states!(destination::Dict{StateKey,Vector}, source::Dict{StateKey,Vector})
    for (key, values) in destination
        copy_entries!(values, source[key])
    end
    return destination
end

function copy_entries!(destination::Vector{S}, source::Vector) where {S}
    if isbitstype(S)
        copyto!(destination, source)
    else
        for index in eachindex(destination, source)
            destination[index] = deepcopy(source[index])
        end
    end
    return destination
end


"""
    begin_step!(state, step)

Start solving `step`: fill each field of the iterate with its integrator's
[`predictor!`](@ref), restart every law from its state at ``t_n``, and take the lagged
snapshots from it. Essential values at ``t_{n+1}`` are applied to the iterate by the
constraint handler, which is not yet built.
"""
function begin_step!(state::StepState, step::TimeStep)
    check_step_start(state, step)
    for entry in state.history.fields
        solution = view(state.iterate.solution, entry.dofs)
        predictor!(solution, entry.integrator, entry.levels, step)
    end
    copy_states!(state.iterate.law_states, state.history.law_states)
    copy_states!(state.lagged.law_states, state.iterate.law_states)
    return state
end


"""
    begin_iteration!(state)

Start a Newton iteration: refresh the lagged snapshots from the current iterate, so that a
[`StateOf`](@ref) reads the states of the previous iteration (and, at the first, those of
``t_n``), however the passes of the assembly are ordered.
"""
function begin_iteration!(state::StepState)
    copy_states!(state.lagged.law_states, state.iterate.law_states)
    return state
end


"""
    commit!(state, step)

Accept the converged iterate as the end of `step`: update each field's history with its
integrator ([`update_history!`](@ref)), take the law states of the iterate as those of the
new ``t_n``, and advance the time to the end of the step.
"""
function commit!(state::StepState, step::TimeStep)
    check_step_start(state, step)
    for entry in state.history.fields
        converged = state.iterate.solution[entry.dofs]
        update_history!(entry.integrator, entry.levels, converged, step)
    end
    copy_states!(state.history.law_states, state.iterate.law_states)
    state.history.t_n[] = end_time(step)
    return state
end


"""
    rollback!(state)

Discard the iterate and the lagged values after a failed step: each field returns to its
value at ``t_n``, and every law to its state there. The history is untouched, since nothing
writes to it during a step.
"""
function rollback!(state::StepState)
    for entry in state.history.fields
        view(state.iterate.solution, entry.dofs) .= first(entry.levels)
    end
    copy_states!(state.iterate.law_states, state.history.law_states)
    copy_states!(state.lagged.law_states, state.history.law_states)
    return state
end


"""
    check_step_start(state, step)

Throw an `ArgumentError` unless `step` starts where the converged state is.
"""
function check_step_start(state::StepState, step::TimeStep)
    tolerance = 1e-12 * max(1.0, abs(start_time(state)))
    if !isapprox(start_time(step), start_time(state); atol=tolerance)
        throw(
            ArgumentError(
                "the step starts at t = $(start_time(step)), but the converged state is " *
                "at t = $(start_time(state))",
            ),
        )
    end
    return nothing
end
