#=
YYYY The state of a step.

While a step from ``t_n`` to ``t_{n+1}`` is solved, every value the assembly reads has one
of three roles (see the time-integration design page):

- **history**: the converged past (each field's value at ``t_n`` and whichever rates its
  integrator keeps, and the internal state of every constitutive law at ``t_n``). It is
  fixed for the whole step, read through views that cannot be written, and changed only by
  `commit!`.
- **iterate**: what Newton's method replaces (the solution vector, and the constitutive law
  states that the current solution implies). Every derivative is taken with respect to it
  alone.
- **lagged**: copies of the iterate held fixed while it changes, and refreshed outside the
  Newton iteration (the constitutive law states that `StateOf` reads, refreshed every
  iteration).

A cut-back discards the iterate and the lagged values and leaves the history alone, so
rolling back never has to restore anything.

Constitutive law states live at the points of one integration group (see
`integration_groups.jl`), and are indexed by group, by cell (or facet) and by point. A group
may hold the points of several materials (terms restricted to different cell sets), so each
constitutive law's states are stored only at the points of the cells its own terms cover,
with a layout of their own. The verification makes sure that each constitutive law with
state is read by one group per subdomain.
=#


# ---------------------------------------------------------------------------------------- #
# ---------------------------------- Read-only arrays ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    ReadOnlyArray(parent)

XXXX A view of `parent` that can be read but not written, so that a kernel writing to the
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

XXXX Where the quadrature points of one integration group are stored: every cell (or facet)
that some term of the group covers, and the number of points on each.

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


GroupPoints(group::IntegrationGroup) = GroupPoints(group, group.terms)

function GroupPoints(group::IntegrationGroup, members::Vector{GroupTerm})
    # Terms of one group may cover different parts of the subdomain; the points of all of
    # `members` are stored once.
    points = points_per_entity(group)
    if group.on_facets
        facets = unique!(reduce(vcat, [member.facets for member in members]))
        return GroupPoints(sort!(facets; by=facet -> facet.idx), points)
    else
        cells = unique!(reduce(vcat, [member.cells for member in members]))
        return GroupPoints(sort!(cells), points)
    end
end

function GroupPoints(entities::Vector{E}, points::Integer) where {E}
    position = Dict{E,Int}(entity => index for (index, entity) in enumerate(entities))
    return GroupPoints{E}(entities, position, Int(points))
end


"""
    point_slot(points, entity, point)

XXXX Return the position, in the storage of a group, of the quadrature point `point` of the
cell or facet `entity`.
"""
point_slot(points::GroupPoints{E}, entity::E, point::Integer) where {E} =
    (points.position[entity] - 1) * points.points + point

point_count(points::GroupPoints) = length(points.entities) * points.points


"""
    FieldLevels(field, integrator, dofs, levels)

XXXX The history of one field: its value at ``t_n`` and the rates its integrator keeps, over
its own degrees of freedom.

# Fields
- `field::Symbol`: the name of the field.
- `integrator::AbstractTimeIntegrator`: the field's integrator (`QuasiStatic()` for a field
  without one, whose history is its value alone).
- `dofs::Vector{Int}`: the field's global degrees of freedom.
- `levels::Vector{Vector{Float64}}`: `levels[k + 1]` is the time derivative of order ``k``
  at ``t_n``, over `dofs`.
"""
struct FieldLevels
    field::Symbol
    integrator::AbstractTimeIntegrator
    dofs::Vector{Int}
    levels::Vector{Vector{Float64}}
end


"""
    StateKey

XXXX The key of the states of one constitutive law in one group: `(group, binding)`, the
positions of the integration group and of the binding among the stateful bindings of the
problem.
"""
const StateKey = Tuple{Int,Int}


# ---------------------------------------------------------------------------------------- #
# --------------------------------------- The state -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    StepHistory(t_n, fields, constitutive_law_states)

XXXX The converged state at the start of the step.

# Fields
- `t_n::Base.RefValue{Float64}`: the time at the start of the step.
- `fields::Vector{FieldLevels}`: the history of every field, in declaration order.
- `constitutive_law_states::Dict{StateKey,Vector}`: the state of every constitutive law with state, per
  group, at every point.
"""
struct StepHistory
    t_n::Base.RefValue{Float64}
    fields::Vector{FieldLevels}
    constitutive_law_states::Dict{StateKey,Vector}
end


"""
    StepIterate(solution, constitutive_law_states)

XXXX The current Newton iterate.

# Fields
- `solution::Vector{Float64}`: the global solution vector at the end of the step.
- `constitutive_law_states::Dict{StateKey,Vector}`: the constitutive law states the current
  solution implies, written by the constitutive laws as they are evaluated.
"""
struct StepIterate
    solution::Vector{Float64}
    constitutive_law_states::Dict{StateKey,Vector}
end


"""
    StepLagged(constitutive_law_states)

XXXX Copies of the iterate held fixed while it changes.

# Fields
- `constitutive_law_states::Dict{StateKey,Vector}`: the states of the constitutive laws that a
  [`StateOf`](@ref) reads, as they stood when the current iteration began.
"""
struct StepLagged
    constitutive_law_states::Dict{StateKey,Vector}
end


"""
    StepState(problem, grid; dofhandler = build_dofhandler(problem, grid), t_0 = 0.0)

XXXX The state of a step of `problem` on `grid`, set to its initial value at the time `t_0`:
zero solution and rates, and every constitutive law at its [`initial_state`](@ref), with the
variables its binding gives initial values for evaluated at each point (see
[`ConstitutiveClosure`](@ref)). How initial values and rates of the fields are declared is
not yet decided (see the time-integration design page).

# Fields
- `groups::Vector{IntegrationGroup}`: the integration groups of the problem on the grid.
- `points::Vector{GroupPoints}`: where each group's points are stored.
- `bindings::Vector{ConstitutiveClosure}`: the bindings of constitutive laws with state.
- `state_points::Dict{StateKey,GroupPoints}`: where the states of each constitutive law are
  stored in each group: the points of the cells (or facets) that the constitutive law's
  terms cover, which is all of the group's points only when the constitutive law acts
  everywhere the group does.
- `history::StepHistory`, `iterate::StepIterate`, `lagged::StepLagged`: the three roles.
"""
struct StepState
    groups::Vector{IntegrationGroup}
    points::Vector{GroupPoints}
    bindings::Vector{ConstitutiveClosure}
    state_points::Dict{StateKey,GroupPoints}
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
    bindings = ConstitutiveClosure[
        binding for binding in problem_constitutive(problem) if
        initial_state(binding.constitutive_law) !== nothing
    ]

    # Every constitutive law with state gets its initial state at every point of the cells (or facets)
    # that its own terms cover in each group that reads it.
    history_states = Dict{StateKey,Vector}()
    state_points = Dict{StateKey,GroupPoints}()
    for (group_index, group) in enumerate(groups)
        for (binding_index, binding) in enumerate(bindings)
            name = binding_name(binding)
            reads = vertex -> reads_constitutive_law_state(vertex, binding, name)
            readers = filter(member -> term_reads(member.term, reads), group.terms)
            if isempty(readers)
                continue
            end
            key = (group_index, binding_index)
            state_points[key] = GroupPoints(group, readers)
            history_states[key] =
                initial_states(binding, group, state_points[key], grid, Float64(t_0))
        end
    end

    # The lag only concerns constitutive laws whose state some StateOf reads.
    lagged_names = Symbol[
        vertex.closure for vertex in problem_vertices(problem) if vertex isa StateOf
    ]
    lagged_keys = [
        key for key in keys(history_states) if
        binding_name(bindings[last(key)]) in lagged_names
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
    return StepState(groups, points, bindings, state_points, history, iterate, lagged)
end


"""
    initial_states(binding, group, points, grid, t_0)

XXXX Return the initial state of the constitutive law of `binding` at every point of
`points` (in the order of [`point_slot`](@ref)), in the integration group `group` of `grid`,
at the time `t_0`: the constitutive law's [`initial_state`](@ref) everywhere, with the
variables the binding gives initial values for evaluated at each point's reference position.
"""
function initial_states(
    binding::ConstitutiveClosure,
    group::IntegrationGroup,
    points::GroupPoints,
    grid::Ferrite.AbstractGrid,
    t_0::Float64,
)
    default = initial_state(binding.constitutive_law)
    if isempty(binding.initial_state)
        return [deepcopy(default) for _ in 1:point_count(points)]
    end

    # Each variable given a value is evaluated where the point is, and converted to the
    # type of the law's own initial value, so that every point holds the same type.
    return map(point_positions(group, points, grid)) do X
        values = map(binding.initial_state) do value
            prescribed_value(value, X, t_0)
        end
        converted = map(keys(values)) do variable
            convert(typeof(default[variable]), values[variable])
        end
        merge(default, NamedTuple{keys(values)}(converted))
    end
end


"""
    point_positions(group, points, grid)

XXXX Return the reference position of every point of `points` in the integration group
`group` of `grid`, in the order of [`point_slot`](@ref).
"""
function point_positions(
    group::IntegrationGroup,
    points::GroupPoints,
    grid::Ferrite.AbstractGrid,
)
    # Any field's values give the positions, since they share the geometry and the rule.
    values = first(group_values(group))
    positions = Ferrite.Vec{Ferrite.getspatialdim(grid),Float64}[]
    for entity in points.entities
        cell = entity_cell(entity)
        coordinates = Ferrite.getcoordinates(grid, cell)
        reinit_at!(values, Ferrite.getcells(grid, cell), coordinates, entity)
        for point in 1:points.points
            push!(positions, Ferrite.spatial_coordinate(values, point, coordinates))
        end
    end
    return positions
end

reinit_at!(values, cell, coordinates, ::Int) = Ferrite.reinit!(values, cell, coordinates)
reinit_at!(values, cell, coordinates, facet::Ferrite.FacetIndex) =
    Ferrite.reinit!(values, cell, coordinates, last(facet.idx))


"""
    field_levels(problem, dofhandler, entry)

XXXX Return the [`FieldLevels`](@ref) of the field of the [`FieldHistory`](@ref)
`entry`, with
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

XXXX Return the time ``t_n`` at the start of the step `state` is at.
"""
start_time(state::StepState) = state.history.t_n[]


"""
    field_entry(state, field)

XXXX Return the [`FieldLevels`](@ref) of the field called `field`.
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

XXXX Return, read-only, the time derivative of order `order` of `field` at the start of the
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
    return ReadOnlyArray(entry.levels[order+1])
end


"""
    history_constitutive_law_state(state, key)

XXXX Return, read-only, the states at ``t_n`` of the constitutive law and group of `key`.
"""
history_constitutive_law_state(state::StepState, key::StateKey) =
    ReadOnlyArray(state.history.constitutive_law_states[key])


"""
    iterate_constitutive_law_state(state, key)

XXXX Return the states of the constitutive law and group of `key` in the current iterate,
which the constitutive law overwrites as it is evaluated.
"""
iterate_constitutive_law_state(state::StepState, key::StateKey) =
    state.iterate.constitutive_law_states[key]


"""
    lagged_constitutive_law_state(state, key)

XXXX Return, read-only, the states of the constitutive law and group of `key` as they stood
when the current iteration began, as a [`StateOf`](@ref) reads them.
"""
lagged_constitutive_law_state(state::StepState, key::StateKey) =
    ReadOnlyArray(state.lagged.constitutive_law_states[key])


# ---------------------------------------------------------------------------------------- #
# -------------------------------------- Lifecycle --------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    copy_states!(destination, source)

XXXX Overwrite every state in `destination` with a copy of the one under the same key in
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
    begin_step!(state, step, constraints)

XXXX Start solving `step`: fill each field of the iterate with its integrator's
[`predictor!`](@ref), restart every constitutive law from its state at ``t_n``, and take the
lagged snapshots from it. Given the [`PhaseConstraints`](@ref) of the phase the step
belongs to, the essential values at ``t_{n+1}`` then overwrite the prediction on the
constrained degrees of freedom (see [`apply_essential_values!`](@ref)), so that the
iterate satisfies them before the first Newton iteration.
"""
function begin_step!(state::StepState, step::TimeStep)
    check_step_start(state, step)
    for entry in state.history.fields
        solution = view(state.iterate.solution, entry.dofs)
        predictor!(solution, entry.integrator, entry.levels, step)
    end
    copy_states!(
        state.iterate.constitutive_law_states,
        state.history.constitutive_law_states
    )
    copy_states!(
        state.lagged.constitutive_law_states,
        state.iterate.constitutive_law_states
    )
    return state
end

function begin_step!(state::StepState, step::TimeStep, constraints::PhaseConstraints)
    # The prediction is made first, and the essential values at the end of the step then
    # take its place on the degrees of freedom they constrain.
    begin_step!(state, step)
    apply_essential_values!(state.iterate.solution, constraints, end_time(step))
    return state
end


"""
    begin_iteration!(state)

XXXX Start a Newton iteration: refresh the lagged snapshots from the current iterate, so
that a [`StateOf`](@ref) reads the states of the previous iteration (and, at the first,
those of ``t_n``), however the passes of the assembly are ordered.
"""
function begin_iteration!(state::StepState)
    copy_states!(
        state.lagged.constitutive_law_states,
        state.iterate.constitutive_law_states,
    )
    return state
end


"""
    commit!(state, step)

XXXX Accept the converged iterate as the end of `step`: update each field's history with its
integrator ([`update_history!`](@ref)), take the constitutive law states of the iterate as
those of the new ``t_n``, and advance the time to the end of the step.
"""
function commit!(state::StepState, step::TimeStep)
    check_step_start(state, step)
    for entry in state.history.fields
        converged = state.iterate.solution[entry.dofs]
        update_history!(entry.integrator, entry.levels, converged, step)
    end
    copy_states!(
        state.history.constitutive_law_states,
        state.iterate.constitutive_law_states
    )
    state.history.t_n[] = end_time(step)
    return state
end


"""
    rollback!(state)

XXXX Discard the iterate and the lagged values after a failed step: each field returns to
its value at ``t_n``, and every constitutive law to its state there. The history is
untouched, since nothing writes to it during a step.
"""
function rollback!(state::StepState)
    for entry in state.history.fields
        view(state.iterate.solution, entry.dofs) .= first(entry.levels)
    end
    copy_states!(
        state.iterate.constitutive_law_states,
        state.history.constitutive_law_states
    )
    copy_states!(
        state.lagged.constitutive_law_states,
        state.history.constitutive_law_states
    )
    return state
end


"""
    check_step_start(state, step)

XXXX Throw an `ArgumentError` unless `step` starts where the converged state is.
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
