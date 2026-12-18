#=
YYYY
The state of the boundary: which phase the analysis is in, and the values that its
essential conditions hold with `Hold()`.

A held value is read once, from the committed solution, when its phase is entered, and is
a constant for the rest of the phase. A `PrescribedRate` needs no state of its own: its
constrained values follow from the history of the field it constrains (``x_{n+1} = (f -
h_n)/a_k``), and its `initial` value and rate are written into that history when its phase
is entered. As the step state does, the boundary state keeps an old (committed) and a new
copy, so that a driver can commit or roll back the entry into a phase with the step that
led to it.

The values of a step are resolved by `StepValues`, which the constraint handler calls back
with the evaluated values of every condition that reads the solution (see
`update_essential_values!`).
=#


"""
    BoundaryLevel(phase, held)

XXXX One copy of the [`BoundaryState`](@ref).

# Fields
- `phase::Int`: the position of the current phase, or 0 before the first is entered.
- `held::Dict{Int,Vector{Float64}}`: the held values of the conditions of the current
  phase that are `Hold()`, by their position among its conditions: one per degree of
  freedom for a Cartesian condition (in the order of its `dofs`), one per row for a
  normal or tangential one (in the order of its `rows`).
"""
mutable struct BoundaryLevel
    phase::Int
    held::Dict{Int,Vector{Float64}}
end


"""
    BoundaryState()

XXXX The state of the boundary, with an old (committed) and a new copy of the current phase
and the held values (see [`BoundaryLevel`](@ref)). [`enter_phase!`](@ref) changes the new
copy; [`commit_boundary!`](@ref) and [`rollback_boundary!`](@ref) accept or discard it.

# Fields
- `old::BoundaryLevel`: the committed copy.
- `new::BoundaryLevel`: the copy the current step reads.
"""
struct BoundaryState
    old::BoundaryLevel
    new::BoundaryLevel
end

BoundaryState() = BoundaryState(
    BoundaryLevel(0, Dict{Int,Vector{Float64}}()),
    BoundaryLevel(0, Dict{Int,Vector{Float64}}()),
)


"""
    current_phase(boundary)

XXXX Return the position of the phase that the new copy of `boundary` is in (0 before the
first is entered).
"""
current_phase(boundary::BoundaryState) = boundary.new.phase


"""
    commit_boundary!(boundary)

XXXX Accept the new copy of `boundary` as the committed one.
"""
function commit_boundary!(boundary::BoundaryState)
    boundary.old.phase = boundary.new.phase
    boundary.old.held = copy(boundary.new.held)
    return boundary
end


"""
    rollback_boundary!(boundary)

XXXX Discard the new copy of `boundary`, returning to the committed one.
"""
function rollback_boundary!(boundary::BoundaryState)
    boundary.new.phase = boundary.old.phase
    boundary.new.held = copy(boundary.old.held)
    return boundary
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------- Entering a phase --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    enter_phase!(boundary, constraints, phase, state)

XXXX Enter the phase at position `phase` of the [`ProblemConstraints`](@ref) `constraints`,
from the committed state of `state` (between steps, after a commit), and record it in the
new copy of `boundary`:

- every `Hold()` reads its value from the committed solution, unless the condition is
  inherited unchanged from the phase it leaves, whose held value it keeps;
- every `PrescribedRate` new to the phase writes its `initial` value (and its
  `initial_rate`) into the history of its field, unless that is `Hold()`, which keeps what
  the history has, and the prescribed derivative itself at ``t_n``, where the history
  keeps that order. The history is written at once: entering a phase is done on a
  committed state.

The handler of the new phase is `phase_constraints(constraints, phase)`; a cached
factorisation sees the change through its constrained-set hash.
"""
function enter_phase!(
    boundary::BoundaryState,
    constraints::ProblemConstraints,
    phase::Integer,
    state::StepState,
)
    previous = current_phase(boundary)
    entered = phase_constraints(constraints, phase)
    left = previous == 0 ? nothing : phase_constraints(constraints, previous)
    committed = committed_levels(state, 0)

    held = Dict{Int,Vector{Float64}}()
    for (k, constraint) in enumerate(entered.conditions)
        value = bc_value(constraint.condition)
        reads_solution(value) || continue

        # A condition inherited unchanged keeps what it had.
        j = left === nothing ? nothing :
            findfirst(c -> isequal(c.condition, constraint.condition), left.conditions)
        if value isa Hold
            if j !== nothing && haskey(boundary.new.held, j)
                held[k] = copy(boundary.new.held[j])
            else
                held[k] = held_values(entered, k, committed)
            end
        elseif value isa PrescribedRate && j === nothing
            write_initial_history!(state, entered, k, value.initial, 0)
            if value.initial_rate !== nothing
                write_initial_history!(state, entered, k, value.initial_rate, 1)
            end

            # The prescribed derivative itself holds from the start of the phase, so the
            # history has it at t_n where it keeps that order (Newmark's acceleration),
            # or the first step would average it with whatever the history had.
            if value.order + 1 <= length(field_history(state, constraint.field).levels)
                write_initial_history!(state, entered, k, value.rate, value.order)
            end
        end
    end
    boundary.new.phase = phase
    boundary.new.held = held
    return boundary
end


"""
    committed_levels(state, order)

XXXX Return the committed time derivative of order `order` of every field of `state`, at
``t_n``, as one global vector (zero for a field whose history does not keep that order).
"""
function committed_levels(state::StepState, order::Int)
    x = zeros(length(state.iterate.solution))
    for entry in state.history.fields
        if order + 1 <= length(entry.levels)
            x[entry.dofs] = entry.levels[order + 1]
        end
    end
    return x
end


"""
    held_values(constraints, k, x)

XXXX Return what the condition at position `k` of `constraints` holds when the solution is
the global vector `x`: its entries at its degrees of freedom for a Cartesian condition, and
``a \\cdot x`` at each of its rows for a normal or tangential one.
"""
held_values(constraints::PhaseConstraints, k::Int, x::AbstractVector) =
    is_cartesian(constraints.conditions[k]) ? x[constraints.conditions[k].dofs] :
    condition_row_values(constraints, k, x)


"""
    write_initial_history!(state, constraints, k, prescription, order)

XXXX Write the value `prescription` (the `initial` value of a `PrescribedRate`, for `order`
0, its `initial_rate`, for order 1, or its rate, for its own order) of the condition at position `k` of `constraints`
into the history of its field at ``t_n``. A `Hold()` writes nothing. A Cartesian condition
writes its degrees of freedom; a normal or tangential one corrects the components at each
of its nodes by the least change that makes its rows hold.
"""
function write_initial_history!(
    state::StepState,
    constraints::PhaseConstraints,
    k::Int,
    prescription::AbstractPrescription,
    order::Int,
)
    prescription isa Hold && return state
    constraint = constraints.conditions[k]
    entry = field_history(state, constraint.field)
    levels = entry.levels[order + 1]
    position = Dict(dof => i for (i, dof) in enumerate(entry.dofs))
    t = state.history.t_n[]

    if is_cartesian(constraint)
        values = cartesian_values(constraint, prescription, t)
        for (dof, value) in zip(constraint.dofs, values)
            levels[position[dof]] = value
        end
        return state
    end

    # Each node is corrected along the rows of the condition there: x += Aᵀ (A Aᵀ)⁻¹ (r - A x).
    by_node = Dict{Int,Vector{Int}}()
    for (i, r) in constraint.rows
        push!(get!(by_node, i, Int[]), r)
    end
    evaluated = evaluated_prescription(prescription, 1)
    for (i, rows) in by_node
        node = constraints.nodes[i]
        A = reduce(vcat, [node.rows[r].coefficients' for r in rows])
        r = [row_value(evaluated, node.rows[q], node.X, t) for q in rows]
        slots = [position[dof] for dof in node.dofs]
        x = levels[slots]
        levels[slots] = x + A' * ((A * A') \ (r - A * x))
    end
    return state
end


"""
    field_history(state, field)

XXXX Return the [`FieldLevels`](@ref) of `field` in the history of `state`.
"""
function field_history(state::StepState, field::Symbol)
    index = findfirst(entry -> entry.field == field, state.history.fields)
    if index === nothing
        throw(ArgumentError("the step state has no history of field $field"))
    end
    return state.history.fields[index]
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ The values of a step ------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    StepValues(step, state, boundary)

XXXX The resolver of the essential values of `step` (see
[`AbstractValueResolver`](@ref)): a `Hold()` takes its held value from `boundary`, and a
`PrescribedRate` of order ``k`` is turned into the value ``x_{n+1} = (f - h_n)/a_k`` with
the integrator and the history of its field in `state`, where ``h_n`` is the part of
``x^{(k)}_{n+1}`` that does not depend on ``x_{n+1}``.

# Fields
- `step::TimeStep`: the step.
- `state::StepState`: the state, whose history is read.
- `boundary::BoundaryState`: the boundary state, whose held values are read.
"""
struct StepValues <: AbstractValueResolver
    step::TimeStep
    state::StepState
    boundary::BoundaryState
end

function resolve_cartesian!(resolver::StepValues, constraints::PhaseConstraints, k::Int, values)
    constraint = constraints.conditions[k]
    value = bc_value(constraint.condition)
    if value isa Hold
        values .= held_value(resolver, k)
    elseif value isa PrescribedRate
        a, h = rate_offset(resolver, constraint.field, value.order, constraint.dofs)
        values .= (values .- h) ./ a
    end
    return values
end

function resolve_rows!(resolver::StepValues, constraints::PhaseConstraints, k::Int, values)
    constraint = constraints.conditions[k]
    value = bc_value(constraint.condition)
    if value isa Hold
        values .= held_value(resolver, k)
    elseif value isa PrescribedRate
        for (q, (i, r)) in enumerate(constraint.rows)
            node = constraints.nodes[i]
            a, h = rate_offset(resolver, constraint.field, value.order, node.dofs)
            values[q] = (values[q] - sum(node.rows[r].coefficients .* h)) / a
        end
    end
    return values
end


"""
    held_value(resolver, k)

XXXX Return the held values of the condition at position `k` of the current phase, throwing
an `ArgumentError` when the phase was not entered with [`enter_phase!`](@ref).
"""
function held_value(resolver::StepValues, k::Int)
    held = resolver.boundary.new.held
    if !haskey(held, k)
        throw(
            ArgumentError(
                "a Hold() has no held value: enter its phase with enter_phase! first",
            ),
        )
    end
    return held[k]
end


"""
    rate_offset(resolver, field, order, dofs)

XXXX Return ``(a_k, h_n)`` for the degrees of freedom `dofs` of `field`: the factor of the
time derivative of order `order` at the end of the step, and the part of it that the
history at ``t_n`` gives (the derivative with ``x_{n+1} = 0``), so that ``x^{(k)}_{n+1} =
a_k x_{n+1} + h_n``.
"""
function rate_offset(resolver::StepValues, field::Symbol, order::Int, dofs::Vector{Int})
    entry = field_history(resolver.state, field)
    position = Dict(dof => i for (i, dof) in enumerate(entry.dofs))
    slots = [position[dof] for dof in dofs]
    levels = [level[slots] for level in entry.levels]
    h, a = rate(entry.integrator, order, zeros(length(dofs)), levels, resolver.step)
    return a, h
end


"""
    begin_step!(state, step, constraints, boundary)

XXXX Start solving `step` as [`begin_step!`](@ref)`(state, step)` does, then overwrite the
prediction on the constrained degrees of freedom with the essential values of
`constraints` at ``t_{n+1}``, with held values and prescribed rates resolved from
`boundary` and the history of `state` (see [`StepValues`](@ref)).
"""
function begin_step!(
    state::StepState,
    step::TimeStep,
    constraints::PhaseConstraints,
    boundary::BoundaryState,
)
    begin_step!(state, step)
    resolver = StepValues(step, state, boundary)
    apply_essential_values!(state.iterate.solution, constraints, end_time(step), resolver)
    return state
end
