#=
YYYY
History requirements.

While a step from ``t_n`` to ``t_{n+1}`` is solved, every value is converged history (fixed
for the step), part of the current iterate (replaced by Newton's method), or lagged (fixed
while the iterate changes, and refreshed outside it); see the time-integration design page.
The iterate and the lagged values follow from the unknowns and the solution strategy. The
history does not: what has to be remembered from ``t_n`` depends on the integrators and on
which vertices the formulation reads at ``t_n``, through `Previous`, or integrates in time,
through `Rate`. This file reads that off the graph, so that the compile step allocates
exactly the history it needs.

History lives in one of two places. A field's history is a set of degree-of-freedom vectors
(its value at ``t_n``, and whichever rates its integrator keeps), and anything computed
affinely from the fields by operators alone can be rebuilt from them. Everything else (the
outputs of laws, averages, nonlinear kinematic quantities whose own rates are integrated)
is stored at the quadrature points.
=#


"""
    FieldHistory(field, orders)

XXXX The history of a field: its degree-of-freedom vector and the vectors of its time
derivatives of the orders `orders`, at the start of the step.

# Fields
- `field::Symbol`: the name of the field.
- `orders::Vector{Int}`: the orders kept, in increasing order; 0 is the value itself.
"""
struct FieldHistory
    field::Symbol
    orders::Vector{Int}
end


"""
    PointHistory(vertex, orders)

XXXX The history of a vertex that cannot be rebuilt from the fields' histories: its
value and
its time derivatives of the orders `orders`, at the start of the step, at every quadrature
point where it is evaluated.

# Fields
- `vertex::AbstractVertex`: the vertex.
- `orders::Vector{Int}`: the orders kept, in increasing order; 0 is the value itself.
"""
struct PointHistory
    vertex::AbstractVertex
    orders::Vector{Int}
end


"""
    HistoryRequirements(fields, points)

XXXX Everything a step of a problem must remember from ``t_n`` (see
[`history_requirements`](@ref)).

# Fields
- `fields::Vector{FieldHistory}`: one entry for every declared field, in declaration
  order.
- `points::Vector{PointHistory}`: one entry for every vertex stored at quadrature points.
"""
struct HistoryRequirements
    fields::Vector{FieldHistory}
    points::Vector{PointHistory}
end


"""
    history_requirements(problem)

XXXX Return the [`HistoryRequirements`](@ref) of `problem`.

- Every field keeps its value at ``t_n`` (for the predictor, and to roll a step back), and
  the orders its integrator needs ([`history_levels`](@ref)).
- A [`Rate`](@ref) of a vertex needs that vertex at the levels of the integrator that
  integrates the rate ([`rate_integrator`](@ref)).
- A [`Previous`](@ref) of a vertex needs its value at ``t_n``, and a `Previous` of a rate of
  a vertex needs the vertex's rate at ``t_n``.

A vertex built affinely from the fields by operators alone (a value, a gradient, a small
strain, a deformation gradient, an affine kinematic map), whose fields all have the
integrator that integrates it, takes its history from the fields', since the update of an
integrator commutes with an affine map; the orders it needs are added to its fields. Its
value at ``t_n`` can always be rebuilt from the fields' values, even when it is not affine
(a Green–Lagrange strain, a volume ratio); only its rates then need storing. Anything else
is stored at the quadrature points.

Rates without a single integrator (which the verification reports) are left out, and so
are previous values of quasi-static rates, which vanish.
"""
function history_requirements(problem::Problem)
    # Every field keeps its value, and whatever its own integrator needs.
    fields = FieldHistory[]
    for field in problem.fields
        orders = [0]
        integrator = field_integrator(problem, field_name(field))
        if integrator !== nothing
            union!(orders, history_levels(integrator))
        end
        push!(fields, FieldHistory(field_name(field), sort!(orders)))
    end

    # Rates and previous values add the history of the vertices they read.
    points = PointHistory[]
    for vertex in problem_vertices(problem)
        if vertex isa Rate
            integrator = rate_integrator(problem, vertex)
            if integrator !== nothing
                require_history!(
                    fields,
                    points,
                    problem,
                    vertex.vertex,
                    history_levels(integrator),
                    integrator,
                )
            end
        elseif vertex isa Previous && vertex.vertex isa Rate
            # The rate at the start of the step is that order of its vertex's history.
            rate = vertex.vertex
            integrator = rate_integrator(problem, rate)
            if integrator !== nothing && !(integrator isa QuasiStatic)
                require_history!(
                    fields, points, problem, rate.vertex, [rate.order], integrator,
                )
            end
        elseif vertex isa Previous
            require_history!(fields, points, problem, vertex.vertex, [0], nothing)
        end
    end
    requirements = HistoryRequirements(fields, points)
    return requirements
end


"""
    require_history!(fields, points, problem, vertex, orders, integrator)

XXXX Record that `vertex` is needed at the orders `orders` at the start of the step,
with its
rates integrated by `integrator` (`nothing` when only its value is needed): in the
histories of its fields when they can supply it (see [`history_requirements`](@ref)), and
at the quadrature points otherwise.
"""
function require_history!(
    fields::Vector{FieldHistory},
    points::Vector{PointHistory},
    problem::Problem,
    vertex::AbstractVertex,
    orders::Vector{Int},
    integrator::Union{AbstractTimeIntegrator,Nothing},
)
    if isempty(orders)
        return nothing
    end
    assumption = kinematic_assumption(problem)
    names = filter(
        name -> field_by_name(problem, name) !== nothing,
        vertex_fields(vertex, assumption),
    )

    # The value of a kinematic vertex is rebuilt from the values of its fields, which every
    # field keeps.
    remaining = orders
    if is_kinematic(vertex)
        remaining = filter(order -> order > 0, orders)
    end

    # Its rates come from its fields' rates only when it is affine in them, and they are
    # integrated by the same integrator.
    shares_integrator =
        integrator !== nothing &&
        all(name -> field_integrator(problem, name) == integrator, names)
    if !isempty(remaining) && is_kinematic(vertex) && is_affine(vertex, assumption) &&
       shares_integrator
        for entry in fields
            if entry.field in names
                union!(entry.orders, remaining)
                sort!(entry.orders)
            end
        end
        return nothing
    end

    # Anything else is stored where it is evaluated.
    if !isempty(remaining)
        index = findfirst(entry -> isequal(entry.vertex, vertex), points)
        if index === nothing
            push!(points, PointHistory(vertex, sort(remaining)))
        else
            union!(points[index].orders, remaining)
            sort!(points[index].orders)
        end
    end
    return nothing
end


"""
    is_kinematic(vertex)

XXXX Return `true` when `vertex` is computed from the fields by operators alone (field
operators, kinematic vertices, kinematic maps and transforms), so that its value at any
time follows from the fields' values at that time. Laws, averages, rates, previous values
and lagged state are not.
"""
function is_kinematic(vertex::AbstractVertex)
    if vertex isa AbstractFieldOperator
        return true
    elseif vertex isa Union{AbstractKinematicVertex,KinematicMap,AbstractTransformVertex}
        return all(is_kinematic, subvertices(vertex))
    else
        return false
    end
end


"""
    history_lines(problem, indent)

XXXX Return the lines of [`explain`](@ref) that list the history of `problem`, indented by
`indent`.
"""
function history_lines(problem::Problem, indent::String)
    requirements = history_requirements(problem)
    lines = String[indent * "history at t_n:"]
    for entry in requirements.fields
        push!(lines, indent * "  $(entry.field): orders $(join(entry.orders, ", "))")
    end
    for entry in requirements.points
        push!(
            lines,
            indent *
            "  $(vertex_label(entry.vertex)) at quadrature points: orders " *
            join(entry.orders, ", "),
        )
    end
    return lines
end
