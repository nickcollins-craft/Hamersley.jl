#=
YYYY
Value prescriptions.

A boundary condition says *what* is prescribed (a trace, or the quantity conjugate to it),
*where* (a region and a selection of components), and *how much*: the value, as a
function of the reference position ``X`` and the time ``t``. This file defines the last of
these. The same prescriptions give the material parameters of a law that vary through the
body (see [`ConstitutiveClosure`](@ref)).

A prescribed value only ever enters the right-hand side (the constrained values of an
essential condition, or the load of a natural one) unless it declares a dependence on the
solution, which the linearity and coupling analyses then see. There are exactly two such
declared dependences: a follower load whose value depends on the current position
``x = X + u`` (a hydrostatic pressure on a deforming body), and a [`Robin`](@ref) value,
which is affine in the trace its natural condition works against (a convective face, an
elastic support).

Any prescription could be written as a function of ``(X, t)``; the other kinds exist
because the system can see inside them. A tabulated history declares its breakpoints
(where the step controller should land, since a kink smeared across a step loses accuracy
for rate-dependent materials) and that it is uniform in space (so that its shape can be
checked before anything is discretised). A [`SpatiallyVarying`](@ref) value declares that
it does not change in time, so that a tangent built from it can be kept from one step to
the next.
=#


"""
    AbstractPrescription

Supertype of the ways a boundary value can be prescribed.
"""
abstract type AbstractPrescription end


"""
    Constant(value)

XXXX The value `value`, everywhere on the region and at all times. Plain numbers, tuples and
vectors given as a value are constants.

# Fields
- `value::V`: the value: a number for a scalar, a tuple or vector for several components.
"""
struct Constant{V} <: AbstractPrescription
    value::V
end


"""
    Prescribed(f; breakpoints = (), current_position = false)

XXXX The value ``f(X, t)``, a function of the reference position and the time. A
function given
as a value is a `Prescribed` value without breakpoints.

With `current_position = true` the function is called as ``f(X, x, t)``, with ``x = X + u``
the current position. This is only allowed for follower loads (see
[`is_follower_quantity`](@ref)), whose dependence on the deformation is linearised with
them.

# Fields
- `f::F`: the function.
- `breakpoints::Tuple{Vararg{Float64}}`: the times at which ``f`` has a kink, where the step
  controller should land.
- `current_position::Bool`: whether ``f`` also depends on the current position.
"""
struct Prescribed{F} <: AbstractPrescription
    f::F
    breakpoints::Tuple{Vararg{Float64}}
    current_position::Bool
end

function Prescribed(f; breakpoints=(), current_position::Bool=false)
    # Breakpoints are kept sorted, so that the step controller can walk through them.
    sorted_breakpoints = Tuple(sort!(Float64[time for time in breakpoints]))
    prescription = Prescribed(f, sorted_breakpoints, current_position)
    return prescription
end


"""
    SpatiallyVarying(f)

XXXX The value ``f(X)``, a function of the reference position alone, constant in time. It is
what a function of ``(X, t)`` that ignores ``t`` would give, but it declares that it does
not change in time (see [`depends_on_time`](@ref)): a material parameter given this way
leaves an affine term's tangent the same at every step, so that it can be cached, whereas a
[`Prescribed`](@ref) parameter must be assumed to change it.

# Fields
- `f::F`: the function of the reference position ``X``.
"""
struct SpatiallyVarying{F} <: AbstractPrescription
    f::F
end


"""
    Tabulated(times, values)

XXXX A history that is piecewise linear in time and uniform in space: `values[i]` at
`times[i]`, interpolated linearly in between, and held at the first and last values
outside the table. A ramp is a table of two rows.

# Fields
- `times::Vector{Float64}`: the times of the rows, strictly increasing.
- `values::Vector{V}`: the value at each time.
"""
struct Tabulated{V} <: AbstractPrescription
    times::Vector{Float64}
    values::Vector{V}
end

function Tabulated(times, values)
    # We store the rows as vectors, whatever collections they were given in; the
    # verification checks that they are consistent.
    table = Tabulated(Float64[time for time in times], collect(values))
    return table
end


@doc raw"""
    NormalTangential(normal, tangential)

XXXX A [`Robin`](@ref) coefficient on the value trace of a vector field that distinguishes
the normal direction of a facet from its tangential ones. It stands for

```math
h = c_n \, n_0 \otimes n_0 + c_t \left( I - n_0 \otimes n_0 \right) ,
```

with ``n_0`` the lifted reference normal of the facet, so that a Robin value of it loads
``σ_Q \, \left( c_n \, (w \cdot n_0) \, n_0 + c_t \, (w - (w \cdot n_0) \, n_0) \right)
+ Q_0`` with ``w = v - v_\text{ref}`` (see [`normal_tangential_product`](@ref)). As for a
number, positive coefficients resist. The split involves both sides of the trace, so it
acts on every component of a traction measured per unit reference area, and it is not
changed by the sign convention: its normal part pairs ``u \cdot n_0`` with a load along
``n_0``, and the two would flip together.

An elastic support that resists penetration with stiffness ``k`` and lets the face slide is
`Robin(NormalTangential(k, 0.0))`; the viscous boundary of Lysmer and Kuhlemeyer (1969) is
`NormalTangential(ρ*c_p, ρ*c_s)` on the velocity.

# Fields
- `normal::Float64`: ``c_n``, the coefficient along the normal.
- `tangential::Float64`: ``c_t``, the coefficient across it.
"""
struct NormalTangential
    normal::Float64
    tangential::Float64
end


@doc raw"""
    normal_tangential_product(coefficient, n, w)

XXXX Return the [`NormalTangential`](@ref) coefficient `coefficient` applied to the vector
`w` on a facet with unit normal `n`,

```math
\left( c_n \, n \otimes n + c_t \, (I - n \otimes n) \right) w
= c_n \, w_n + c_t \, (w - w_n) , \qquad w_n = (n \cdot w) \, n .
```
"""
function normal_tangential_product(coefficient::NormalTangential, n::Vec, w::Vec)
    # The normal part of w, and what is left of it across the normal.
    w_n = (n ⋅ w)*n
    product = coefficient.normal*w_n + coefficient.tangential*(w - w_n)
    return product
end


"""
    Robin(coefficient; reference = 0.0, offset = 0.0)

XXXX A value affine in the trace it works against: the quantity of a natural condition is

```math
Q = σ_Q \\, h \\, (v - v_\\text{ref}) + Q_0,
```

with ``v`` the trace, ``h`` the coefficient, ``v_\\text{ref}`` the reference value, ``Q_0``
the offset, and ``σ_Q`` the [`residual_sign`](@ref) of the quantity loaded. This is a Robin
condition, as a *value* of a natural condition rather than a category of its own. The
coefficient is a constant, since it multiplies the unknown and so enters the tangent; the
reference and the offset are prescriptions of ``(X, t)``, since they only enter the
right-hand side.

The coefficient is physical: a positive coefficient resists a departure of the trace from
its reference, whatever the quantity. The factor ``σ_Q`` makes the contribution of the
value to the residual ``+h ∫ δv \\cdot (v - v_\\text{ref})`` for every quantity, so a
positive coefficient always adds a positive term to the tangent, and the user never
chooses its sign. A normal flux leaves the body (``σ_Q = +1``), so a convective face is
`Robin(h; reference = T_∞)`, giving ``q_n = h (T - T_∞)``; a traction acts on the body
(``σ_Q = -1``), so an elastic support of stiffness ``k`` is `Robin(k; reference = u_∞)`,
giving ``t = -k (u - u_∞)``. An imposed flux on a convective face is the offset, which
keeps the sign convention of its quantity.

The coefficient is a number, or, on the value trace of a vector field, a
[`NormalTangential`](@ref) coefficient that treats the normal and tangential directions
differently (an elastic support that resists sliding less than it resists penetration, or
the impedances of an absorbing boundary).

A Robin value with a number for its coefficient is evaluated by [`robin_value`](@ref),
which needs the quantity, rather than by [`prescribed_value`](@ref); one with a
`NormalTangential` coefficient needs the normal as well, so the kernels evaluate it.

# Fields
- `coefficient::C`: the coefficient ``h``, a `Float64` or a [`NormalTangential`](@ref).
- `reference::R`: the reference value, an [`AbstractPrescription`](@ref).
- `offset::O`: the offset, an [`AbstractPrescription`](@ref).
"""
struct Robin{
    C<:Union{Float64,NormalTangential},
    R<:AbstractPrescription,
    O<:AbstractPrescription,
} <: AbstractPrescription
    coefficient::C
    reference::R
    offset::O
end

Robin(coefficient::Real; reference=0.0, offset=0.0) =
    Robin(Float64(coefficient), prescription(reference), prescription(offset))

Robin(coefficient::NormalTangential; reference=0.0, offset=0.0) =
    Robin(coefficient, prescription(reference), prescription(offset))


"""
    coefficient_values(coefficient)

XXXX Return the numbers that make up the Robin coefficient `coefficient`: the number
itself, or the normal and tangential coefficients of a [`NormalTangential`](@ref) one.
"""
coefficient_values(coefficient::Float64) = (coefficient,)
coefficient_values(coefficient::NormalTangential) =
    (coefficient.normal, coefficient.tangential)


"""
    prescription(value)

XXXX Return the prescription that `value` names: a prescription is returned as it is, a
function is [`Prescribed`](@ref), and anything else is [`Constant`](@ref).
"""
prescription(value::AbstractPrescription) = value
prescription(f::Function) = Prescribed(f)
prescription(value) = Constant(value)


"""
    breakpoints(prescription)

XXXX Return the times at which `prescription` has a kink, sorted: the rows of a table, the
declared breakpoints of a function, and none for a constant.
"""
breakpoints(::Constant) = ()
breakpoints(::SpatiallyVarying) = ()
breakpoints(prescription::Prescribed) = prescription.breakpoints
breakpoints(table::Tabulated) = Tuple(table.times)
breakpoints(robin::Robin) =
    Tuple(sort!(union(collect(breakpoints(robin.reference)), breakpoints(robin.offset))))


"""
    depends_on_current_position(prescription)

XXXX Return `true` when `prescription` depends on the current position ``x = X + u``.
"""
depends_on_current_position(::AbstractPrescription) = false
depends_on_current_position(prescription::Prescribed) = prescription.current_position


"""
    depends_on_time(prescription)

XXXX Return `true` when `prescription` may change in time: a table does, and a function of
``(X, t)`` is assumed to (the system cannot see inside it), while a constant and a
[`SpatiallyVarying`](@ref) value do not.
"""
depends_on_time(::Constant) = false
depends_on_time(::SpatiallyVarying) = false
depends_on_time(::Prescribed) = true
depends_on_time(::Tabulated) = true
depends_on_time(robin::Robin) =
    depends_on_time(robin.reference) || depends_on_time(robin.offset)


"""
    depends_on_trace(prescription)

XXXX Return `true` when `prescription` depends on the trace its condition works
against, as a
[`Robin`](@ref) value does.
"""
depends_on_trace(::AbstractPrescription) = false
depends_on_trace(::Robin) = true


"""
    prescribed_value(prescription, X, t; x = X, trace = nothing)

XXXX Evaluate `prescription` at the reference position `X` and the time `t` (and, for a
value
that depends on them, the current position `x` and the value of the trace `trace`).
"""
prescribed_value(constant::Constant, X, t; x=X, trace=nothing) = constant.value
prescribed_value(varying::SpatiallyVarying, X, t; x=X, trace=nothing) = varying.f(X)

function prescribed_value(robin::Robin, X, t; x=X, trace=nothing)
    # The sign of a Robin value depends on the quantity it loads, which a prescription does
    # not know, so it is evaluated through `robin_value` instead.
    throw(
        ArgumentError(
            "a Robin value is evaluated with the quantity it loads, through robin_value, " *
                "since the sign that makes its coefficient resist depends on that quantity",
        ),
    )
end


"""
    robin_value(robin, quantity, X, t, trace; offset_factor = 1)

XXXX Evaluate the [`Robin`](@ref) value `robin` of a natural condition that prescribes the
boundary quantity `quantity`, at the reference position `X` and the time `t`, for the value
`trace` of the trace it works against:

```math
Q = σ_Q \\, h \\, (v - v_\\text{ref}) + f \\, Q_0,
```

entry by entry for tuples and vectors, with ``σ_Q`` the [`residual_sign`](@ref) of
`quantity`, so that a positive coefficient ``h`` resists, and ``f`` the `offset_factor`
that converts the offset from the user's sign convention into the internal one (see
[`convention_factor`](@ref)). The coefficient is physical, so only the offset is converted.
"""
function robin_value(
    robin::Robin{Float64},
    quantity::AbstractBoundaryQuantity,
    X,
    t,
    trace;
    offset_factor::Integer=1,
)
    # The reference and the offset are prescriptions of (X, t) alone.
    reference = prescribed_value(robin.reference, X, t)
    offset = prescribed_value(robin.offset, X, t)

    # σ_Q h, the coefficient with the sign that makes a positive h resist.
    σ_Q_h = robin_slope(robin, quantity)
    f = offset_factor

    # Q = σ_Q h (v - v_ref) + f Q_0, componentwise for tuples and vectors.
    value = map_entries(
        (v, v_ref, Q_0) -> σ_Q_h*(v - v_ref) + f*Q_0,
        trace,
        reference,
        offset,
    )
    return value
end


"""
    robin_slope(robin, quantity)

XXXX Return ``σ_Q \\, h``, the derivative of the [`Robin`](@ref) value `robin` with respect
to the trace it works against, for a natural condition that prescribes `quantity`: the
coefficient ``h`` with the [`residual_sign`](@ref) ``σ_Q`` of the quantity, which makes a
positive coefficient resist.
"""
robin_slope(robin::Robin{Float64}, quantity::AbstractBoundaryQuantity) =
    residual_sign(quantity)*robin.coefficient


"""
    map_entries(f, a, b, c)

XXXX Apply `f` entry by entry to `a`, `b` and `c`, which are all numbers, or all tuples or
vectors of the same length (a number given for `b` or `c` applies to every entry).
"""
map_entries(f, a::Number, b::Number, c::Number) = f(a, b, c)
map_entries(f, a::Tuple, b, c) = ntuple(i -> f(a[i], entry(b, i), entry(c, i)), length(a))
map_entries(f, a::AbstractVector, b, c) =
    [f(a[i], entry(b, i), entry(c, i)) for i in eachindex(a)]


"""
    entry(value, i)

XXXX Return entry `i` of `value`, or `value` itself when it is a number.
"""
entry(value::Number, i) = value
entry(value, i) = value[i]

function prescribed_value(prescription::Prescribed, X, t; x=X, trace=nothing)
    # A value that depends on the current position is given it as a second argument.
    if prescription.current_position
        return prescription.f(X, x, t)
    else
        return prescription.f(X, t)
    end
end

function prescribed_value(table::Tabulated, X, t; x=X, trace=nothing)
    times = table.times
    values = table.values

    # Outside the table the history is held at its first or last value.
    if t <= first(times)
        return first(values)
    elseif t >= last(times)
        return last(values)
    end

    # Inside, we interpolate linearly between the two rows that bracket t.
    upper = searchsortedfirst(times, t)
    lower = upper - 1
    θ = (t - times[lower])/(times[upper] - times[lower])
    value = interpolate_rows(values[lower], values[upper], θ)
    return value
end


"""
    interpolate_rows(a, b, θ)

XXXX Return ``(1 - θ) a + θ b`` for two rows of a table, componentwise for tuples.
"""
interpolate_rows(a::Number, b::Number, θ) = (1 - θ)*a + θ*b
interpolate_rows(a::Tuple, b::Tuple, θ) = map((ai, bi) -> (1 - θ)*ai + θ*bi, a, b)
interpolate_rows(a::AbstractVector, b::AbstractVector, θ) = @. (1 - θ)*a + θ*b


"""
    table_issues(table)

XXXX Return a message for every way in which `table` is malformed: no rows, a different
number
of times and values, or times that do not strictly increase.
"""
function table_issues(table::Tabulated)
    messages = String[]

    # A table needs at least one row, and as many values as times.
    if isempty(table.times)
        push!(messages, "has no rows")
    end
    if length(table.times) != length(table.values)
        push!(
            messages,
            "has $(length(table.times)) times but $(length(table.values)) values",
        )
    end

    # Interpolation needs the times in strictly increasing order.
    if !all(i -> table.times[i] < table.times[i+1], 1:(length(table.times)-1))
        push!(messages, "has times that do not strictly increase")
    end
    return messages
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Value shapes -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractValueShape

Supertype of the shapes a prescribed value can be required to have.
"""
abstract type AbstractValueShape end


"""
    ScalarValue()

XXXX A single number.
"""
struct ScalarValue <: AbstractValueShape end


"""
    VectorValue(length)

XXXX A tuple or vector of numbers, of length `length` when that is known without the spatial
dimension, and of any length otherwise.

# Fields
- `length::Union{Int,Nothing}`: the required length, or `nothing`.
"""
struct VectorValue <: AbstractValueShape
    length::Union{Int,Nothing}
end


"""
    TensorValue()

XXXX A second-order tensor, given as a matrix or as a tuple or vector of its
components, of a
size that depends on the spatial dimension.
"""
struct TensorValue <: AbstractValueShape end


"""
    UnknownShape()

XXXX A shape that cannot be checked before the mesh is known (for example the value of a
tensor field).
"""
struct UnknownShape <: AbstractValueShape end


"""
    fits_shape(value, shape)

XXXX Return `true` when the constant `value` has the shape `shape`. A single number fits a
vector of length one, since one selected component is often written as a number.
"""
fits_shape(value, ::UnknownShape) = true
fits_shape(value, ::ScalarValue) = value isa Real
fits_shape(value, ::VectorValue) = false

function fits_shape(value::Union{Tuple,AbstractVector}, shape::VectorValue)
    # Every entry must be a number, and the length must match when it is known.
    entries_are_numbers = all(entry -> entry isa Real, value)
    length_matches = shape.length === nothing || length(value) == shape.length
    return entries_are_numbers && length_matches
end

fits_shape(value::Real, shape::VectorValue) = shape.length == 1
fits_shape(value, ::TensorValue) = false
fits_shape(value::AbstractMatrix, ::TensorValue) = all(entry -> entry isa Real, value)
fits_shape(value::Union{Tuple,AbstractVector}, ::TensorValue) =
    all(entry -> entry isa Real, value)


"""
    shape_label(shape)

XXXX Return a description of `shape` for messages.
"""
shape_label(::ScalarValue) = "a number"
shape_label(shape::VectorValue) =
    shape.length === nothing ? "a tuple of numbers" : "a tuple of $(shape.length) numbers"
shape_label(::TensorValue) = "a tensor (a matrix, or a tuple of its components)"
shape_label(::UnknownShape) = "a value"


"""
    prescription_shape_issues(prescription, shape)

XXXX Return a message for every value of `prescription` that does not have the shape
`shape`,
and for every way a table is malformed. A function is checked at compile time, when it can
be evaluated on the region.
"""
prescription_shape_issues(::Prescribed, ::AbstractValueShape) = String[]

function prescription_shape_issues(constant::Constant, shape::AbstractValueShape)
    messages = String[]
    if !fits_shape(constant.value, shape)
        push!(messages, "has value $(constant.value), but needs $(shape_label(shape))")
    end
    return messages
end

function prescription_shape_issues(robin::Robin, shape::AbstractValueShape)
    messages = String[]

    # The coefficient multiplies the unknown, so it must be finite.
    if !all(isfinite, coefficient_values(robin.coefficient))
        push!(messages, "has a Robin coefficient that is not finite")
    end

    # The reference has the shape of the trace and the offset that of the quantity, which
    # agree for a conjugate pair; neither may itself depend on the solution.
    for (name, part) in (("reference", robin.reference), ("offset", robin.offset))
        for issue in prescription_shape_issues(part, shape)
            push!(messages, "has a Robin $name that " * issue)
        end
        if depends_on_trace(part) || depends_on_current_position(part)
            push!(messages, "has a Robin $name that depends on the solution")
        end
    end
    return messages
end

function prescription_shape_issues(table::Tabulated, shape::AbstractValueShape)
    # A table must be well formed, and every row must have the shape.
    messages = table_issues(table)
    for value in table.values
        if !fits_shape(value, shape)
            push!(messages, "has row $value, but needs $(shape_label(shape))")
        end
    end
    return messages
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------ Values that read the solution --------------------------- #
# ---------------------------------------------------------------------------------------- #

#=
YYYY
Two prescriptions of an essential condition are not functions of ``(X, t)`` alone. A
`Hold()` is the value the condition's key has when its phase starts, read once from the
committed solution. A `PrescribedRate` gives a time derivative of the value, which the
integrator of the unknown it constrains turns into a value at every step (``x_{n+1} = (f -
h_n)/a_k``, see the time-integration design page). Both are resolved by the constraint
handler with the history of the field; neither has a value that `prescribed_value` can
give.
=#


"""
    Hold()

XXXX The value of a key at the start of its phase: the value of the trace there, read once
from the committed solution when the phase starts, and held for the rest of the phase. It
makes a key continuous across a change of phase (a face displaced under control, then held
where it was while another face is loaded). Only an essential condition may be held so
far; a held load needs the reaction of the previous phase.
"""
struct Hold <: AbstractPrescription end


"""
    PrescribedRate(f; order = 1, initial, initial_rate = nothing)

XXXX A time derivative of order `order` (1 or 2) of the value of an essential condition,
``\\dot{v} = f(X, t)`` or ``\\ddot{v} = f(X, t)``, integrated by the integrator of the field
it constrains. `f` is any prescription (a number, a tuple, a function of ``(X, t)``, a
table).

`initial` is the value at the start of the phase, and `initial_rate` (required for order 2,
refused for order 1) the rate there; either may be `Hold()`, which keeps what the committed
solution has, and either is written into the history of the field when the phase starts.

# Fields
- `rate::F`: the prescription of the derivative.
- `order::Int`: its order.
- `initial::I`: the value at the start of the phase, an [`AbstractPrescription`](@ref).
- `initial_rate::R`: the rate at the start of the phase, or `nothing` for order 1.
"""
struct PrescribedRate{F<:AbstractPrescription,I<:AbstractPrescription,R} <: AbstractPrescription
    rate::F
    order::Int
    initial::I
    initial_rate::R
end

function PrescribedRate(f; order::Integer=1, initial, initial_rate=nothing)
    if !(order in (1, 2))
        throw(ArgumentError("a PrescribedRate has order 1 or 2, got $order"))
    end
    if order == 2 && initial_rate === nothing
        throw(
            ArgumentError(
                "a PrescribedRate of order 2 needs initial_rate, the rate at the start " *
                    "of its phase (Hold() keeps the committed one)",
            ),
        )
    elseif order == 1 && initial_rate !== nothing
        throw(
            ArgumentError(
                "a PrescribedRate of order 1 takes no initial_rate: its rate is " *
                    "prescribed from the start",
            ),
        )
    end
    rate_value = initial_rate === nothing ? nothing : prescription(initial_rate)
    return PrescribedRate(prescription(f), Int(order), prescription(initial), rate_value)
end

breakpoints(::Hold) = ()
breakpoints(rate::PrescribedRate) = breakpoints(rate.rate)

# A held value is constant for its phase; a prescribed rate changes the value it governs.
depends_on_time(::Hold) = false
depends_on_time(::PrescribedRate) = true

function prescribed_value(::Hold, X, t; x=X, trace=nothing)
    throw(
        ArgumentError(
            "Hold() is read from the committed solution when its phase starts, and has " *
                "no value of its own",
        ),
    )
end

function prescribed_value(::PrescribedRate, X, t; x=X, trace=nothing)
    throw(
        ArgumentError(
            "a PrescribedRate is integrated by the integrator of the field it constrains, " *
                "and has no value of its own; its rate is prescribed_value(rate.rate, X, t)",
        ),
    )
end

prescription_shape_issues(::Hold, ::AbstractValueShape) = String[]

function prescription_shape_issues(rate::PrescribedRate, shape::AbstractValueShape)
    # The rate, the initial value and the initial rate all have the shape of the value.
    messages = ["has a rate that " * issue for issue in prescription_shape_issues(rate.rate, shape)]
    for issue in prescription_shape_issues(rate.initial, shape)
        push!(messages, "has an initial value that " * issue)
    end
    if rate.initial_rate !== nothing
        for issue in prescription_shape_issues(rate.initial_rate, shape)
            push!(messages, "has an initial rate that " * issue)
        end
    end
    if rate.rate isa Union{Hold,PrescribedRate} || rate.initial isa PrescribedRate ||
        rate.initial_rate isa PrescribedRate
        push!(messages, "nests a Hold() or a PrescribedRate where a value is needed")
    end
    return messages
end


"""
    reads_solution(prescription)

XXXX Return `true` when `prescription` is resolved from the solution or its history rather
than from ``(X, t)`` alone: a [`Hold`](@ref) or a [`PrescribedRate`](@ref).
"""
reads_solution(::AbstractPrescription) = false
reads_solution(::Union{Hold,PrescribedRate}) = true
