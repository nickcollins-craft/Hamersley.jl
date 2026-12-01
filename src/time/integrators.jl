#=
YYYY
Time integrators.

A `Rate` vertex in a formulation is an ordinary input to the laws that consume it. What
relates the rate to the unknowns of the current step is the time integrator: nearly every
implicit scheme writes ``\dot{x}_{n+1} = a \, x_{n+1} + (\text{history})``, and the factor
``a = ∂\dot{x}/∂x_{n+1}`` is all the linearisation needs from it. Keeping that factor here,
rather than in the laws, means that the same law works with any integrator, in a steady
solve, or in an explicit scheme.

Integrators are assigned per field (`Problem(; time_integration = (u = Newmark(…), T =
BackwardEuler()))`), because the natural scheme differs between fields: a displacement
with inertia wants a second-order scheme, a temperature a first-order one. A `Rate` takes
the integrator of the fields beneath it, and the formulation verification checks that the
choice is unambiguous and that the integrator defines the order of the rate.
=#


"""
    AbstractTimeIntegrator

Supertype of time integrators.
"""
abstract type AbstractTimeIntegrator end


"""
    QuasiStatic()

XXXX No time integration: rates vanish, and so does their contribution to the tangent.
"""
struct QuasiStatic <: AbstractTimeIntegrator end


"""
    BackwardEuler()

XXXX The backward Euler scheme, ``\\dot{x}_{n+1} = (x_{n+1} - x_n)/Δt``.
"""
struct BackwardEuler <: AbstractTimeIntegrator end


"""
    Newmark(; beta, gamma)

XXXX The Newmark scheme for second-order problems.

# Fields
- `β::T`: the Newmark parameter ``β`` (``1/4`` for the average-acceleration rule).
- `γ::T`: the Newmark parameter ``γ`` (``1/2`` for the average-acceleration rule).

# References
Newmark, N. M. (1959), A method of computation for structural dynamics, *Journal of the
Engineering Mechanics Division* 85(3), 67–94.
"""
struct Newmark{T<:Real} <: AbstractTimeIntegrator
    β::T
    γ::T
end


function Newmark(; beta::Real, gamma::Real)
    # We promote the two parameters to a common type so that the struct is concrete.
    β, γ = promote(beta, gamma)
    integrator = Newmark(β, γ)
    return integrator
end


"""
    rate_factor(integrator, order, Δt)

XXXX Return the factor ``a = ∂x^{(k)}_{n+1} / ∂x_{n+1}`` relating the time derivative of order
`order` (``k = 1`` or ``2``) to the current value under `integrator` with time step `Δt`.

| Integrator       | ``k = 1``          | ``k = 2``             |
|------------------|--------------------|-----------------------|
| `QuasiStatic`    | ``0``              | ``0``                 |
| `BackwardEuler`  | ``1/Δt``           | not defined           |
| `Newmark(β, γ)`  | ``γ/(β Δt)``       | ``1/(β Δt^2)``        |
"""
function rate_factor(::QuasiStatic, order::Integer, Δt::Real)
    # Rates vanish in a quasi-static solve, whatever their order.
    a = zero(Δt)
    return a
end

function rate_factor(::BackwardEuler, order::Integer, Δt::Real)
    if order == 1
        # ∂u̇/∂u = 1/Δt
        a = 1/Δt
        return a
    else
        throw(
            ArgumentError(
                "BackwardEuler only defines first-order rates, please choose from: " *
                    "Newmark(beta = …, gamma = …) for second-order rates",
            ),
        )
    end
end

function rate_factor(integrator::Newmark, order::Integer, Δt::Real)
    β = integrator.β
    γ = integrator.γ
    if order == 1
        # ∂u̇/∂u = γ/(βΔt)
        a = γ/(β*Δt)
        return a
    elseif order == 2
        # ∂ü/∂u = 1/(βΔt²)
        a = 1/(β*Δt^2)
        return a
    else
        throw(ArgumentError("Newmark defines rates of order 1 and 2, got $order"))
    end
end


"""
    max_order(integrator)

XXXX Return the highest order of time derivative that `integrator` defines: 1 for
`BackwardEuler`, 2 for `Newmark`. `QuasiStatic` defines every order a `Rate` may take,
since its rates all vanish.
"""
max_order(::QuasiStatic) = 2
max_order(::BackwardEuler) = 1
max_order(::Newmark) = 2


"""
    history_levels(integrator)

XXXX Return the orders of the time derivatives, at the start of the step, that `integrator`
needs in order to integrate a quantity: none for `QuasiStatic`, the value (order 0) for
`BackwardEuler`, and the value, rate and second rate (orders 0, 1 and 2) for `Newmark`.
"""
history_levels(::QuasiStatic) = Int[]
history_levels(::BackwardEuler) = [0]
history_levels(::Newmark) = [0, 1, 2]


"""
    integrator_label(integrator)

XXXX Return a short description of `integrator`, for messages and reports.
"""
integrator_label(::QuasiStatic) = "QuasiStatic()"
integrator_label(::BackwardEuler) = "BackwardEuler()"
integrator_label(integrator::Newmark) =
    "Newmark(beta = $(integrator.β), gamma = $(integrator.γ))"


# ---------------------------------------------------------------------------------------- #
# ------------------------------- Rates, predictors, history ----------------------------- #
# ---------------------------------------------------------------------------------------- #

#=
The functions below work on the history of one quantity: `levels[k + 1]` is its time
derivative of order ``k`` at the start of the step, ``t_n``, for the orders the integrator
keeps (see `history_levels`), and possibly more (a rate at ``t_n`` that a `Previous`
reads). The quantity may be a number, a tensor or a vector of degrees of freedom: the
arithmetic is the same.
=#


"""
    rate(integrator, order, x, levels, step)

XXXX Return `(value, factor)`: the time derivative of order `order` at the end of `step` of a
quantity whose value there is `x` and whose history is `levels`, and the factor
``a = ∂x^{(k)}_{n+1}/∂x_{n+1}`` (see [`rate_factor`](@ref)).

- `QuasiStatic`: every rate is 0.
- `BackwardEuler`: ``\\dot{x}_{n+1} = (x - x_n)/Δt``; no second rate.
- `Newmark(β, γ)`: ``\\ddot{x}_{n+1} = (x - x_n - Δt \\dot{x}_n - Δt^2 (1/2 - β)
  \\ddot{x}_n)/(β Δt^2)`` and ``\\dot{x}_{n+1} = \\dot{x}_n + Δt ((1 - γ) \\ddot{x}_n +
  γ \\ddot{x}_{n+1})``.
"""
function rate(::QuasiStatic, order::Integer, x, levels, step::TimeStep)
    factor = rate_factor(QuasiStatic(), order, step.Δt)
    return (zero(x), factor)
end

function rate(integrator::BackwardEuler, order::Integer, x, levels, step::TimeStep)
    # The factor also rejects the orders backward Euler does not define.
    factor = rate_factor(integrator, order, step.Δt)
    value = (x - levels[1]) / step.Δt
    return (value, factor)
end

function rate(integrator::Newmark, order::Integer, x, levels, step::TimeStep)
    factor = rate_factor(integrator, order, step.Δt)
    β, γ, Δt = integrator.β, integrator.γ, step.Δt
    x_n, v_n, a_n = levels[1], levels[2], levels[3]
    acceleration = (x - x_n - Δt * v_n - Δt^2 * (1 / 2 - β) * a_n) / (β * Δt^2)
    if order == 2
        return (acceleration, factor)
    else
        velocity = v_n + Δt * ((1 - γ) * a_n + γ * acceleration)
        return (velocity, factor)
    end
end


"""
    predictor!(x, integrator, levels, step)

XXXX Overwrite `x` with the initial guess of the value at the end of `step` from the history
`levels`: the value at the start of the step for `QuasiStatic` and `BackwardEuler`, and
for `Newmark` the motion that keeps the acceleration of the start of the step,
``x_n + Δt \\dot{x}_n + Δt^2 \\ddot{x}_n / 2``. The guess only decides where Newton's
method starts, not where it converges.
"""
function predictor!(
    x::AbstractVector,
    ::Union{QuasiStatic,BackwardEuler},
    levels::AbstractVector,
    ::TimeStep,
)
    x .= levels[1]
    return x
end

function predictor!(x::AbstractVector, ::Newmark, levels::AbstractVector, step::TimeStep)
    Δt = step.Δt
    x .= levels[1] .+ Δt .* levels[2] .+ (Δt^2 / 2) .* levels[3]
    return x
end


"""
    update_history!(integrator, levels, x, step)

XXXX Overwrite the history `levels` with that of the start of the next step, from the converged
value `x` at the end of `step`: the value itself, and every rate that `levels` keeps,
computed with [`rate`](@ref) from the old history before any of it is overwritten.
"""
function update_history!(
    integrator::AbstractTimeIntegrator,
    levels::AbstractVector{<:AbstractVector},
    x::AbstractVector,
    step::TimeStep,
)
    orders = 1:(length(levels) - 1)
    new_rates = [first(rate(integrator, order, x, levels, step)) for order in orders]
    levels[1] .= x
    for order in orders
        levels[order + 1] .= new_rates[order]
    end
    return levels
end
