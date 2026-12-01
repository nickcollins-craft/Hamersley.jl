#=
YYYY
Time steps.

A law integrates its own internal variables over a step, and needs to know which step: its
length, always, and its start, for parameters that depend on time (ageing, curing). Passing
the step as one object rather than a bare length means that what a law is told about the
step can grow (the stage of a multistage scheme, say) without changing the signature of
every law.
=#


"""
    TimeStep(; t_n, dt)
    TimeStep(t_n, Δt)

XXXX A step of an analysis, from ``t_n`` to ``t_{n+1} = t_n + Δt``. The length is
positive even
in a quasi-static analysis, where time is a loading parameter.

# Fields
- `t_n::T`: the time at the start of the step.
- `Δt::T`: the length of the step.
"""
struct TimeStep{T<:Real}
    t_n::T
    Δt::T

    function TimeStep{T}(t_n::T, Δt::T) where {T<:Real}
        # A step must start at a finite time and move forward by a finite amount.
        if !isfinite(t_n)
            throw(ArgumentError("a time step must start at a finite time, got t_n = $t_n"))
        end
        if !(isfinite(Δt) && Δt > zero(Δt))
            throw(ArgumentError(
                "a time step must have a finite positive length, got Δt = $Δt",
            ))
        end
        return new{T}(t_n, Δt)
    end
end


function TimeStep(t_n::Real, Δt::Real)
    # We promote the two times to a common type so that the struct is concrete.
    start, span = promote(t_n, Δt)
    step = TimeStep{typeof(start)}(start, span)
    return step
end

TimeStep(; t_n::Real, dt::Real) = TimeStep(t_n, dt)


"""
    start_time(step)

XXXX Return the time ``t_n`` at the start of `step`.
"""
start_time(step::TimeStep) = step.t_n


"""
    end_time(step)

XXXX Return the time ``t_{n+1} = t_n + Δt`` at the end of `step`.
"""
end_time(step::TimeStep) = step.t_n + step.Δt


"""
    step_length(step)

XXXX Return the length ``Δt`` of `step`.
"""
step_length(step::TimeStep) = step.Δt
