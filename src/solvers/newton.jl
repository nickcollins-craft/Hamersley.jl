#=
Newton's method, and the choice of solver strategy.

There is one residual-and-tangent path for every problem. A linear problem is not a
separate assembly path: it is one Newton step from the predictor with a cached
factorisation, which is exact because the residual is affine. What a solver strategy
decides is which tangent blocks to use (all of them for full Newton, only the diagonal
ones for a staggered multiphysics scheme) and whether to reuse a factorisation.
=#


"""
    AbstractSolverStrategy

Supertype of global solution strategies.
"""
abstract type AbstractSolverStrategy end


"""
    AbstractBlockSelection

Supertype of choices of which tangent blocks a strategy assembles and uses. What the graph
can differentiate is kept separate from which blocks a solver actually uses.
"""
abstract type AbstractBlockSelection end


"""
    FullTangent()

Use every block of the tangent: full Newton.
"""
struct FullTangent <: AbstractBlockSelection end


"""
    BlockDiagonalTangent()

Use only the diagonal blocks (each equation differentiated with respect to its own test
field), as a staggered multiphysics scheme does.
"""
struct BlockDiagonalTangent <: AbstractBlockSelection end


"""
    AbstractNonlocalTangent

Supertype of the choices of how the tangent of a nonlocal average is treated.
"""
abstract type AbstractNonlocalTangent end


"""
    NonlocalTangent()

Keep the blocks that a nonlocal average adds to the tangent, coupling every pair of cells
within its interaction radius: the exact tangent, with quadratic convergence but a denser
matrix (see [`interacting_cells`](@ref)). A cached factorisation of an affine nonlocal
problem must use it, since its single back-substitution is only exact with the exact
tangent.
"""
struct NonlocalTangent <: AbstractNonlocalTangent end


"""
    LocalTangent()

Drop the blocks that nonlocal averages add, keeping each cell's own: a cheaper, sparser
tangent, at the cost of linear convergence.
"""
struct LocalTangent <: AbstractNonlocalTangent end


"""
    NewtonStrategy(; relative_tolerance, absolute_tolerance, maximum_iterations,
                     block_selection = FullTangent(), nonlocal_tangent = NonlocalTangent(),
                     lag_tolerance = relative_tolerance)

Newton's method on the global residual.

# Fields
- `relative_tolerance::T`: convergence tolerance on the residual norm relative to its
  initial value.
- `absolute_tolerance::T`: convergence tolerance on the residual norm itself.
- `maximum_iterations::Int`: the iteration limit before the step is cut back.
- `block_selection::B`: which tangent blocks to use.
- `nonlocal_tangent::N`: how the tangent of nonlocal averages is treated (it has no effect
  on a problem without them).
- `lag_tolerance::T`: for a problem that averages lagged state (see [`StateOf`](@ref)),
  the tolerance on the change of the averaged state between iterations, relative to its
  size. The residual alone does not show that the lagged coupling has converged, since it
  is computed with the state of the previous iteration; the step converges only when both
  tests pass.
"""
struct NewtonStrategy{
    T<:Real,
    B<:AbstractBlockSelection,
    N<:AbstractNonlocalTangent,
} <: AbstractSolverStrategy
    relative_tolerance::T
    absolute_tolerance::T
    maximum_iterations::Int
    block_selection::B
    nonlocal_tangent::N
    lag_tolerance::T
end


function NewtonStrategy(;
    relative_tolerance::Real,
    absolute_tolerance::Real,
    maximum_iterations::Integer,
    block_selection::AbstractBlockSelection=FullTangent(),
    nonlocal_tangent::AbstractNonlocalTangent=NonlocalTangent(),
    lag_tolerance::Real=relative_tolerance,
)
    # We promote the tolerances to a common type so that the struct is concrete.
    relative, absolute, lag = promote(relative_tolerance, absolute_tolerance, lag_tolerance)
    strategy = NewtonStrategy(
        relative,
        absolute,
        Int(maximum_iterations),
        block_selection,
        nonlocal_tangent,
        lag,
    )
    return strategy
end


"""
    solve_step!(state, strategy, compiled, step)

Advance the [`StepState`](@ref) `state` over the [`TimeStep`](@ref) `step` with
`strategy`: begin the step, iterate until convergence (rolling back and reporting failure
otherwise), and commit.
"""
function solve_step!(
    state::StepState,
    strategy::AbstractSolverStrategy,
    compiled::CompiledProblem,
    step::TimeStep,
)
    not_yet_implemented("$(nameof(typeof(strategy))) steps")
    return nothing
end


"""
    default_strategy(problem; relative_tolerance, absolute_tolerance, maximum_iterations)
    default_strategy(problem, phase; relative_tolerance, absolute_tolerance,
                     maximum_iterations)

Return the default solver strategy for `problem` (in every phase, or in the one phase
`phase`, a name or a position): a cached factorisation if its residual is affine, and full
Newton otherwise, or whenever the problem is declared `linear = false`. Choosing per phase
lets a phase without follower loads keep a cached factorisation; a change of phase
refreshes the factorisation in any case, since it changes the constrained set.

The two claims a user can make are treated differently. `linear = true` could be wrong, so
the formulation verification checks it against the structure. `linear = false` is always
safe, since Newton's method on an affine residual converges in one iteration, so it is
honoured without question: it is the way to opt out of the cached factorisation (for
example to keep a convergence check while debugging a law that declares itself affine).
"""
default_strategy(problem::Problem; tolerances...) =
    strategy_for(problem, is_affine(problem); tolerances...)

default_strategy(problem::Problem, phase; tolerances...) =
    strategy_for(problem, is_affine(problem, phase); tolerances...)


"""
    strategy_for(problem, affine; relative_tolerance, absolute_tolerance,
                 maximum_iterations)

Return a cached factorisation when `affine` is `true` and `problem` is not declared
nonlinear, and full Newton with the given tolerances otherwise.
"""
function strategy_for(
    problem::Problem,
    affine::Bool;
    relative_tolerance::Real=1e-10,
    absolute_tolerance::Real=1e-12,
    maximum_iterations::Integer=25,
)
    # A claim of nonlinearity is an opt-out and always wins; a claim of linearity has been
    # checked by the formulation verification, so the structure alone decides the rest.
    use_cached_factorisation = problem.linear !== false && affine
    if use_cached_factorisation
        return CachedFactorisationStrategy()
    else
        strategy = NewtonStrategy(;
            relative_tolerance=relative_tolerance,
            absolute_tolerance=absolute_tolerance,
            maximum_iterations=maximum_iterations,
        )
        return strategy
    end
end
