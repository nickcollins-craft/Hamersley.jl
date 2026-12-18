# Time integration: design

This page describes the design as a whole. What of it is not yet built is listed in
`TODO.md`.

What `CompiledProblem` stores between steps depends on the answers here. The question this
page answers is: while a step from ``t_n`` to ``t_{n+1}`` is being solved, what is every
value that the assembly reads, who may change it, and is it differentiated?

## The earlier design, and where it stopped

Before this design, the time integrator was a single number. A `Rate` vertex is an ordinary
input to the laws that read it, and `rate_factor(integrator, order, Δt)` supplied the factor
``a = ∂x^{(k)}_{n+1}/∂x_{n+1}`` that the linearisation needs, on the understanding that
every implicit scheme writes

```math
x^{(k)}_{n+1} = a \, x_{n+1} + h_n ,
```

with ``h_n`` built from history. Laws saw the converged state of the previous step and
``Δt``, and differentiated with respect to their current-step inputs only. That separation
is right and is kept: the same law works with any integrator, and the integrator never
appears in the material library.

What was missing was everything except ``a``:

1. **Nothing defined or stored ``h_n``.** Newmark needs ``u_n``, ``v_n`` and ``a_n`` per
degree of freedom, BDF2 needs ``x_{n-1}``, and `solve_step!` overwrote the solution, so not
even ``x_n`` survived a cut-back. 2. **The rate of a derived quantity needs history at
quadrature points.** ``\dot{J}_{n+1} ≈ (J_{n+1} - J_n)/Δt`` needs ``J_n`` at every point,
but only law state was stored there, and the graph did not report which vertices need a
previous value. 3. **Rates were assumed to be evaluated at ``t_{n+1}``.** HHT-α and
generalised-α assemble the residual at blended points, ``x_{n+α_f} = (1 - α_f) x_n + α_f
x_{n+1}``, so a law's input is not ``x_{n+1}`` and its derivative with respect to it is not
1. 4. **The integrator belonged to nothing.** `Problem` had no integrator, and `rate_factor`
dispatched on the order of the derivative, not on the field. Displacement under Newmark with
temperature under backward Euler is the ordinary thermomechanical choice, but
`Rate(Value(:T))` under Newmark would silently receive the velocity factor ``γ/(β Δt)`` of a
second-order field. 5. **Two of the three roles a value can play had no name.** The
`old`/`new` pair of `QuadratureState` separated the converged step from the current iterate,
but the averaged state that `StateOf` reads (fixed while the points update, refreshed every
iteration) had to be read in the first assembly pass before the third pass overwrote it, so
its correctness rested on the order of the passes. A field frozen for a whole sub-solve of a
staggered scheme had nowhere to live at all.

## Three roles

Every value read while solving the step from ``t_n`` to ``t_{n+1}`` has exactly one of three
roles.

| Role | Lifetime | Differentiated | Written by |
| --- | --- | --- | --- |
| **history** | the whole step | never | `commit!`, between steps |
| **iterate** | one Newton iteration | yes | the Newton update, and laws |
| **lagged** | one outer pass | never | strategy refresh |

- **History** is the converged past: the solution of every field at ``t_n`` and whatever
derivatives or earlier levels its integrator keeps, the internal state of every law at
``t_n``, the element-local unknowns at ``t_n``, and the previous values of the derived
vertices that the graph asks for (below). It is read-only for the whole step, so a cut-back
never has to restore it.
- **The iterate** is what Newton replaces: the solution at ``t_{n+1}``, the law state that
the current solution implies, and the element-local unknowns. Every derivative in the
tangent is taken with respect to the iterate, and only the iterate.
- **Lagged values** are held fixed while the iterate changes, and refreshed by a loop
outside it: the stored averages and lagged state of an integral nonlocal model (refreshed
every iteration), or the fields of the other groups in a staggered scheme (refreshed every
sub-solve). They are not differentiated, so a lag always costs the exact tangent, and they
are never committed, since they are copies of the iterate.

The roles answer the questions a solver has to ask of a value: whether a cut-back must
restore it (the iterate only), whether a convergence test must watch it (the iterate and,
through `lag_tolerance`, the lagged values), and whether the tangent sees it (the iterate
only).

## In the graph

The iterate is the default: every vertex reads the current iterate unless it says otherwise.
Two vertices say otherwise.

- **`Previous(vertex)`** is the value of `vertex` at ``t_n``. It depends on no
field of the iterate, so its derivative is zero and the chain rule stops there. It is how a
term is treated explicitly (an IMEX scheme evaluating a coupling at ``t_n``), and
`Previous(Rate(vertex))` is the rate ``\dot{x}_n``. Only one step back can be named:
`Previous(Previous(…))` is rejected, since older levels belong to the integrator. The
verification rejects a previous value on the test side, and one of a vertex that depends on
no field.
- YYYY **History requirements** are read off the graph by `history_requirements(problem)`,
which is what the compile step allocates. Every field keeps its value at ``t_n`` and the
orders its integrator needs (`history_levels`: none for `Steady`, those of its rate scheme
for `QuasiStatic`, 0 for `BackwardEuler`, 0 to 2 for `Newmark`). A `Rate` needs its vertex at the levels of the
integrator that integrates it, and a `Previous` its vertex's value (or, around a rate, that
order). Where the history lives depends on the vertex:
  - a vertex built from the fields by operators alone (`is_kinematic`) has its value at
    ``t_n`` rebuilt from the fields' values, even when it is nonlinear;
  - its rates also come from the fields' histories when it is affine and every field
    beneath it has the integrator that integrates it, because an integrator's update
    commutes with an affine map; the orders it needs are added to those fields;
  - anything else (law outputs, averages, a nonlinear strain whose own rate is
    integrated, a kinematic quantity integrated by one of several fields' integrators) is
    a `PointHistory`, stored at the quadrature points.

`explain(problem)` lists the result. This closes the second gap above.
- **`StateOf(closure, variable)`** is a lagged value refreshed every iteration. The runtime
copies the state into the lagged store when an iteration starts, so that the first pass
reads a snapshot instead of depending on running before the third pass writes.

A frozen partner field in a staggered scheme is deliberately **not** written in the graph.
Whether to stagger is a choice of solution strategy, not of formulation, in the same way
that the choice of tangent blocks already is (see the Linearisation section of the
Architecture page): the same problem can be solved monolithically or staggered, and must not
need rewriting to switch. A `StaggeredStrategy` (below) puts the other groups' fields in the
lagged store instead.

## Storage

The three roles are one object (in `state/step_state.jl`), replacing the `old`/`new` pairs
of `QuadratureState` and `ElementLocalState`. `StepState(problem, grid)` builds it, at its
initial value: zero solution and rates, and every law at its initial state.

```julia
struct StepState
    groups::Vector{IntegrationGroup}  # where point data lives
    points::Vector{GroupPoints}       # each group's cells (or facets) and points
    bindings::Vector{ConstitutiveClosure}    # the laws with state
    state_points::Dict{StateKey,GroupPoints}  # where each law's state is stored
    history::StepHistory              # read-only during the step
    iterate::StepIterate              # replaced by Newton, discarded on a cut-back
    lagged::StepLagged                # refreshed every iteration, never committed
end
```

Law states are stored per integration group (see the quadrature and assembly design page),
keyed by `(group, binding)`, at the points of only the cells or facets that the terms
reading the binding cover. Each field's history is held over its own degrees of freedom,
from a degree-of-freedom handler built per subdomain.

- `history`: per field, the levels its integrator keeps (``(x_n, \dot{x}_n, \ddot{x}_n)``
for Newmark, ``(x_n, x_{n-1})`` for BDF2, ``x_n`` for backward Euler); per quadrature point,
the law state at ``t_n`` and the stored previous values of derived vertices; per element,
the element-local unknowns at ``t_n``.
- `iterate`: the solution vector, the law state per quadrature point, and the
element-local unknowns.
- `lagged`: the stored average inputs and averages, the `StateOf` snapshot, and the frozen
fields of a staggered sub-solve.

Kernels receive `history` through a read-only view (`ReadOnlyArray`), so that writing to it
throws an `ArgumentError` rather than silently corrupting the next step. Four operations act
on the whole object:

| Operation | Effect |
| --- | --- |
| `begin_step!` | predict at ``t_{n+1}``; restart laws from ``t_n``. |
| `begin_iteration!` | refresh the lagged values that are refreshed every iteration |
| `commit!` | build history from the converged iterate (`update_history!`) |
| `rollback!` | discard the iterate and the lagged values; the history is untouched |

`rollback!` becomes trivial because the history was never written during the step. The cost
is that the per-point law state is held twice (history and iterate), which is what the
`old`/`new` pair already costs.

## Integrators

An integrator is assigned **per field**:

```julia
Problem(;
    fields = (u, T),
    time_integration = (u = Newmark(beta = 1/4, gamma = 1/2), T = BackwardEuler()),
    ...
)
```

YYYY A field left out has no integrator, and a `Rate` that it would integrate is a
verification error rather than a silent zero: a forgotten integrator is the likelier
explanation. A steady solve of a problem with rates says so, by giving its fields
`Steady()`.

YYYY The unknowns of a rigid body (its translations and rotations, which are global
unknowns; see the boundary-condition design page) are given an integrator in the same
way, under the body's name, so that a `PrescribedRate` on a platen and the rates of the
body itself are integrated like those of a field.

### Quasi-static and steady

YYYY Two integrators describe analyses without inertia, and they differ in what they do
with rates.

- YYYY **`QuasiStatic(; rates = BackwardEuler())`**: inertia is neglected, but every other
  rate is real, computed by the scheme the integrator carries, whose history it keeps.
  This is what "quasi-static" means in solid mechanics: the body is loaded slowly enough
  that its inertia does not matter, but not so slowly that its viscosity does not. A
  Kelvin–Voigt law reads ``\dot{ε}``, a Biot-type mass balance reads ``∇ \cdot \dot{u}``,
  a dashpot on the boundary reads ``\dot{u}``, and a `PrescribedRate` moves the boundary
  at a given rate, all with the integrator's own rate factor. The verification refuses an
  `inertia(...)` term whose acceleration a quasi-static field would integrate, since
  neglecting it is the integrator's one assumption.
- YYYY **`Steady()`**: every rate is zero, so its rate factor is zero and it keeps no
  history. It is for a steady solve of a formulation written with rate terms: the steady
  seepage that sets the pore pressures before a consolidation analysis, or the fully
  relaxed response of a viscoelastic body. A `PrescribedRate`, and a `Robin` value of a
  rate, cannot act on a steady field, since there is nothing to integrate them with.

YYYY When nothing reads a rate, both give the static solution. `Steady()` is then the
cheaper choice, since it keeps no history; `QuasiStatic()` is needed as soon as anything,
the boundary included, is given as a rate.

A `Rate` of a field operator uses the integrator of its field. A `Rate` of a derived vertex
uses the integrator of the fields it depends on; when they differ (``\dot{J}`` of a vertex
that depends on `:u` and `:T`), the rate must name one, `Rate(vertex; order, field = :u)`,
and the verification reports the ambiguity otherwise. The verification also checks that the
integrator defines the order asked for, which is the same check that `PrescribedRate` on a
boundary needs.

`rate_factor` is one part of a fuller interface:

| Function | Returns |
| --- | --- |
| `max_order(integrator)` | the highest time derivative it defines |
| `history_levels(integrator)` | which levels and derivatives it keeps in the history |
| `predictor(integrator, history, step)` | the initial guess of ``x_{n+1}`` |
| `rate(…)` | ``x^{(k)}_{n+1}`` and factor ``a`` (`rate_factor`) |
| `evaluation_point(…)` | residual at ``(α_f, α_m)``; ``(1, 1)`` for one-point schemes |
| `update_history!(…, history, x, step)` | next history from converged ``x_{n+1}`` |

YYYY The same functions serve every place that needs a rate: field operators (per degree of
freedom), derived vertices (per quadrature point), and `PrescribedRate` on a boundary (per
constrained degree of freedom), so that the bulk and the boundary are integrated by the same
update, as the boundary-condition page asks. On the boundary the update is turned round:
a prescribed rate ``x^{(k)}_{n+1} = f(X, t_{n+1})`` fixes the constrained value

```math
x_{n+1} = \frac{f(X, t_{n+1}) - h_n}{a_k},
```

YYYY with ``h_n`` from the field's own history, so that the constrained degrees of freedom
need no history of their own, and their rates, as the integrator computes them when the
step is committed, are those prescribed. Under `Steady()` the factor ``a_k`` is zero, which
is why a prescribed rate is refused there.

YYYY When the phase of a `PrescribedRate` is entered (`enter_phase!`), the constrained
degrees of freedom of the field's history are given its `initial` value, its
`initial_rate` for an order-2 rate, and the prescribed rate itself at its own order when
the history keeps that order. The last matters to an integrator whose history holds the
highest rate (Newmark holds the acceleration): without it, the first step's ``h_n`` would
read a rate the boundary never had. On a normal or tangential selection these are written
as the least change to the history that satisfies the condition's rows.

With the evaluation point the chain rule reads, for an input built from ``x``,
``∂x_{n+α_f}/∂x_{n+1} = α_f`` and ``∂\ddot{x}_{n+α_m}/∂x_{n+1} = α_m a``, and it is still
the compile step, not the law, that multiplies them in.

## Laws and steps

Laws keep their contract, with two changes of name and type:

```julia
constitutive_update(law, inputs, state_n, step)
```

- `state_n` replaces `state_old`, to say that it is the converged state at the start of the
step, not the state of the previous iteration (or, later, of the previous stage).
- `step` is a `TimeStep(t_n = …, dt = …)` instead of a bare `Δt`, so that laws whose
parameters depend on time (ageing, curing) and later multistage schemes need no further
change of signature. A law that only uses `Δt` reads `step.Δt`. A step must start at a
finite time and have a finite positive length, even in a quasi-static analysis, where time
is a loading parameter. The fallback method leaves the step untyped, so that a law's own
method is never ambiguous with it whether it types the step or not; a law written only for a
bare `Δt` is reported as not implemented for a `TimeStep`.

`TimeStep` lives in `time/`, which now comes before `constitutive/` in the layers, since the
law interface names it. `solve_step!` takes a `TimeStep` too.

A law still integrates its own internal variables, usually by backward Euler in a return
mapping, whatever the global integrator is. That is the usual practice and keeps laws
independent of the global scheme; the global integrator only governs the `Rate` vertices and
the fields.

## Solution strategies

The strategies already separate what can be differentiated from what is used. The roles add
one strategy and sharpen another.

- `NewtonStrategy` and `CachedFactorisationStrategy` solve for every field at once; the
lagged store holds only `StateOf` snapshots and averages.
- `NewtonStrategy(; block_selection = BlockDiagonalTangent())` remains a quasi-Newton
method on the **monolithic** residual, and converges to the monolithic solution.
- `StaggeredStrategy(groups; passes)` partitions the fields into groups and solves
each group in turn, with the other groups' fields in the lagged store, so that each
sub-solve's residual and tangent see them as constants. `passes = 1` is the classical
single-pass staggered scheme (as used for phase-field fracture); a tolerance instead repeats
the passes until the groups stop changing (alternate minimisation). The verification checks
that every field belongs to exactly one group.

## Settled questions

These were agreed in discussion and are recorded here so that they are not reopened by
accident.

YYYY 1. **Affinity and `Previous`.** `Previous(v)` is constant in the unknowns, so it is affine.
The worry was a previous value entering the slope (the iterate multiplied by a previous
value), which would change the slope every step and leave a cached factorisation stale. That
cannot happen silently: the only vertices that combine several inputs, laws and kinematic
maps, declare their affinity jointly in all their inputs, previous values included, so a
slope that depends on one already makes the declaration false. 2. **Multistage and explicit
schemes** are out of scope for this design, but it should not rule them out. A DIRK scheme
needs stage values in the history and laws given the state at the start of the step, which
`state_n` and `TimeStep` already allow for. The constrained degrees of freedom then need a
value at every stage too: a prescribed rate gives ``u_i = u_n + Δt \sum_j a_{ij} f(X, t_n +
c_j Δt)`` at stage ``i``, with the scheme's own coefficients, so that the boundary is
integrated by the same scheme as the bulk at every stage. An explicit scheme changes the
unknown from ``x_{n+1}`` to ``\ddot{x}_n`` and assembles no stiffness, so it would be a
strategy of its own rather than an integrator. 3. **Quasi-static means that inertia is
neglected, not rates.** Whether a field has inertia is decided by its weak form (an
`inertia(...)` term) and checked against its integrator; how its rates are computed is
decided by its integrator alone. `QuasiStatic()` therefore computes real rates through a
scheme it carries, and a steady solve, in which every rate vanishes, is a separate
integrator, `Steady()`. Prescribed rates on the boundary are always integrated by the
integrator of the unknown they constrain, whatever it is, and never by a scheme of the
boundary's own.
