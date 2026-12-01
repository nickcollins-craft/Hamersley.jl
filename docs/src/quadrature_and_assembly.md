# Quadrature and assembly: design

!!! note "Status"
    This page is a design. Steps 1 to 5 of the implementation order are implemented: the
    `quadrature` keyword of `Term` and `NaturalBC`, the automatic degree, the translation of
    a degree into a Ferrite order (`ferrite_quadrature_order`, tested for exactness on
    every shape) and a rule (`quadrature_rule`), the raising of automatic degrees so that
    data stored at quadrature points lives at one set of points, the verification of what
    explicit degrees leave in disagreement (rule 13), the report in `explain`, and the
    subdomains and integration groups of a problem on a grid, with per-task cell and facet
    values, law states stored per group in the `StepState`, and the first element kernels,
    lowered into typed nodes so that they are inferred and allocation-free (see the sections
    on kernels and scratch, and on kernel generation). Global assembly is implemented too,
    with the block selection, the cached pieces of the tangent (see "Global assembly, as
    implemented") and coloured threaded assembly (see "Threaded assembly"). `compile` is
    still a stub; the rest of the page records what it, and the parts of threaded assembly
    that wait for global unknowns and nonlocal evaluation, must allow.

The earlier `finite_element_system` code could do two things the present structure cannot
yet express:

- **A quadrature rule per contribution, not per cell.** The mass matrix of a mesh of
  linear triangles was built once with three points (its integrand ``N_a N_b`` is
  quadratic), while the stiffness, reassembled at every iteration because of plasticity,
  used one point (its integrand is constant on a linear simplex). Boundary integrals had
  rules of their own.
- **Safe threaded assembly.** Each worker owned its own mutable cell values, and a mesh
  colouring kept workers from writing to the same entries of the global system.

What stands in the way today:

1. `quadrature_order(interpolations, problem)` chooses **one order per cell**, from the
   interpolations it carries. A mass term and a stiffness term on the same cell would
   share a rule.
2. `Term` has a domain but no quadrature, and neither has a `NaturalBC`, whose boundary
   term is built by `condition_terms`.
3. Assembly is **all or nothing**: `assemble!` and its modes act on the whole problem, and
   the only cache is `CachedFactorisationStrategy`, which needs the whole problem to be
   affine. Nothing lets a mass matrix be built once and reused while the stiffness is
   rebuilt.
4. The compile step is described as building kernels as "closures over Ferrite cell
   values". Cell values are mutated by every `reinit!`, so tasks sharing a kernel would
   race; `element_kernel!` has no argument for per-task scratch, and nothing mentions
   colouring.

## Design principles

1. **Quadrature belongs to a term, not to a cell.** A cell carries as many rules as the
   terms integrated over it need.
2. **Point data belongs to the rule that created it.** Internal state, stored history and
   nonlocal averages live at the points of one rule, and the verification makes sure that
   each is evaluated by exactly one.
3. **What can be cached is decided per term, from the graph.** The formulation already
   knows which terms are affine and which rates they read; the user should not have to
   label a term "mass" for it to be built once.
4. **Kernels are shared and immutable; everything mutable belongs to a task.** A kernel is
   safe to call from any number of tasks at once, because the cell values, buffers and
   assembler it writes to are handed to it.

## Quadrature per term

Every term takes a quadrature, and so does every natural condition (which passes it to its
boundary term):

```julia
Term(Variation(Value(:u)), output(inertia, :f), ReferenceVolume())             # automatic
Term(Variation(ε), output(plasticity, :σ), ReferenceVolume(); quadrature = 0)  # degree 0
NaturalBC(:u; on = :right, quantity = ReferenceTraction(), value = t, quadrature = 2)
```

The value is `AutomaticQuadrature()` (the default) or a `QuadratureDegree(d)`; a plain
integer is shorthand for the latter, as plain numbers are for `Constant` values.

**A degree, not a Ferrite order.** Hamersley speaks of the polynomial degree a rule
integrates exactly, because that is what the integrand determines. Ferrite's `order`
means different things on different shapes (checked against Ferrite 1.7): on simplices it
is that degree (Dunavant and Keast rules), but on hypercubes it is the number of
Gauss–Legendre points per direction, which is exact to degree ``2n - 1``. The translation
is made once, per subdomain shape, the same way interpolations are resolved:

| Shape                    | Degree ``d`` becomes                                            |
| ------------------------ | --------------------------------------------------------------- |
| triangle, tetrahedron    | `QuadratureRule{shape}(d)`, at least order 1 (one point)        |
| quadrilateral, hexahedron| `QuadratureRule{shape}(n)`, with ``n = \lceil (d + 1)/2 \rceil`` |
| facet of any shape       | the rule of the facet's shape, as a `FacetQuadratureRule`       |

The facets of triangles and quadrilaterals are lines, which Ferrite treats as hypercubes:
a boundary term on a triangle at degree 2 has two Gauss points, not three. A test
integrates every monomial of degrees 0 to 5 on each shape with the rule chosen for it, and
checks the result against the exact integral.

**The automatic degree is read from the graph.** The degree of each side of a term is
propagated through its vertices:

| Vertex                                              | Degree on simplices | Degree per direction on hypercubes |
| --------------------------------------------------- | ------------------- | ---------------------------------- |
| `Value` of a field of order ``p``                   | ``p``               | ``p``                              |
| `ReferenceGradient`, `Divergence`, linear strains, ``F`` | ``p - 1``      | ``p``                              |
| `SecondGradient`                                    | ``p - 2``           | ``p``                              |
| Green–Lagrange strain, ``J`` (finite strains)       | ``2(p - 1)``, ``d(p - 1)`` | ``2p``, ``dp``             |
| a transform (finite strains)                        | its vertex's, plus that of ``J`` | the same              |
| an affine law, affine kinematic map, or average     | the largest degree of its inputs | the same              |
| a nonlinear law                                     | the largest degree of its inputs (see the open questions) | the same |
| a nonlinear kinematic map                           | the sum of the degrees of its inputs | the same          |
| a rate, a previous value, a transform under small strains | the degree of its vertex | the same               |
| lagged state                                        | 0                   | 0                                  |
| a load: uniform in space, a function of position, a Robin value | 0, 1, the degree of its trace | the same  |

The degree of the term is the sum of the degrees of its test side, its flux, and the
pull-back factor of its measure (that of ``J`` for a current volume, of the cofactor of
``F`` for a current boundary, nothing otherwise). The Jacobian of a non-affine cell (any
hypercube, or curved geometry) is not polynomial, and is ignored, as is conventional; the
per-direction count on hypercubes reproduces the usual ``2 \times 2`` rule for bilinear
quadrilaterals. Where an integrand is not a polynomial (a nonlinear law, an inverse of
``F``, a function of position), the degree is a convention, and the conventions lean
towards more points rather than fewer. A vertex of a kind without a degree is an error,
never a silent zero.

For the example above, on linear triangles: the mass term pairs ``\mathrm{deg}\,N = 1``
with ``\mathrm{deg}\,N = 1``, so degree 2 and three points; the stiffness term pairs
``\mathrm{deg}\,∇N = 0`` with a stress of a constant strain, so degree 0 and one point.
The earlier code's choice falls out without being written. An explicit degree overrides
the automatic one in either direction: selective reduced integration against locking is
deliberate, and is not reported as an error. `explain(problem)` lists every term's degree,
marked "reduced" when it is below the automatic one, so that a reduced rule is never a
surprise.

## Integration groups and point data

A grid is split into **subdomains**, one per concrete cell type (`subdomains(grid)`),
since a Ferrite sub-handler, a set of values and a rule each belong to one reference shape
and one geometric interpolation. Within a subdomain, terms are grouped by where and how
they are integrated: on cells or on facets, and with which Ferrite rule
(`integration_groups(problem, grid)`, implemented). Each **integration group** holds its
rule, the interpolation of every field on the subdomain, the fields whose hessians its
terms need, and its terms, each with the cells or facets it covers. It does not hold
values: `group_values(group)` builds fresh `CellValues` or `FacetValues`, one per field, on
every call, so that each task builds its own once and keeps it. A law whose output feeds
several terms of the same group is evaluated once per point.

A term's cell set or facet set is not part of the group's identity. Two terms with the
same rule on overlapping cells evaluate at the same points, and data stored there must be
one copy, so they share a group and each records what it covers. Facet sets are merged the
same way: a group on facets is a rule on facets, whichever set a facet belongs to.

Everything stored at quadrature points is indexed by group as well as by cell and point:
the internal state of laws, the `PointHistory` of the time-integration design, the stored
inputs and values of nonlocal averages, and the neighbour lists, which are built from the
group's points. This is the constraint that a rule per term adds:

> A vertex that carries point data (the output of a law with internal state, a vertex
> with a `PointHistory`, a nonlocal average, a lagged `StateOf`) must be evaluated in
> exactly one integration group.

A stateless law can be evaluated in as many groups as use it, since it is recomputed at
each. A stateful one in two groups would carry two unrelated histories (a plastic strain
at one point and another at three). So terms that read the same stored data (directly, or
through a chain of terms that share data in turn) are integrated together: an automatic
term takes the **largest** degree that any term it shares with needs, automatic or
explicit, and `explain` marks the shapes on which its degree was raised. The automatic
choice never takes fewer points to make terms agree. Implicit-gradient plasticity is the
common case: on hexahedra the momentum term of a quadratic displacement wants
``3 \times 3 \times 3`` points and the Helmholtz source ``2 \times 2 \times 2``, and
both use 27.

What is still reported (rule 13 of the verification) is a disagreement the automatic
choice cannot settle without overriding the user: an explicit degree that differs from the
rule the other terms need (a deliberately reduced stiffness reading the state that the
inertia also reads), or data read both in the volume and on facets:

```
the state of law plastic is stored at quadrature points, but its terms are integrated
with different quadratures on triangles (momentum, term 1: degree 0; momentum, term 2:
degree 2); give them the same quadrature with Term(…; quadrature = d), or leave them
automatic
```

Elastoplasticity with inertia is fine: the plastic law is in the degree-0 stiffness group,
and the inertial law, which has no state, in the degree-2 mass group.

When the inertia does read the state (a density set by a porosity that the plastic law
stores, say), the two terms share the rule: on linear triangles both use three points,
and the stiffness pays for it, without anything being written. Point data is never transferred from one rule's points to
another's (by a cell average or a projection), because a transfer is an approximation
that the user did not write, and the solve would no longer be the discretisation of the
formulation as written. A density that follows from the fields alone (a porosity
``n = 1 - (1 - n_0)/J`` for incompressible grains, a saturation from the pore pressure)
needs no state, and the inertia keeps its own rule.

## Caching parts of the tangent

A term's contribution to the tangent is a sum over the rate orders its flux reads,

```math
K_\text{term} = \sum_k a_k \, K_k, \qquad
K_k = \frac{∂ r_\text{term}}{∂ x^{(k)}}, \quad a_0 = 1,
```

where the factors ``a_k`` come from the integrator (``a_2 = 1/(β Δt^2)`` under Newmark),
never from the law. When a term is affine, each ``K_k`` is constant for given parameters,
so it can be assembled once and reused, scaled by its factor at every step:

```math
K = K_\text{variable}(x) + \sum_k a_k(Δt) \, K_k^\text{cached} .
```

The mass matrix is ``K_2`` of the inertial term: built once, at full integration, and
scaled by ``1/(β Δt^2)``, so that even a change of step length does not rebuild it. The
stiffness of a plastic law is in ``K_\text{variable}`` and is rebuilt at every iteration
with its own (one-point) rule. A lumped mass is a cached piece too, lumped once.

What decides when a cached piece goes stale:

- the material parameters, as for `FactorisationKey`;
- the step length, but only for a law whose slope depends on it (the Maxwell model's
  ``τ C/(τ + Δt)``). A new optional law trait, `tangent_depends_on_step(law)`, says so;
  it defaults to `true` for affine laws, so that forgetting it costs a reassembly and
  never a wrong tangent. A density or a linear elastic law declares `false`.
- not the constrained set: cached pieces are stored unconstrained, and constraints are
  applied after the pieces are summed.

Every piece is allocated with the sparsity pattern of the whole system, so summing them is
an operation on the stored values alone. The residual of a cached affine piece may also
skip its element loop, as a sparse product with ``x^{(k)}`` plus its constant part.

`CachedFactorisationStrategy` remains the special case in which every term is cached and
the factorisation itself is reused; per-term caching helps a nonlinear problem too, even
though its factorisation cannot be reused.

Caching is only ever an exact reuse. A piece is cached when its term is affine in the
current iterate with a slope that depends on the parameters (and the step length) alone,
so that the cached matrix is the matrix the element loop would produce. A mass whose
density varies with the solution is rebuilt at every iteration. In particular, there is
no "explicit" mass, built once per step from the density at the start of the step and
held while the density itself changes: the tangent and the residual would then disagree
with the formulation, and a converged step would not be a solution of it.

### Global assembly, as implemented

`GlobalAssembly(problem, state, dofhandler; block_selection, cache_affine_terms = true)`
keeps what assembly reuses: the ordinary class kernels, a `CachedPiece` per field and order
of derivative that the cached terms vary along, a scratch per kernel, and the sparsity
pattern. `assemble!(residual, tangent, mode, assembly, state, step)` adds each piece, scaled
by its factor over the step, to the tangent's stored values (rebuilding it first if it is
stale), and then runs the ordinary kernels, which integrate every term's residual and the
tangent of the terms that are not cached. Three choices are worth recording:

- **A piece is a direction of variation, not a term.** The kernel of ``K_{G,k}`` is an
  ordinary class kernel whose one column direction is `OrderOf{G,k}`: a field operator of
  ``G`` varies along it only for ``k = 0``, a rate of ``G`` only for its own order, with the
  integrator's factor left out, and everything else is `Zero` by type. The pieces are
  therefore exactly the terms of ``∂r/∂x_G = \sum_k a_k ∂r/∂x_G^{(k)}``, built by the same
  code that builds the full tangent, and the tests compare their sum with a tangent
  assembled in full, at several step lengths.
- **Building a piece writes no state.** Its kernel evaluates its laws for their tangents
  only, so that building or rebuilding a piece in the middle of a step leaves the iterate's
  law states as the last residual left them.
- **The residual is not split.** Every term's residual is integrated cell by cell, so the
  laws are evaluated (and their state written) whenever the residual is assembled. Taking
  the residual of a cached term as a product with its piece is possible, but would need its
  constant part (a load, a law's state at ``t_n``) separately, and is left for when it is
  timed.

The block selection is a type parameter of the kernels: under `BlockDiagonalTangent` a
block between an equation and another field is removed when the kernel is compiled, and the
sparsity pattern holds only the diagonal blocks. Under `FullTangent` the pattern holds the
blocks that `coupling_matrix(problem)` reads from the graph, so a block that no term can
fill (the heat equation against the displacement, in uncoupled conduction) is not stored.
`assemble!` refuses a tangent with another pattern, since pieces are added entry by entry.

## Kernels and scratch

The compile step produces, per integration group, a **kernel** that holds only what does
not change while assembling: the compiled integrands of the group's terms (closures over
laws and parameters, never over values), the group's rule, and how each field's degrees of
freedom are addressed. Everything that does change is **scratch**, owned by one task:

- the cell or facet values of every integration group;
- a `CellCache` (or `FacetCache`), the local residual and tangent, sized for the largest
  cell;
- the workspaces of local (material-point) solves;
- a task-local assembler, `start_assemble(K, f; fillzero = false)`;
- task-local buffers for the rows of global unknowns (below).

The kernel contract is (implemented)

```julia
element_kernel!(scratch, mode, kernel, entity, state, step)
```

with the local arrays and the cell's degrees of freedom inside `scratch`, the iterate and
the history read from the `StepState`, and `entity` a cell or a facet. `group_kernels`
builds one `ClassKernel` per class of cells of each integration group, and
`create_scratch(kernel)` one `ClassScratch` per task, kept for the whole analysis. The same contract adds one rule for
laws: `constitutive_update` must not mutate the law, which holds parameters only; a law
that needs a workspace takes it from the scratch.

**What the first kernels evaluate** (`assembly/evaluation.jl`). Each vertex has a value at
a point and a variation along each shape function, built by the chain rule; a variation
that is structurally zero is skipped, so a block of the tangent that the graph says is
empty is never computed. Laws are evaluated once per point, whatever number of terms read
them, from their state at ``t_n``, and write their new state into the iterate. The kernels
integrate:

- test sides that are field operators (a value, a gradient, a divergence, ``ε``, ``F``),
  whose variations do not depend on the solution;
- fluxes built from field operators, the outputs of laws, rates and previous values of
  field operators (through the fields' history and the integrator's `rate`), and the loads
  of natural conditions: tractions, pressures (``-p n_0``), normal fluxes, on all or some
  components, uniform, tabulated, functions of position, or Robin values;
- reference measures, and current measures under small strains.

Everything else (a Green–Lagrange test side, transforms under finite strains, kinematic
maps, averages, lagged state, rates of derived quantities, follower loads under finite
strains, second gradients) is refused when the kernel is built, with every such vertex
and the term it is in named, rather than part-way through an assembly.

The library laws evaluate: `IsotropicLinearElasticity` (plane strain in 2D), `NeoHookean`
(stress and tangent from the stored energy by automatic differentiation) and a new
`LinearInertia(; density)`. They are checked against hand-written Ferrite assembly (the
stiffness and traction of linear elasticity, ``K + M/(β Δt^2)`` under Newmark with the mass
at three points and the stiffness at one) and against finite differences of the residual
(Newmark inertia with a moving history, neo-Hookean finite strains, a Robin support).

The first version of this evaluation dispatched on the vertices at run time and allocated
per point; it has been replaced by the typed kernels below, against the same tests (which
compare with Ferrite and with finite differences, not with the implementation). The tests
also check that every kernel is inferred and allocates nothing per cell.

## Kernel generation (decided, implemented)

The formulation graph is concretely typed already (a `Term` of a `Variation` of an
`InfinitesimalStrain`, paired with the output of a `Constitutive` binding of an
`IsotropicLinearElasticity`, is one concrete type), but two things keep a kernel that walks
it from being type-stable: the terms are reached through abstract fields, and a field's
name is a value (`Value(:u).field`), so whether a vertex varies along a field can only be
known at run time. The compile step removes both by **lowering**, not by generating code:

1. **Typed nodes.** Each term's test side and flux are lowered into compiled nodes whose
   type parameters carry what the graph holds as values: the field and the operator of a
   field operator (`FieldNode{:u,SymmetricGradientOp}`), the position of a law among the
   laws evaluated at a point and the output read (`LawOutputNode{1,:σ}`), the field,
   operator and order of a rate, with its integrator. Evaluation is then ordinary multiple
   dispatch on those types; Julia specialises it for the problem at hand. No `@generated`
   function, `eval` or generated source is involved.
2. **Structural zeros by type.** The variation of a node along a field it does not depend
   on is a singleton `Zero()`, chosen by dispatch on the field (`Val{:u}`) and the node's
   type parameters, with the arithmetic that absorbs it. A block of the tangent whose
   variation is `Zero` is removed when the kernel is compiled, not tested at run time.
3. **Laws once per point, in order.** Lowering pushes a law after the laws its inputs
   read, so the laws of a kernel are topologically sorted. At each point they are
   evaluated in that order into a tuple of `(outputs, tangents)`, each reading the results
   of the ones before it, and a law output node reads its law's result by position. A law
   that feeds another law, or several terms, is evaluated once.
4. **One kernel per class of cells.** Terms of one integration group may cover different
   cells (a term restricted to a cell set). The cells of a group are split into classes
   that have the same active terms, and each class has its own kernel, holding only the
   terms and laws active on it. A law is therefore never evaluated on a cell that none of
   its terms covers (where, say, a neo-Hookean law of another region could meet
   ``\det F \le 0``). Usually a group is one class.
5. **Typed storage.** A kernel holds its laws' state vectors (history and iterate) with
   their concrete element types, taken from the `StepState`; the scratch holds each
   field's cell coefficients, and each level of its history, as named tuples of vectors.

The contract of the kernels is unchanged: values and variations, laws from ``t_n`` writing
the iterate, `element_kernel!(scratch, mode, kernel, entity, state, step)` with one
scratch per task (now per class kernel).

**As implemented** (`assembly/evaluation.jl` and `assembly/kernels.jl`), the lowering covers
everything the first evaluation did: field operators, law outputs (including laws that read
laws), rates and previous values of field operators, and the loads of natural conditions
(a `LoadNode` with its quantity and value types as parameters, and its components as a
tuple). Facets choose their normal and their reinitialisation by the type of the entity, so
a facet kernel is as typed as a cell kernel. Every kernel in the tests is inferred and
allocates nothing per cell, including those with Robin values, pressures, normal fluxes and
laws with state.

**Evidence.** A prototype of the lowering (field operators, law outputs including a law
that reads another, rates through the history and the integrator, a law with state) was
checked cell by cell against the present evaluator on a ``20 × 20`` grid of triangles:

| Case                          | Difference | Bytes per cell | Inferred | µs per cell, typed (present) |
| ----------------------------- | ---------- | -------------- | -------- | ---------------------------- |
| linear elasticity             | 0          | 0              | yes      | 0.82 (10.3)                  |
| elasticity, Newmark inertia   | 0          | 0              | yes      | 1.99 (52.3)                  |
| neo-Hookean, finite strains   | 0          | 0              | yes      | 0.80 (31.0)                  |
| a law reading another law     | 0          | 0              | yes      | 1.00 (15.4)                  |
| a law with state              | 0          | 0              | yes      | 0.84 (10.5)                  |

The results agree to the last bit, and the kernels are inferred and allocation-free per
cell. Loads, facets and several fields were not prototyped; they follow the same pattern
(a load node with its prescription and quantity as type parameters, facet values in the
scratch, one `Val` per field in the tangent's columns).

**Costs and risks.**

- Each class kernel is a new specialisation, compiled on first use: the latency of the
  first assembly grows with the size of the formulation. That is the price of a kernel
  specialised to the problem, and is paid once per problem.
- Recursion over long tuples of terms or laws can exceed what inference unrolls; a class
  with very many terms may need splitting. None of the formulations in the tests comes
  near it.
- A law whose own `constitutive_update` is not type-stable makes its kernel unstable. The
  library laws are, and the tests will check that each one's update is inferred.

**Alternatives set aside.** Keeping the run-time evaluator and wrapping it in function
wrappers removes the dynamic calls at the boundary but not the run-time dispatch inside,
nor the allocations. Generating source code per term (generated functions, or functions
built at run time) gives the same specialisation as lowering, with code that is harder to
read, check and debug. Parametrising the formulation's vertices by field name
(`Value{:u}`) would make the user-facing graph carry type parameters it does not need,
against the rule that the formulation layer stays loose and readable.

## Threaded assembly

**Colouring is the default.** Each subdomain's cells are coloured with Ferrite's
`create_coloring`, which gives cells that share a node different colours. That is enough
for every family Hamersley admits: two cells that share a degree of freedom share a node
(of a vertex, edge or facet), and element-local fields share nothing. Colours are
assembled one after another; within a colour, tasks take chunks of cells, each with its
own scratch, and write straight into the shared matrix and vector, since no two cells of a
colour touch the same row. The sums are taken in the same order every run, so results are
reproducible, which matters when diagnosing a Newton iteration.

Ferrite's atomic assemblers (`start_assemble(…; atomic = true)`) are the alternative: no
colouring, but the order of additions depends on scheduling, so results vary in the last
bits. An option of the strategy chooses between them; colouring is the default.

**As implemented** (`assembly/schedule.jl`): every class kernel, ordinary or of a cached
piece, is a `ClassRun` holding the kernel, one scratch per task, and its entities grouped
into units, one per cell (the cell, or its facets in the class), coloured with
`create_coloring` over the cells of the class. Classes and colours run one after another;
within a colour, the units are split into contiguous chunks, one task each, and each task
scatters through a Ferrite assembler of its own (an assembler holds the buffers it sorts
degrees of freedom in). `GlobalAssembly(…; tasks = Threads.nthreads())` sets the number of
tasks. The tests check that no two units of a colour share a degree of freedom, that a
corner cell's two facets form one unit, and that the residual and tangent with 1, 2 and 5
tasks are equal to the last bit (and they pass on four threads as on one). The atomic
alternative is not implemented: colouring gives the same arrays at every run, which is
what a Newton iteration being diagnosed needs.

What colouring alone does not settle:

- **Boundary terms.** Two facets of the same cell must not be assembled at once. The
  cells that own the facets of a set are coloured, and a task assembles all of a cell's
  facets in that set together.
- **Interface terms** (when they exist) couple two cells, and are coloured as pairs.
- **Global unknowns** (the rigid platens and ties of the boundary-condition design). In a
  compressed-column matrix, an entry ``(g, j)`` with ``j`` a cell degree of freedom is
  written only by the cell that owns ``j``, so colouring protects it; but the
  global–global block and the residual rows of global unknowns receive a contribution
  from every cell. Tasks accumulate those in their own small dense buffers, which are
  summed in a fixed order after the colour loop.
- **Nonlocal averages.** The three passes are separated by barriers. The first writes only
  the point data of its own cell, and the second only the averages of its own points
  (reading everyone's inputs), so neither needs colouring. The exact nonlocal tangent of
  the third pass adds columns from neighbouring cells but its rows are still the cell's
  own, so the cell colouring still separates every entry.
- **Point data** (state, history, averages) is written per cell, and is safe as it is.
- **A failed local solve** sets an atomic flag that every task can see, so that the step
  is cut back once the pass ends, and tasks may stop early.

Distributed assembly (partitions across processes, with neighbour lists across their
boundaries) is a separate question, and not part of this design.

## What changes elsewhere

- `Term` and `NaturalBC` gain `quadrature`; `condition_term` passes it on.
- `quadrature_order(interpolations, problem)` is replaced by the automatic degree of a term
  (formulation layer) and the translation of a degree to a rule per shape
  (discretisation layer).
- `QuadratureState` (and the `StepState` of the time-integration design) gains the group
  in its indexing; a `PointHistory` is placed in the group that evaluates its vertex.
- Neighbour lists are built per group.
- `element_kernel!` takes scratch, and the note on kernels in `compile/compile.jl` changes
  from "closures over Ferrite cell values" to closures over laws and parameters.
- The law contract gains "does not mutate the law" and the optional
  `tangent_depends_on_step`.
- Solver strategies assemble the tangent from cached and variable pieces (`GlobalAssembly`,
  done; the solvers that call it are not written yet).

## Settled decisions

These were agreed in discussion and are recorded here so that they are not reopened by
accident.

- **Correctness before cost.** Where a cheaper scheme would change the discrete problem
  being solved, Hamersley takes the expensive, correct one, and leaves approximations to
  the formulation, where the user writes them.
- **Point data is evaluated by one rule.** Terms that read a law with state, a stored
  history or an average share their quadrature; nothing is transferred between rules.
  Automatic terms agree by taking the largest degree among them; explicit degrees that
  disagree are reported, not overridden.
- **No explicit mass.** A mass matrix is cached only when it is exactly constant; it is
  never frozen at the start of a step while the density changes.

## Implementation order

1. The `quadrature` keyword on `Term` and `NaturalBC`; the automatic degree, raised to
   share the points of stored data; the verification that point data is evaluated in one
   group; `explain`. **Done**, with the translation of a degree to a Ferrite order that
   the verification needs to compare rules (degrees 2 and 3 give the same rule on a
   quadrilateral), and `quadrature_rule(term, problem, shape)`, which builds the rule.
2. Building the cell and facet values per shape and integration group. **Done**: the
   subdomains of a grid, the integration groups of a problem on it (tested on a grid
   mixing triangles and quadrilaterals), and per-task values with hessians only where a
   second gradient is taken. A boundary term must name its facet set, and interface terms
   are not yet integrated.
3. Point data indexed by group, with the `StepState` of the time-integration design.
   **Done** for law states and lagged snapshots; the stored history of derived quantities
   and the stored values of nonlocal averages wait for the kernels that give their types.
4. The split of kernels from scratch, with the first real kernels. **Done**, for the
   vertices listed in the section on kernels and scratch, lowered into typed nodes (see
   kernel generation): inferred and allocation-free per cell.
5. Serial assembly over groups, with cached tangent pieces. **Done**: `GlobalAssembly` and
   `assemble!`, the block selection in the kernels' types and in the sparsity pattern, and
   the cached pieces ``K_{G,k}`` with `tangent_depends_on_step`; checked against the
   kernels assembled by hand, a full tangent at several step lengths, and finite
   differences.
6. Threaded assembly: colouring per subdomain and facet set, scratch per task, the
   reduction for global unknowns, and barriers between nonlocal passes. **Done** for
   colouring, units of facets by cell, a scratch and an assembler per task, and results
   that do not depend on the number of tasks. The reduction for global unknowns, the
   barriers between nonlocal passes and the flag of a failed local solve wait for the
   global unknowns, the nonlocal evaluation and the local solves themselves.

## Unresolved questions

1. **The degree of a nonlinear law.** Its output is not a polynomial of its inputs, so
   "the largest degree of its inputs" is a convention, not a bound. It is exact on linear
   simplices (where the inputs are constant), and usual elsewhere; a user who wants more
   gives the degree explicitly. Whether a law may declare a degree of its own is open.
2. **Hourglass modes.** Reduced integration of bilinear quadrilaterals admits
   zero-energy modes. Hamersley honours an explicit degree; whether it should warn, or
   offer stabilisation, is undecided.
3. **A costly stateless law in several groups** is evaluated once per group. Sharing its
   values between groups would need a common set of points, which defeats the purpose of
   separate rules; this is accepted.
4. **Chunking and the number of tasks** are left to the strategy's options, with defaults
   chosen when the first threaded assembly can be timed.
