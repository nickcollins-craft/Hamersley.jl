# Boundary conditions: design

This page sets out how Hamersley should specify boundary conditions at the level of
sophistication of the earlier `finite_element_system` code (magnitudes and directions that
vary in time, component and point selection, periodicity, and conditions that change type
part-way through an analysis), without giving up what the formulation layer already does
well: deriving which traces need conditions, checking them before anything is discretised,
and knowing which loads follow the deformation. It also covers what the earlier code could
not do: switching when a measured quantity reaches a threshold, follower pressures, and
rigid platens that rotate with the specimen.

This page describes the design as a whole. What of it is not yet built is listed in
`TODO.md`.

## What the earlier code does

`finite_element_system` attaches to each condition a value callback `(x, ctx)`, which may
also be rate- or acceleration-controlled (integrated with the time scheme's stage weights);
a component selection (Dirichlet only); a region (`:facet` or `:vertex`); periodic pairs of
facet sets with an optional transform (homogeneous only); and an activation window
`active(t)`. A condition whose window opens can latch the degrees of freedom of the
committed solution, which is how "load by traction, then hold the displacement reached" is
written. The switch itself happens at a prescribed time: switching when a load or
displacement reaches a threshold is not supported.

The value callbacks receive the committed solution and material states through `ctx`. That
is powerful, but it cannot be checked ahead of time, and a value that depends on the
solution makes the residual depend on the solution in a way the tangent never sees.

## Principles

YYYY 1. **Separate *what*, *where*, *how much* and *when*.** The condition types (*what*)
stay as they are. A region and a component selection (*where*), a value prescription (*how
much*) and a phase schedule (*when*) are separate objects that conditions are built from. 2.
**Values only affect the right-hand side, unless they declare otherwise.** A prescribed
value enters the residual (natural conditions) or the constrained values (essential
conditions). It depends on ``(X, t)``, plus exactly two declared dependences on the
solution, which are linearised with it: a follower load's value may depend on the current
position (see [Follower loads](@ref)), and a [Robin value](@ref "Robin values and boundary
terms") is affine in the trace its condition works against, or in its rates. Loads that
depend on the solution in any other way (radiation, say) are boundary *terms* written in the
weak form, where the linearity, coupling and measure analyses see them. 3. **Declare the
schedule; don't hide it in callbacks.** Opaque `active(t)` functions cannot be verified. A
list of phases with explicit triggers can: every phase is checked as a problem in its own
right before the analysis starts. 4. **Reading the solution is explicit and rare.** The one
way a prescribed value reads the solution is `Hold()`, evaluated once when its phase starts
and constant afterwards. 5. **Constraints are exact, and assumptions are checked rather than
enforced.** Hamersley uses neither penalties nor a contact solver. Constraints are imposed
by eliminating degrees of freedom (strongly, or through affine constraints). Where a model
rests on an assumption that a contact solver would otherwise enforce (a platen stays in
contact and does not slip), the assumption is checked after each step and a violation is
reported. 6. **The runtime state of the boundary is stored like material state**: an old and
a new copy, committed when a step converges and rolled back when it is cut.

## Kinds of condition

Conditions are classified by how they enter the weak form, not by the form of the PDE
condition. The names Dirichlet, Neumann and Robin describe forms of *values*; essential and
natural describe *categories*, and they are the classification that generalises to the
traces of higher-order continua and to mixed formulations, where the roles swap.

| Category | How it enters the weak form | Members |
| --- | --- | --- |
| essential | constrains trial and test spaces | `EssentialBC`, `PeriodicBC`, `RigidTie` |
| natural | integral from parts | `NaturalBC` with prescribed/follower/Robin values |
| boundary terms | weak-form terms | equation terms, e.g. radiation or nonlinear loads |

The category decides the rest. An essential condition prescribes its trace, and excludes
every other claim on the components it constrains; at most one natural condition loads each
component; boundary terms written in the weak form may share a key with a natural condition,
since their sum is explicit there.

A periodic pair is essential: it ties the trial functions (and the test functions) on two
faces, rather than giving a trace a value, and the anti-periodicity of the conjugate
quantity follows rather than being imposed. So a condition may act on **several regions**
(`condition_regions`): it claims each of them, shares a key with anything on any of them,
and is restricted or released on all of them together, since it cannot hold on one alone.
The same classification holds for global unknowns: a prescribed macroscopic gradient, or a
prescribed platen position, is essential on a global unknown, and the average stress, or the
platen force, conjugate to it is natural.

## *Where*: regions and components

`on` accepts a region. A bare symbol keeps meaning a facet set, so existing problems are
unchanged.

| Region | Meaning | Ferrite set |
| --- | --- | --- |
| `FacetSet(:top)`, `:top` | Faces in 3D, edges in 2D (codimension one) | facet set |
| `EdgeSet(:top, :front)` | Edges in 3D where two facet sets meet | two facet sets |
| `EdgeSet(:crease)` | A named edge set in 3D | none |
| `VertexSet(:corner)` | Individual points, for example to pin rigid modes | vertex set |
| `InterfaceSet(:porous)` | Facets that bound a cell set inside the mesh | derived |
| `InterfaceSet(:porous, :inclusions)` | Facets shared by two cell sets | derived |

`EdgeSet` only exists in 3D, where it is also where the edge forces of second-gradient
continua act (`EdgeForce`, conjugate to `EdgeValueTrace`); in 2D the facets are already
edges, and the grid check reports an `EdgeSet` as an error. Ferrite grids carry facet and
vertex sets but no named edge sets, so the grid check reports a named `EdgeSet` too, and
asks for the meeting of two facet sets instead.

YYYY An `InterfaceSet` is derived from cell sets, with Ferrite's topology giving the
neighbour of each facet: `InterfaceSet(:porous)` holds the facets of cells of `:porous`
whose neighbour is not in `:porous` (facets on the outer boundary are not included), and
`InterfaceSet(:porous, :inclusions)` those whose neighbour is in `:inclusions`. Its facets
are taken from the cells of the first set, so its normal points out of that set. It is
where the domain of a field defined on part of the body ends inside the mesh (see the
architecture page, Fields on part of the body), and a condition on it is an ordinary facet
condition, whose trace status is derived and reported like any other. A field defined on
both sides of an interface has no trace there, so the verification reports a condition on
it.

Facet conditions are the ones trace derivation is about. Edge and point conditions on an
ordinary continuum are discrete rather than variational: they never appear when the weak
form is integrated by parts, so they do not change the status of any facet trace. Their
essential conditions are imposed strongly (Ferrite's `Dirichlet` accepts `EdgeIndex` and
`VertexIndex` sets). Their natural conditions need their own tags: a line load (force per
unit length) on an edge, and a concentrated force at a point, both conjugate to
`ValueTrace`. An area load on a vertex or edge region is reported.

Components are selected with `components`, which applies to the *trace*, not to the field:
for `ValueTrace` of a vector field they are components of ``u``, and for
`NormalGradientTrace` components of ``∂_{n_0} u``.

```julia
EssentialBC(:u; on = :bottom, components = (3,), value = 0.0)
```

Two further selections contract the trace's value with the **reference** normal ``N``:
`Normal()` selects the contraction (``u \cdot N`` for a vector, a sliding condition; ``ψ N``
for a tensor, the normal gradient carried by an auxiliary gradient field), optionally
restricted to some of its components (`Normal(2)`), and `Tangential()` selects what is left.
On a flat face this is exact for any amount of deformation and sliding, because a rigid
plane's normal does not change: ``N \cdot (X + u) = c`` is linear in ``u``. On faces aligned
with the axes these are component constraints; on oblique faces they are one
`AffineConstraint` per node. Which applies needs the mesh, so the verification reports a
third imposition, `AffineImposition()`, and the compile step decides per face. A normal and
a tangential selection never overlap; a normal selection overlaps any Cartesian one, since
which components it involves depends on the face. Constraints that follow the *current*
orientation of a face are the subject of [Rigid bodies and rigid ties](@ref).

YYYY As built (`discretisation/constraints.jl`), on a vector field: a `Normal()` value
``v`` prescribes ``u \cdot N = s v`` (``s`` the normal sign of the convention), and a
`Tangential()` value ``τ``, written for every component on the global axes, prescribes
``t_i \cdot u = t_i \cdot τ`` for an orthonormal basis ``t_i`` of the tangent plane. ``N``
at a node is the sum of the area-weighted normals of the set's facets that meet there,
normalised, so a curved set works; a set with a kink sharper than 30° is reported by the
grid check, which asks for one condition per face, since a normal averaged across a kink
belongs to neither face. On an aligned set the conditions are Ferrite `Dirichlet`s. On an
oblique one, the rows of every normal and tangential condition at a node (two conditions
meeting at the edge of a wedge included) are solved together: each row makes one free
component dependent, chosen by the largest pivot, never one a Cartesian condition already
prescribes, and a row that nothing is left to satisfy is redundant, and must agree with the
others, or the conflict is an error. The dependent components are `AffineConstraint`s
whose inhomogeneities Hamersley writes at every step, so oblique values may change in
time. The reaction of an oblique condition is read from every component of its nodes.

**Status per component.** Trace status is a status per (region, field, trace, component),
reported as `Prescribed`, `Loaded`, `LoadedByTerm` (for boundary terms written in the
equations) or `DefaultedToZero` (the types `PrescribedTrace`, `LoadedTrace`,
`TermLoadedTrace` and `DefaultedToZero`, since `Prescribed` is a value prescription). This
is what lets one face be displacement-controlled in ``z`` and traction-loaded in ``x`` and
``y``, and it is what the conflict rule below checks. Because the number of components is
only known with the mesh, selections are stored symbolically (every component, some
components, or every component except some), and what no condition covers is reported the
same way:

```
right: u ValueTrace() [components 1] — Prescribed
right: u ValueTrace() [all components except 1] — DefaultedToZero
```

Strict mode reports a non-standard trace only when no condition covers any of its
components. Whether a remainder such as "all components except 3" is empty depends on the
spatial dimension, so that check belongs to the compile step.

## *How much*: value prescriptions

A condition takes its value prescription through its `value` keyword. Its meaning follows
from the tag: a `ReferenceTraction` value is a force per unit reference area, a
`SpatialTraction` value a force per unit current area.

| Prescription | Meaning |
| --- | --- |
| `Constant(v)` | ``v``, everywhere on the region and at all times |
| `Prescribed(f; breakpoints, current_position)` | ``f(X, t)`` or ``f(X, x, t)`` ([Follower loads](@ref)) |
| `Tabulated(times, values)` | piecewise linear in time, uniform in space |
| `Robin(h; order, reference, offset)` | ``σ_Q \, h \, (v^{(k)} - v^{(k)}_\text{ref}) + Q_0`` (natural only) |
| `Robin((0 => h_0, 1 => h_1); reference, offset)` | ``σ_Q \sum_k h_k (v^{(k)} - v^{(k)}_\text{ref}) + Q_0`` (the same) |
| `PrescribedRate(f; order = 1, initial)` | ``\dot{v} = f(X, t)`` |
| `PrescribedRate(f; order = 2, initial, initial_rate)` | ``\ddot{v} = f(X, t)`` |
| `Hold()` | the value at the start of the phase (see below) |

Plain numbers and functions are accepted as shorthand for `Constant` and `Prescribed`. ``X``
is the reference position, as everywhere in a total Lagrangian formulation.

**Why `Tabulated` and `breakpoints`.** Any of these could be written as `Prescribed(f)`; the
others exist because the system can see inside them. The step controller lands on every
breakpoint, as it does on `AtTime` triggers, because a kink in the loading history smeared
across a step loses accuracy for rate-dependent materials. A `Tabulated` value declares its
breakpoints (its rows) and its shape (uniform in space) automatically; a ramp is a two-row
table, and cyclic or square-wave histories are longer ones. A `Prescribed` function declares
its kinks through `breakpoints`.

YYYY **Prescribed rates.** `PrescribedRate` prescribes a time derivative of order `order`
of whatever the condition prescribes: a displacement, a temperature, a normal gradient or a
load. The name and the `order` keyword follow the `Rate(vertex; order)` vertex and the
`RateOf` tag. The prescription is integrated by the integrator of the unknown it constrains
(a field, or a rigid body's translation or rotation), through the same update that relates
a `Rate` vertex to the unknowns, so that a rate on the boundary and a rate in the bulk are
integrated consistently, and never by a scheme of the boundary's own. The constrained value
follows from the field's own history (``x_{n+1} = (f - h_n)/a_k``, see the time-integration
design page), so a prescribed rate stores no boundary state. This includes `QuasiStatic()`,
whose rates are real, so that a quasi-static specimen can be loaded at a given rate; a
`Steady()` field has no rates, and the verification refuses a prescribed rate on it and
suggests `QuasiStatic()`. The formulation verification checks that the integrator defines
the order (`BackwardEuler` does not define order 2). `initial_rate` is required for order 2
and an error for order 1, and both `initial` and `initial_rate` accept `Hold()`.

**Shapes.** The shape of a value must match the trace and the selected components. For
`Constant` and `Tabulated` this is checked by the formulation verification (a scalar for a
scalar trace or a pressure; a tuple for a vector trace or a traction, of the length of the
selection when components are selected; a single selected component may be given as a
number). A function is checked at compile time, by evaluating it once on the region. Tables
are also checked for rows that match their times, and times that strictly increase.
`prescribed_value(prescription, X, t)` evaluates any prescription, and
`breakpoints(prescription)` returns the times a step controller should land on.

### `Hold()`

`Hold()` makes a key continuous across a change of phase. It reads the committed solution
once, when its phase starts, from a converged state, and only for the key it sits on; for
the rest of the phase it is a constant, so it adds nothing to the tangent, cannot change
linearity or coupling, and rolls back trivially. What it reads follows from the
work-conjugate pair on the key, and from what held the key in the previous phase:

| Previous phase | Essential `Hold()` | Natural `Hold()` |
| --- | --- | --- |
| essential | held trace value | reaction, conjugate to the trace |
| natural | the trace value reached | the boundary quantity it was carrying |

The trace value may be a displacement, a temperature, a pore pressure or a normal gradient;
the conjugate quantity a force, a heat flow, a fluid flux or a double force.

YYYY As built, for essential conditions (`state/boundary_state.jl`): `enter_phase!` reads
the held values from the committed solution at the switch, into the `BoundaryState`, and
a condition inherited unchanged from the previous phase keeps the value it held there
rather than reading the solution again. A `Hold()` in the first phase is refused until
initial conditions exist. A natural `Hold()` waits on reactions from the solver
strategies; the verification refuses it until then.

For a dead load, holding the reaction as the consistent nodal vector and holding it as a
field are the same thing. For a follower load they are not: a frozen nodal vector fixes the
force at each node in magnitude and direction, which turns the follower load into a dead
load. So a held follower load is held as a field. When the previous phase was natural the
field is the prescription itself, evaluated at the start of the phase. When it was
essential, the reaction is projected onto the boundary with the consistent boundary mass in
the current configuration (``∫ N_a N_b \, \mathrm{d}a \; t_b = r_a``), which reproduces the
reaction exactly at the switch and then follows the deformation. Holding a pressure keeps
only the normal part of the reaction; the runtime reports the tangential part it discards
when it is not negligible.

## Sign conventions

YYYY A problem declares one sign convention, `Problem(...; sign_convention =
TensionPositive())` (the default) or `CompressionPositive()`. It belongs to the problem,
not to a phase, since the inputs and outputs of one analysis must agree. The plan for
building it, phase by phase, is `sign_conventions.md`.

YYYY **The convention is a choice of normal.** Every normal quantity is measured along the
outward normal ``N`` under `TensionPositive()`, and along the inward normal ``-N`` under
`CompressionPositive()`. The normal traction ``N \cdot P N`` is then positive in tension
under the first and in compression under the second, and a normal flux is positive leaving
the body under the first and entering it under the second. The two choices are linked
through ``t = σ N``, which is why one setting governs both the stresses and the boundary.

| A positive value of | `TensionPositive()` | `CompressionPositive()` |
| --- | --- | --- |
| a traction on the global axes | along the axis | along the axis |
| a normal traction | outwards (tensile) | inwards (compressive) |
| a shear traction along a direction | along the projected direction | the same |
| a pressure (any) | compressive | compressive |
| a normal flux | leaving the body | entering the body |
| a normal displacement | outwards | inwards |
| a Robin coefficient | resists | resists |
| a stress or strain (output, initial stress) | tensile | compressive |

YYYY Only normal components and the frames built on them flip. A vector on the global axes
(a traction, a displacement, a reaction) and a shear along a given direction mean the same
under both conventions, since they have no inwards or outwards; components in a frame are
taken about the user's normal, so that the frame is right-handed under either convention
(see Frames, below). A quantity whose name fixes its sign is never
flipped either: every pressure (`ReferencePressure`, `SpatialPressure`, `BoundaryPressure`,
the `Pressure` field value) is compressive positive under both conventions, so that under
`CompressionPositive()` a pressure and a normal traction are the same number, and under
`TensionPositive()` they differ in sign while the user still enters the pressure as a
positive number.

YYYY Internally nothing changes. The residual, the laws and the libraries underneath stay
tension positive with outward normals, and `residual_sign` keeps its meaning (tractions act
on the body, normal fluxes leave it). The convention is applied, through `normal_sign`,
where user input enters (load and essential values, initial stresses) and where results
leave (output and observables). Law parameters with the units of stress (a cohesion, a
preconsolidation pressure) are magnitudes whose sign the law defines, and are not
converted.

YYYY **Normal and tangential parts.** A traction is split into its normal part, a scalar
signed by the convention (`components = Normal()`), and its tangential part, for which a
tangent frame is avoided wherever it can be. In order of preference: what depends only on
``N`` and the projector ``I - N \otimes N`` (isotropic shear springs and dashpots, such as
`NormalTangential` coefficients, rollers, shear output as a vector); a shear whose direction
the user gives as a global vector ``d``, projected onto the face and checked against
``d \parallel N`` on every facet before the analysis; and only where the two tangential
directions are treated differently, an explicit frame. Frames are right-handed about the
user's normal ``ν = s N`` (outwards under `TensionPositive()`, inwards under
`CompressionPositive()`), ``(ν, t_1, ν \times t_1)``. On a reduced mesh the in-plane
tangent is automatic (``ν`` turned a quarter turn from the first mesh axis towards the
second, so that it reverses with the convention); on a flat three-dimensional set a default
frame is chosen from the set's normal; on a curved three-dimensional set a direction or a
frame must be given, and the grid check reports a curved set under the default frame.

YYYY **Frames.** A condition writes components in a frame with `components =
FrameComponents(frame, components)`: component 1 along ``ν``, 2 along ``t_1`` and 3 along
``t_2 = ν \times t_1``, as many as the field has components. The frame says how ``t_1`` is
found:

- YYYY `AutomaticFrame()`: on a reduced mesh, the in-plane tangent of ``ν``; on a
  three-dimensional mesh, the projection of ``e_{k+1}`` (cyclically) with ``k`` the axis
  along which ``\lvert N_k \rvert`` is largest, on a flat set only;
- YYYY `ReferenceAxisFrame(a)`: the projection of ``a`` onto the face, which must not be
  (nearly) parallel to any normal of the set;
- YYYY `CylindricalFrame(a, o)`, for tunnels, boreholes and shafts about the line through
  ``o`` along ``a``: ``t_1`` is the circumferential direction ``a \times (X - o)``
  projected onto the face, under either convention. Wherever ``ν = e_r`` the frame is the
  cylindrical basis ``(e_r, e_θ, e_z)``: on a tunnel or borehole wall under
  `CompressionPositive()` and on the outer surface of a cylinder under `TensionPositive()`;
  where ``ν = -e_r`` it is ``(-e_r, e_θ, -e_z)``, and on an end face it is ``(\pm e_z,
  e_θ, \mp e_r)``. A point on the axis, and a facet in a radial plane, are reported;
- YYYY `PrescribedFrame(f)`: ``t_1 = f(X, ν)``, checked at every quadrature point of the set
  to be of unit length and normal to ``ν``.

YYYY A natural traction in a frame takes one value per selected component and loads ``c_1 ν
+ c_2 t_1 + c_3 t_2``. Component 1 overlaps `Normal()`, components 2 and 3 overlap
`Tangential(...)`, and the tangential components of two different frames are taken to
overlap. Essential conditions in a frame (affine constraints) and Robin coefficients
diagonal in a frame are not yet built.

YYYY A frame is not a way to give the tangential components a meaning independent of the
face. Under `TensionPositive()`, in a uniform simple shear, ``σ = τ (e_1 \otimes e_2 +
e_2 \otimes e_1)``, the automatic frames of the faces ``N = \pm e_1`` share ``t_1 =
e_2`` and have opposite ``t_2 = \pm e_3``; the traction ``σ N = \pm τ e_2`` then has the
component ``\pm τ`` along ``t_1``, which changes sign between the two faces. On the faces
``N = \pm e_2`` the
frames share ``t_1 = e_3`` and have ``t_2 = \pm e_1``; the traction ``\pm τ e_1`` has the
component ``+τ`` along ``t_2`` on both. Any right-handed frame does the same: a component
along a tangent the two faces share changes sign with the traction, and one along
``ν \times t_1`` keeps it, so a uniform stress state is not written with the same frame
components on opposite faces. The same holds under `CompressionPositive()`, with every
frame built on ``-N``.

## Follower loads

A load is a follower when it is given per unit current area, or when its direction follows
the deformation. Three changes make these first-class.

1. **Tags.** `SpatialTraction` stays for a force per unit current area in a fixed spatial
direction. A pressure, the most common follower load, gets its own tag, `SpatialPressure`:
its value is a scalar ``p``, its traction ``-p \, n`` per unit current area, and it is
conjugate to `ValueTrace`. (`BoundaryPressure` is already taken by mixed ``H(\mathrm{div})``
formulations, where it is conjugate to `NormalComponentTrace`.) 2. **Natural conditions are
compiled to boundary terms.** A `NaturalBC` becomes `Term(Variation(Value(field)), load,
measure)`: over `ReferenceBoundary` for a dead load, and over `CurrentBoundary` (Nanson's
formula, ``n \, \mathrm{d}a = J F^{-T} N \, \mathrm{d}A``) for a follower load. The load
stiffness then comes from the same linearisation as every other term, and the measure-aware
linearity and coupling analyses treat it without a special case, so `is_follower_load` is
retired. 3. **Values may depend on the current position.** A follower load's value may
depend on the current position ``x = X + u`` as well as on ``(X, t)``, as a hydrostatic
pressure ``p = ρ g (h - x_3)`` on a deforming body does. The dependence is declared and
differentiable, so it enters the load stiffness. Dead loads, and every essential value,
remain functions of ``(X, t)`` only.

A pressure's load stiffness is not symmetric in general (it is for closed surfaces and some
support conditions), so a follower load marks the global tangent as non-symmetric, and a
symmetric factorisation is not chosen.

Natural conditions are compiled to boundary terms (`condition_term`); an edge force of a
second-gradient continuum is integrated over an edge measure, and is a dead load, so it
changes neither linearity nor coupling. The test side of a term whose trace is not the value
(a double force, a pressure on a flux field) is a `BoundaryTrace(field, trace)`. Under
`SmallStrain` the follower tags reduce to their reference counterparts through
`canonical_quantity`, and the problem is linear again.

## Robin values and boundary terms

A Robin condition is a natural condition whose quantity is affine in the trace it works
against, so it is written as a natural condition with a `Robin` value:

```julia
NaturalBC(:T; on = :outer, quantity = ReferenceNormalFlux(),
          value = Robin(h; reference = T_∞, offset = q_0))
```

YYYY which loads ``q_n = h (T - T_∞) + q_0``. The coefficient multiplies the unknown and so
enters the tangent, so it may vary over the face but not in time (see
[Coefficients](@ref "Coefficients")); the reference and the offset are prescriptions of
``(X, t)``, since they only enter the right-hand side; the load is affine in its trace. An
imposed flux on a convective face is the offset, not a second condition.

YYYY **The coefficient is physical: a positive coefficient resists.** A Robin value of
coefficient ``h`` loads ``Q = σ_Q \, h \, (v - v_\text{ref}) + Q_0``, with ``σ_Q`` the
`residual_sign` of its quantity, so that whatever the quantity its contribution to the
residual is ``+h ∫ δv \cdot (v - v_\text{ref})``, and a positive coefficient adds a positive
term to the tangent. A normal flux leaves the body (``σ_Q = +1``), so a convective face
`Robin(h; reference = T_∞)` loses heat when ``T > T_∞``; a traction acts on the body
(``σ_Q = -1``), so an elastic support of stiffness ``k`` is `Robin(k; reference = u_∞)`,
which loads ``t = -k (u - u_∞)``. The user never chooses the sign; the code supplies it
from the quantity (see [Sign conventions](@ref)).

Because the value works against whatever trace its condition does, the same form covers
every conjugate pair: on a mixed Darcy outlet the pressure is the natural quantity and the
normal component of the flux the trace, so `NaturalBC(:q; on = :outlet, quantity =
BoundaryPressure(), value = Robin(c; reference = p_∞))` is a Robin outlet with no extra
machinery. Per unit current area (with a follower quantity) the Robin load is integrated
over the current boundary like any follower load.

Loads that depend on the solution in other ways are boundary terms written in an equation.
Trace status counts any boundary term whose test side is `Variation(Value(field))` as
loading that field's value trace on its facet set (`LoadedByTerm`), so the face is not
reported as defaulted to zero, and it is not an error in strict mode. Such a term may share
a key with a natural condition, since both are boundary integrals and their sum is explicit
in the weak form; a term on a key that an essential condition prescribes is reported. A
boundary term over the whole boundary (no `on`) loads whatever no condition covers, and is
never in conflict, since writing ``∫_{∂Ω}`` while part of the boundary is constrained is
ordinary practice.

### Robin values of rates

YYYY A Robin value may act on a time derivative of its trace as well as on the trace
itself. `Robin(h; order = k, reference, offset)` loads

```math
Q = σ_Q \, h \, \left( v^{(k)} - v^{(k)}_\text{ref} \right) + Q_0 ,
```

YYYY where ``v^{(k)}`` is the ``k``-th rate of the trace, the reference is a prescription of
that rate (a velocity, for `order = 1`), and ``σ_Q`` is the sign that makes a positive
coefficient resist, as above. The default, `order = 0`, is the Robin value above. Order 1
is a dashpot: a viscous boundary (see [Absorbing boundaries](@ref)). Order 2 is a mass
carried by the boundary, such as the added mass of the water on a dam face in Westergaard's
approximation, `Robin(m; order = 2)`.

YYYY A spring and a dashpot on one face are one condition with two orders, written as pairs
of an order and a coefficient, with the references given in the same way:

```julia
Robin((0 => k, 1 => c); reference = (0 => u_ff, 1 => v_ff), offset = t_ff)
```

which loads ``-k (u - u_\text{ff}) - c (\dot{u} - v_\text{ff}) + t_\text{ff}``. The
single-order form is shorthand for a single pair. The references are given per order, rather
than as one prescription differentiated in time, because a free field is usually known as a
displacement and a velocity separately, and a tabulated reference has no useful second
derivative. An order without a reference has a reference of zero.

YYYY A rate on the boundary is integrated by the field's own integrator, as it is in the
bulk. A natural condition compiles to a boundary term (`condition_term`), and the load of
order ``k`` reads `Rate(Value(field); order = k)` (or the rate of its `BoundaryTrace`),
whose value is ``v^{(k)}_{n+1} = a_k \, v_{n+1} + h_n``, with ``a_k`` from `rate_factor`. So
the history it needs is found by `history_requirements` like that of any other rate, no
boundary state is stored, and under generalised-α the rate is read at the integrator's
evaluation point, as in the bulk. The verification checks that the integrator defines every
order that a Robin value uses: a `Steady` field admits only order 0, a `QuasiStatic` field
the orders its rate scheme defines (so a dashpot may act in a quasi-static analysis), and
`BackwardEuler` orders 0 and 1.

YYYY The load is affine in the unknowns, so a Robin value of a rate keeps a problem linear
and its factorisation cached. As for an affine volume term, the slope of each order (its
coefficient, paired with the test and trial functions over the face) is assembled once and
scaled by its integrator's factor ``a_k``, so a change of step length does not reassemble
it. A symmetric coefficient keeps the tangent symmetric.

### Coefficients

YYYY A coefficient multiplies the unknown, so it enters the tangent, and it may depend
neither on time nor on the solution. It may vary over the face, and may distinguish the
normal from the tangential directions:

- YYYY a number, the same everywhere on the face;
- YYYY a `SpatiallyVarying` prescription of ``X``, such as the impedance of a far-field
  boundary that crosses several soil layers;
- YYYY for the value trace of a vector field, `NormalTangential(h_n, h_t)`, whose two
  coefficients are each a number or a `SpatiallyVarying` prescription, and which stands for

  ```math
  h_n \, N \otimes N + h_t \left( I - N \otimes N \right) ,
  ```

  with ``N`` the lifted reference normal of the facet.

YYYY A coefficient that varies in space changes the tangent from point to point, but not
from step to step, so the tangent is cached as it is for a `SpatiallyVarying` law parameter,
and the automatic quadrature adds a degree of 1 for it. `NormalTangential` acts on every
component of the trace (the split means nothing for a selection of Cartesian components),
and only with a reference quantity (or a spatial one under small strains, where the two
agree). With a follower quantity its normal would be the current one, whose dependence on
the motion would have to enter the load stiffness; that is not yet designed. For now both
of its coefficients are numbers. Like a number, it is unaffected by the sign convention:
its normal part pairs ``u \cdot N`` with a load along ``N``, and the two flip together.

## Absorbing boundaries

YYYY A truncated domain in a dynamic analysis needs its artificial boundary to let waves
leave. The local viscous boundary of Lysmer and Kuhlemeyer (1969) is a Robin value of the
velocity, with the impedances of the pressure and shear waves on the normal and tangential
components:

```julia
NaturalBC(
    :u;
    on = :far_field,
    quantity = ReferenceTraction(),
    value = Robin(
        NormalTangential(ρ*c_p, ρ*c_s);
        order = 1,
        reference = v_ff,
        offset = t_ff,
    ),
)
```

YYYY With `reference` and `offset` left at zero the boundary only absorbs. Given the
velocity ``v_\text{ff}`` and traction ``t_\text{ff}`` of the free field (from a
one-dimensional site response, for example), it also lets an incoming wave into the domain,
which is the usual way of applying an earthquake at a truncated boundary (Joyner and Chen,
1975). A spring–dashpot (viscoelastic) boundary adds an order-0 coefficient to the same
value. Under finite strains the boundary is a dead load per unit reference area, which is
appropriate because it is placed far enough away that the strains there are small.

YYYY A viscous boundary absorbs plane waves exactly only at normal incidence, reflects more
as the incidence grazes, and does little for surface waves. A perfectly matched layer (PML)
absorbs at every angle of incidence, but it is not a boundary condition: it is a layer of
the mesh in which the equations of motion are modified by a complex stretching of the
coordinates. In Hamersley it is written with what the formulation already offers: terms
restricted to the layer's cells (`on = :pml`), the damping profile given as
`SpatiallyVarying` parameters of their laws, the memory variables (time integrals of the
strain, as in Basu and Chopra, 2003) held as the internal state of those laws, and, in the
mixed displacement–stress forms (Kucukcoban and Kallivokas, 2011), an auxiliary stress field
defined only on the layer (see the architecture page, Fields on part of the body). The
stresses of a PML are not conjugate to the strain in the usual sense, so they carry tags of
their own, and its tangent is not symmetric. The outer face of a layer may itself be closed
with a viscous boundary, which absorbs what the layer did not.

YYYY Higher-order local conditions (those of Engquist and Majda, of Higdon, and the
auxiliary-variable forms of Hagstrom and Warburton) need derivatives along the boundary or
fields that live only on it. Exact non-reflecting conditions (Dirichlet-to-Neumann maps, or
coupling to boundary elements) couple every point of the boundary to every other. Neither is
covered by this design.

## *When*: phases and triggers

A schedule is a sequence of phases. Each phase lists the conditions that change and the
trigger that ends it.

```julia
Phase(name; conditions = (...), until = AtTime(t) | When(observable, threshold) | Never())
```

**Inheritance and replacement.** Each phase inherits the conditions of the previous one. A
condition replaces an inherited one with the same key (region, field, trace, component), and
`Release(field; on, components)` returns a key to the homogeneous natural default. Swapping
a face from traction to displacement control is then a single condition in the new phase,
and because keys are per component, an essential condition on ``u_z`` replaces only the
``z`` component of an inherited traction. `explain` prints every phase in full, so that the
inherited set never has to be reconstructed by hand.

**Triggers.**

- `AtTime(t)`: the step controller shortens the last step of the phase so that it lands
exactly on ``t``.
- `When(observable, threshold)`: the phase ends when a monitored quantity crosses a value.
Observables are functionals declared in the formulation: the resultant reaction on a region
(`Reaction(:u; on = :bottom, component = 3)`), the average of a trace over a region
(`Average(:u; on = :top, component = 3)`), the resultant of a natural condition, or a
reaction or position of a rigid body. When a step crosses the threshold, the step controller
locates the crossing by cutting the step (bisection or a secant on ``Δt``) to within a
tolerance.
- `Never()`: the last phase runs to the end of the analysis.

**What happens at a phase boundary.** At the start of a phase the runtime resolves every
`Hold()` from the committed solution, rebuilds the constraint handler if the constrained set
has changed, and continues. Because `FactorisationKey` already includes the set of
constrained degrees of freedom, a cached factorisation is refreshed automatically.

**One phase is the default.** `Problem(...; boundary_conditions = (...))` stays as it is,
and means a single phase, called `default`, that never ends. `Problem(...; schedule =
Schedule(phases...))` is the general form; giving both is an error.
`phase_conditions(problem, phase)` returns the conditions of a phase (by name or position)
after inheritance.

**Linearity and strategy per phase.** `is_affine(problem, phase)` and
`default_strategy(problem, phase)` look at one phase; `is_affine(problem)` and
`default_strategy(problem)` require every phase to be affine. The coupling pattern is the
union over every phase, so that it is built once.

## Rigid bodies and rigid ties

Rigid bodies are built on [Global unknowns](@ref).

A constraint that follows the *current* orientation of a face, such as "no tangential
displacement in the plane of the rotated face", cannot be written node by node. Displacement
is measured from the reference position, so a rigid rotation of the face already gives every
node a tangential displacement; and the current tangent plane belongs to the deformed
surface, so it depends on the neighbouring nodes. What such a condition means physically is
that the face does not slip relative to something rigid: a platen.

A platen that the face stays in contact with and sticks to moves the face rigidly. So under
those two assumptions, contact against a rigid platen is exactly a rigid tie, and needs
neither a contact solver nor a penalty.

**Rigid bodies.** `RigidBody(:top_platen)` declares a body with its own unknowns: a
translation ``u_c`` and a rotation ``θ`` (three and three in 3D, two and one in 2D). These
are global unknowns, not cell fields (see [Global unknowns](@ref)).

**Rigid ties.** `RigidTie(:u; on = :top, body = :top_platen)` ties every point of the region
to the body,

```math
u(X) = u_c + \left( R(θ) - I \right) (X - X_c),
```

with ``X_c`` the centroid of the region unless given. The tie is imposed by elimination: the
face degrees of freedom are expressed in terms of the body's. Under small rotations ``R ≈ I
+ [θ]_×`` and the tie is affine (a set of `AffineConstraint`s with fixed coefficients), so
under `SmallStrain` the problem stays linear. Under finite rotations the tie is nonlinear;
its linearisation, ``δu = δu_c + δθ × R(θ)(X - X_c)``, refreshes the constraint coefficients
at every Newton iterate, and the second derivative of ``R``, contracted with the face's
reactions, adds a rotational geometric stiffness for quadratic convergence. For trace
status, the tie prescribes the value trace of the region; it couples the face's degrees of
freedom to the body's in the sparsity pattern.

**Conditions on a body.** Each unknown of a body takes an ordinary essential or natural
condition, with the same value prescriptions, phases and `Hold()` as everything else, and is
free (natural with zero force or moment) unless one is given. A `frame` keyword says whether
components are in the laboratory frame (`Lab()`, a piston pushing along a fixed axis) or in
the body's own rotated frame (`Body()`, where the translation is ``u_c = R(θ) \tilde{u}``
and conditions apply to ``\tilde{u}``). A force along the body's own axis is a follower
force on the body, with its load stiffness through ``θ``.

| Laboratory condition | Condition on the body |
| --- | --- |
| displacement control along the axis | essential on the axial translation |
| force control along the axis | natural on the axial translation (one resultant force) |
| ball seat (free to tilt) | natural, zero moment, on the tilting rotations (the default) |
| fixed seat | essential on the rotations |
| laterally guided platen | essential on the tangential translations |

Because these are single unknowns, `Hold()` on a body holds one reaction or position, the
follower complications of holding a field do not arise, and `When` triggers can name the
quantities measured in the laboratory directly.

**Assumption checks.** Contact and stick are assumptions, so they are checked after every
converged step rather than enforced: `RigidTie(...; check = StickAndContact(μ = 0.5))`
recovers the traction on the face from the reactions, and reports where and when the normal
traction stops being compressive (lift-off) or the tangential traction exceeds ``μ`` times
the normal traction (slip). The model stays free of contact, and it says when it stops being
valid.

**Limits.** This models rigid platens. A flexible membrane, slip once friction is exceeded,
or contact between deformable bodies are contact problems, which Hamersley does not solve. A
face that slides along a curved rigid surface (``φ(X + u) = 0``) is a nonlinear equality
constraint that needs multipliers on the boundary, which would be fields that live only on
the boundary; this design does not cover them.

### Example: a triaxial test with a rotating top platen

```julia
platen = RigidBody(:top_platen)

schedule = Schedule(
    Phase(
        :isotropic_compression;
        conditions = (
            EssentialBC(:u; on = :bottom, value = (0.0, 0.0, 0.0)),
            RigidTie(:u; on = :top, body = :top_platen, check = StickAndContact(μ = 0.5)),
            # The cell pressure acts on the deformed membrane, so it is a follower load.
            NaturalBC(
                :u;
                on = :lateral,
                quantity = SpatialPressure(),
                value = Tabulated((0.0, 1.0), (0.0, 200.0e3)),
            ),
            NaturalBC(
                :top_platen;
                component = Translation(3),
                frame = Body(),
                value = Tabulated((0.0, 1.0), (0.0, -200.0e3*specimen_area)),
            ),
        ),
        until = AtTime(1.0),
    ),
    Phase(
        :shearing;
        # Switch the platen from force to displacement control where it stopped. The
        # rotations stay free (a ball seat), and the cell pressure is inherited.
        conditions = (
            EssentialBC(
                :top_platen;
                component = Translation(3),
                frame = Body(),
                value = PrescribedRate((X, t) -> -1.0e-4; initial = Hold()),
            ),
        ),
        until = When(Position(:top_platen, Translation(3); frame = Body()), -0.02),
    ),
)

problem = Problem(;
    fields = (u,),
    equations = (momentum,),
    rigid_bodies = (platen,),
    schedule = schedule,
    kinematics = FiniteStrain(motion = :u),
    # The test is quasi-static, but the platen is driven at a rate in the second phase,
    # which its integrator integrates.
    time_integration = (u = QuasiStatic(), top_platen = QuasiStatic()),
)
```

## Periodicity

Periodicity constrains two regions against each other. It is neither essential nor natural
on either region alone, but it is an essential condition on the pair (see [Kinds of
condition](@ref)), so claims, conflicts, inheritance and releases treat it like any other.

```julia
PeriodicBC(field; mirror, image, components = all, transform = nothing, offset = nothing)
```

- `transform` maps mirror points to image points; by default it is found from the facet
sets (Ferrite's `collect_periodic_facets`).
- `offset` makes the condition inhomogeneous:
``u(X_\text{image}) = u(X_\text{mirror}) + \bar{G}\,(X_\text{image} - X_\text{mirror})``,
where ``\bar{G}`` is a macroscopic gradient. Under `SmallStrain` it is ``\bar{ε}``; under
`FiniteStrain`, total Lagrangian, it is ``\bar{F} - I`` in reference coordinates. A
prescribed gradient is given as a value prescription (`MacroGradient(value)`), and Ferrite's
`PeriodicDirichlet` accepts it for periodicity aligned with the axes; other cases go through
`AffineConstraint`s. A gradient that is partly unknown (stress-controlled homogenisation)
makes its unknown components global unknowns, with the average stress as their conjugate
conditions.
- Both regions get a new trace status, `Paired()`, for the paired components: their
boundary terms cancel, so neither is reported as defaulted to zero, and in strict mode
neither is an error.
- Pinning a point of a periodic boundary (the usual way to remove rigid translations) is
allowed; the compile step applies it to the master degree of freedom of the pair.
- The constraints couple degrees of freedom across the body, so the sparsity pattern
includes them (Ferrite's `add_constraint_entries!`).

YYYY As built (`discretisation/constraints.jl`), with prescribed offsets on Cartesian
components. The periodic conditions of a phase are grouped by field and components, and
the pairs of a group are handed to one Ferrite `PeriodicDirichlet`, which untangles the
chains where pairs meet (the four corners of a square all follow one); the pairs of a
group share one `MacroGradient`, which must be the same object when it is a function.
Ferrite's pairs become `AffineConstraint`s ``u_c = u_m + h``, with ``h = (\bar{G}(X_c -
X_m))_k`` written at every step, so ``\bar{G}`` may change in time. A Cartesian condition
on a constrained point is moved onto the master, which gets the pinned value less ``h``; a
master prescribed as well must agree, or the conflict is an error. The grid check reports
sets that do not pair up. Not yet built: unknown gradients (global unknowns), rotational
periodicity, periodic pairs on a field defined on part of the body, a normal or tangential
condition on a paired point, and different components of one field paired on sets that
meet.

## Global unknowns

YYYY Rigid bodies and unknown macroscopic gradients both need unknowns that belong to no
cell: a handful of scalars, each with an ordinary essential or natural condition, coupled to
the cell degrees of freedom through constraints. These are Ferrite's mesh-free
`AlgebraicVariable`s (Ferrite 1.7 and later), added to the same `DofHandler` as the
fields, so that Hamersley does not keep a layer of its own. Their entries in the sparsity
pattern come from Ferrite's coupling descriptors. The elimination of the tied or periodic
degrees of freedom in terms of them is a set of `AffineConstraint`s, and so is an essential
condition on one of them, since Ferrite's `Dirichlet` acts only on fields defined over
cells. Both features are built on them.

YYYY Each global unknown is given an integrator, under the name of its body, as a field is
(see the time-integration design page), so that its rates, and the rates prescribed on it,
are integrated like those of a field.

## Verification

The formulation verification checks every phase, after inheritance, as a problem in its own
right; when there are several phases, a message that belongs to one names it ("in phase
shearing, …"). Every condition is checked once, as it was written. Rule 8 covers the
following.

YYYY 1. **Conflicts.** In each phase, every key (region, field, trace, component) has at
most one claim that excludes the others: an essential condition together with anything, or
two natural conditions (Robin values included), on overlapping components are reported. (Two
tractions on one key could be superposed, but an explicit sum is clearer than a silent one.)
Discrete conditions (two pins of the same vertex set) are checked too. 2. **Schedules.**
Phase names are unique; `AtTime` triggers strictly increase; only the last phase may never
end; a `Release` must remove something the phase inherits. 3. **Regions.** A condition acts
on a kind of region that can carry it: area loads on facets, edge forces on edges, a value
anywhere, other traces on facets. Values at points and along edges are discrete, and are not
checked against the derived traces (so a pressure field can be pinned at a point). 4.
**Components and values.** Selections are well formed, scalars are not given components, and
constant and tabulated values have the right shape. 5. **Follower values.** Only a follower
load may depend on the current position. 6. **Robin values.** Only a natural condition takes
one; its coefficients are finite and depend on neither time nor the solution; its orders are
distinct, and every order with a reference has a coefficient; its references and offset have
the shape of the value and do not themselves depend on the solution; a `NormalTangential`
coefficient acts on every component of the value trace of a vector field, with a reference
quantity; in strict mode, its coefficients are not negative. 7. **Rates.** The time
integrator defines the order of every `PrescribedRate`, and every order of every `Robin`
value. 8. **Held values.** A `Hold()` in the first phase has an initial solution to read. 9.
**Rigid bodies.** Every tied body is declared, every condition on a body names one of its
unknowns, and `frame = Body()` is used only for translations and forces.

## Decisions

These were agreed in discussion and are recorded here so that they are not reopened by
accident.

- Phases **inherit** conditions, and replace them by key.
- Prescribed values see ``(X, t)`` only, except for follower loads (which may also see the
current position) and `Hold()`.
- Two natural conditions on one key are **not superposed**; a boundary term may share a key
with a natural condition.
- The solver strategy is chosen **per phase**.
- **No penalties and no contact solver.** Constraints are exact, by elimination; the
assumptions that replace contact are checked after each step.
- Conditions are classified as **essential or natural** by how they enter the weak form;
Dirichlet, Neumann and Robin name forms of value. A Robin condition is a `Robin` value of a
natural condition, so at most one natural condition loads each component, with no exception.
- YYYY A Robin value may act on the rates of its trace as well as on the trace (a dashpot, a
  boundary mass), and a spring and a dashpot on one face are one `Robin` value of two
  orders, not two conditions. Rates on the boundary are integrated by the field's own
  integrator.
- YYYY **A prescribed rate is integrated by the integrator of the unknown it constrains**,
  whatever that integrator is, `QuasiStatic()` included, and never by a scheme of the
  boundary's own. A `Steady()` field has no rates, so it takes no prescribed rate.
- YYYY **Global unknowns are Ferrite `AlgebraicVariable`s**, constrained through
  `AffineConstraint`s, rather than a layer that Hamersley keeps itself.
- YYYY Absorbing boundaries are viscous Robin values. A perfectly matched layer is not a
  boundary condition but a layer of the mesh, written with ordinary terms, laws and fields
  restricted to its cells.
- YYYY **Internally, the residual is the internal virtual work less the loads that act on
  the body, plus the fluxes that leave it.** Each boundary quantity declares which
  (`residual_sign`): tractions, pressures, double forces and edge forces act on the body and
  enter with a minus sign; normal fluxes, positive outwards, enter with a plus sign. This is
  the internal representation, which the user's sign convention is converted into.
- YYYY **One sign convention per problem, chosen by the user**, `TensionPositive()` or
  `CompressionPositive()`. It is a choice of normal: every normal quantity is measured along
  the outward normal under the first and the inward normal under the second. Only normal
  components, and the frames built on that normal, flip; vectors on the global axes and
  shears along a given direction never do, and quantities whose name fixes their sign
  (pressures) are compressive positive under both.
- YYYY **Robin coefficients are physical**: a positive coefficient resists, whatever the
  quantity and the convention, and the code supplies the sign the residual needs. So
  `Robin(k; reference = u_∞)` is an elastic support and `Robin(h; reference = T_∞)` a
  convective face.
- YYYY **Tangential quantities avoid a frame wherever they can**: first what depends only on
  the normal (isotropic springs and dashpots, rollers), then a shear whose direction is a
  global vector projected onto the face, and only then an explicit frame.
