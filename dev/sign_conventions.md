# Sign conventions and boundary frames: implementation plan

YYYY This page is the plan for a user-facing sign convention (tension positive or
compression positive) and for how the normal and tangential parts of boundary quantities
are specified. It records what was agreed in discussion, then sets out the work in phases,
each with the files it touches, the tests that close it and what it waits on. Once a phase
is built, its design moves into `boundary_conditions.md` (and `architecture.md` where it
concerns outputs), what remains of it is listed in `TODO.md`, and this page shrinks
accordingly; when nothing is left it is deleted.

---

## Decisions

YYYY These were agreed, and are what the phases below implement.

- YYYY **One problem-wide convention, chosen by the user.** `Problem(...; sign_convention =
  TensionPositive())` or `CompressionPositive()`. It is a property of the problem, not of a
  phase, and it is a type parameter (as the kinematic assumption and the reduction are), so
  that it costs nothing at run time.
- YYYY **The convention is a choice of normal.** Every *normal* quantity is measured along
  the outward normal ``N`` under `TensionPositive()` and along the inward normal ``-N``
  under `CompressionPositive()`. So the normal traction ``N \cdot P N`` is positive in
  tension under the first and in compression under the second, and a normal flux is
  positive leaving the body under the first and entering it under the second.
- YYYY **Only normal components flip.** Vectors given on the global axes (tractions,
  displacements, edge forces, reactions on the axes) mean the same thing under both
  conventions. Tangential components are never flipped by the convention.
- YYYY **Quantities whose name fixes their sign never flip.** A pressure
  (`ReferencePressure`, `SpatialPressure`, `BoundaryPressure`, the `Pressure` field value,
  a mean effective stress) is compressive positive under both conventions. Under
  `CompressionPositive()` a pressure and a normal traction are the same number; under
  `TensionPositive()` they differ in sign, and the user still enters a pressure as a
  positive number.
- YYYY **Internally nothing changes.** The residual, the laws, Ferrite and Tensors.jl stay
  tension positive with outward normals, and `residual_sign` keeps its present meaning
  (tractions act on the body, normal fluxes leave it). The convention is applied where user
  input enters (load values, essential values, initial stresses) and where results leave
  (output, observables), and nowhere else.
- YYYY **Robin coefficients are physical.** A positive coefficient always resists a
  departure of the trace from its reference, whatever the quantity and whatever the
  convention: a spring is `Robin(k)`, a convective face `Robin(h)`, a dashpot
  `Robin(c; order = 1)`, a boundary mass `Robin(m; order = 2)`, and the Lysmer–Kuhlemeyer
  boundary `NormalTangential(ρ*c_p, ρ*c_s)`. The sign the residual needs is supplied by the
  code.
- YYYY **Tractions are split into a normal part and a tangential part, and a tangent frame
  is avoided wherever it can be.** In order of preference: (1) what depends only on ``N``
  and the projector ``I - N \otimes N`` (isotropic shear springs and dashpots, rollers,
  shear output as a vector); (2) a shear load whose direction the user gives as a global
  vector, projected onto the face; (3) an explicit frame, only where the two tangential
  directions are treated differently.
- YYYY **Frames are built from the outward normal and are right-handed**, ``(N, t_1, t_2)``
  with ``t_2 = N \times t_1``. The convention flips the sign of the normal component only,
  and never the tangents.
- YYYY **Defaults for a frame.** On a reduced mesh it is automatic. On a flat
  three-dimensional boundary set it is automatic (from the set's normal, by the cyclic rule
  below) and recorded where the user can see it. On a curved three-dimensional set there is
  no default: a frame or a direction must be given.

## The rule as the user sees it

YYYY Every entry below is what a positive value means.

| Quantity | `TensionPositive()` | `CompressionPositive()` |
| --- | --- | --- |
| traction on the global axes | along the axis | along the axis |
| normal traction (`components = Normal()`) | outwards (tensile) | inwards (compressive) |
| shear traction (`Tangential(direction = d)`) | along projected ``d`` | the same |
| pressure (any) | compressive | compressive |
| normal flux | leaving the body | entering the body |
| normal displacement (`Normal()`) | outwards | inwards |
| Robin coefficient | resists | resists |
| stress and strain output | tensile | compressive |
| initial (in situ) stress | tensile | compressive |
| sources and body forces | supplied, along the axis | the same |

## The internal representation

YYYY A function `normal_sign(convention)` returns ``+1`` for `TensionPositive()` and ``-1``
for `CompressionPositive()`, and is the only place the convention becomes a number. User
values are converted into the internal (tension positive, outward) form when a load is
lowered and shaped:

- YYYY a normal traction ``τ_n`` becomes the traction ``s \, τ_n \, N``, with ``s`` the
  normal sign;
- YYYY a normal flux ``q`` becomes the outward flux ``s \, q``;
- YYYY a pressure ``p`` becomes ``-p \, N`` as now, whatever ``s``;
- YYYY a traction on the global axes is used as given;
- YYYY a Robin value of coefficient ``c`` loads ``Q = σ_Q \, c \, (v - v_\text{ref}) +
  Q_0``, with ``σ_Q`` the `residual_sign` of its quantity, so that its contribution to the
  residual is ``+c ∫ δv \cdot (v - v_\text{ref})`` for every quantity: a positive
  coefficient always adds a positive term to the tangent. The offset ``Q_0`` is converted
  like any other value of the quantity (so it flips for a normal flux or a normal traction,
  and not for a traction on the axes). On `components = Normal()` the trace ``u \cdot (s
  N)`` and the load along ``s N`` flip together, so the coefficient is the same under both
  conventions.

YYYY Results are converted back on the way out: stress and strain tensors are multiplied by
``s``, normal components of reactions and boundary fluxes are measured along ``s N``, and
anything named as a pressure is left alone.

---

## Phases 0 to 2: built

YYYY The decisions are recorded in `boundary_conditions.md` (Sign conventions, the Robin
sections, Verification and Decisions) and `TODO.md`. `Problem` takes `sign_convention =
TensionPositive()` (the default) or `CompressionPositive()` (`core/sign_conventions.jl`),
`explain` reports it, and nothing yet reads it. Robin coefficients are physical: a Robin
value is evaluated by `robin_value` with the quantity it loads, its slope is
`robin_slope` (``σ_Q h``), and `prescribed_value` refuses a Robin value, since it cannot
know the sign. A negative coefficient is reported in strict mode (`strict_boundaries =
true`) and allowed otherwise.

## Phase 3: built

YYYY The convention acts on loads. `LoadNode` carries the component selection of its
condition and the normal sign ``s`` of the problem; `convention_factor` converts a normal
flux and a traction on `components = Normal()` by ``s`` (and nothing else), and for a Robin
value only the offset is converted (`robin_value`'s `offset_factor`). A traction on
`Normal()` takes a scalar and loads ``s \, τ_n \, n_0`` along the lifted reference
normal, on every component of the field. The kernels refuse a pressure on `Normal()`, a
load on components of the normal contraction (`Normal(k)`), and a Robin value on
`Normal()`, which waits on `NormalTangential` (Phase 5); a spatial normal traction under
finite strains is refused as a follower load, as before. `BoundaryPressure` is
compressive positive under both conventions; its `residual_sign` still waits on the mixed
volume term (`TODO.md` section 8). Essential `Normal()` values and outputs are Phase 6.

## Phase 4: directed shear loads and the two-dimensional tangent

YYYY Case (2) of the preference order, and the automatic tangent of reduced meshes.

- YYYY `src/core/regions.jl`: `Tangential(; direction = nothing)`. With a direction ``d``
  (a tuple of three numbers on the global axes) a natural condition on `Tangential(...)`
  prescribes the whole tangential traction: a scalar ``τ`` along the projection of ``d``,

  ```math
  s = τ \, \frac{(I - N \otimes N) \, d}{\lVert (I - N \otimes N) \, d \rVert} ,
  ```

  and zero across it. It claims every tangential component, so it overlaps `Tangential()`
  and any other `Tangential(direction = ...)`, and never `Normal()`. Two shear loads in two
  directions on one face are therefore one condition of a frame (Phase 7), not two.
- YYYY Reduced meshes: on a mesh whose axes are ``(a, b)`` (``(1, 2)`` in plane strain,
  ``(1, 3)`` axisymmetric) the in-plane tangent is ``N`` turned a quarter turn from axis
  ``a`` towards axis ``b``, ``t_1 = -N_b \, e_a + N_a \, e_b``, which gives ``t_1 = e_2``
  on a face with ``N = e_1`` in plane strain and ``t_1 = e_z`` on the outer face of an
  axisymmetric body. On these meshes `Tangential()` without a direction takes a scalar
  along ``t_1``. Under `UniaxialStrain()` there is no tangential component, and a
  tangential selection is reported.
- YYYY Three-dimensional meshes: `Tangential()` without a direction is accepted with a
  value of zero (the homogeneous natural condition, which needs no frame) and otherwise
  reported, asking for a direction or a frame.
- YYYY `src/discretisation/grids.jl`: `grid_issues` checks every directed condition against
  every facet of its set, and reports one whose ``\lVert (I - N \otimes N) \, \hat{d}
  \rVert`` falls below a named tolerance anywhere, naming the set and the worst facet. This
  turns ``d \parallel N`` into an input error rather than a silent division by zero.
- YYYY `src/assembly/evaluation.jl`: `shaped_load` for `Tangential(direction = d)` and for
  the two-dimensional tangent, from the lifted normal; `vertex_issue` admits both.
- YYYY Tests: on a face inclined in the ``x``–``z`` plane, a shear with ``d = e_z`` loads
  down the slope with magnitude ``τ``; ``d = N`` on a flat face is reported by
  `grid_issues`; a `Normal()` load and a `Tangential(direction = d)` load on one face are
  not in conflict, and two directed shears are; the two-dimensional tangent on each edge of
  a square, in plane strain and axisymmetric; `Tangential()` with a non-zero value on a
  three-dimensional face is reported.

## Phase 5: normal and tangential Robin coefficients

YYYY Case (1) of the preference order, already designed (`boundary_conditions.md`,
*Coefficients*) and listed in `TODO.md` section 8, now with positive coefficients.

- YYYY `src/core/prescriptions.jl`: `NormalTangential(c_n, c_t)`, standing for ``c_n \, N
  \otimes N + c_t \, (I - N \otimes N)``, as a Robin coefficient on the value trace of a
  vector field with a reference quantity. The coefficient of `Robin` widens from
  `Float64` to a number or a `NormalTangential`; `SpatiallyVarying` coefficients come with
  the same item of `TODO.md` and are not part of this plan.
- YYYY Under the convention, a `NormalTangential` coefficient is unaffected: the normal
  part pairs ``u \cdot N`` with a load along ``N``, and both flip together.
- YYYY Tests: the tangent of a `NormalTangential` support is ``c_n`` along ``N`` and
  ``c_t`` across it on an oblique face; it is the same under both conventions; it is
  consistent. Once Robin values of rates exist (`TODO.md` section 8), the Lysmer–Kuhlemeyer
  example of `boundary_conditions.md` is a test with `NormalTangential(ρ*c_p, ρ*c_s)`.

## Phase 6: essential values, outputs and initial stresses

YYYY The rest of the convention, each piece built with the runtime item it belongs to.

- YYYY Essential `Normal()` values (with the constraint handler, `TODO.md` section 2): the
  prescribed ``u \cdot N`` is measured along ``s N``. The same holds for the essential
  `NormalComponentTrace` of an ``H(\mathrm{div})`` flux field when that family exists.
- YYYY Output (`TODO.md` section 5): stress and strain tensors are written multiplied by
  ``s``; quantities named as pressures are written as they are; reactions on the global
  axes are written as they are, and normal reactions and boundary fluxes along ``s N``;
  shear is written as the tangential vector on the global axes and its magnitude. Every
  output file records the convention it was written in.
- YYYY Observables (`TODO.md` section 4): `Reaction(...; component = Normal())` and
  boundary flux observables follow the convention, so that a `When` threshold is written in
  the user's convention.
- YYYY Initial conditions (`TODO.md` section 4, not yet designed): an initial or in situ
  stress, or any other stress or strain the user gives, is converted on entry. This matters
  for geomechanics, where a ``K_0`` stress state is the usual starting point.
- YYYY Law parameters with the units of stress (a cohesion, a tensile strength, a
  preconsolidation pressure) are not converted: each is a magnitude whose sign the law
  defines, and its docstring says so.

## Phase 7: frames

YYYY Case (3) of the preference order. Deferred until a condition or law treats the two
tangential directions differently (anisotropic shear stiffness, a joint with distinct
strike and dip behaviour, directional friction later), but designed now so that Phases 3
to 5 do not have to change when it arrives.

- YYYY `src/core/frames.jl` (new): `AbstractBoundaryFrame` and

  - YYYY `AutomaticFrame()`: on a reduced mesh, ``(N, t_1, N \times t_1)`` with ``t_1``
    as in Phase 4; on a flat three-dimensional set, the cyclic rule applied once to the
    set's normal: with ``k`` the axis of the largest ``\lvert N_k \rvert`` (the lowest
    index breaking ties), ``t_1`` is the normalised projection of ``e_{k+1}``
    (cyclically), so ``e_1 \to (e_2, e_3)``, ``e_2 \to (e_3, e_1)``, ``e_3 \to (e_1,
    e_2)``. The projection never has a length below ``1/\sqrt{2}``. A curved set (normals
    that differ by more than a tolerance) is reported, asking for a frame.
  - YYYY `ReferenceAxisFrame(a)`: ``t_1`` the normalised projection of ``a``, checked like a
    shear direction (Phase 4).
  - YYYY `CylindricalFrame(axis, origin)`: axial and circumferential tangents, for tunnels
    and boreholes; a facet whose normal is parallel to the axis (an end face) is reported.
  - YYYY `PrescribedFrame(f)`: ``t_1 = f(X, N)``, checked at every point of its set to be
    of unit length and normal to ``N``.

- YYYY A selection `FrameComponents(frame, components)`, with component 1 the normal and
  components 2 and 3 the tangents. Its normal component overlaps `Normal()`, and its
  tangential components overlap `Tangential(...)` and the tangential components of any
  other frame (overlap between two frames cannot be decided without the mesh, so it is
  assumed). The convention flips component 1 only.
- YYYY Uses: natural loads with per-component values; a Robin coefficient diagonal in the
  frame, generalising `NormalTangential`; later, essential conditions imposed by affine
  constraints. The frame chosen for each set is listed in the compile report.
- YYYY Documentation: a worked example of simple shear of a box, showing that in any
  right-handed frame one tangential component of a uniform stress state has the same sign
  on opposite faces and the other the opposite sign.
- YYYY Tests: each frame on a box, a cylinder and an inclined plane; the reports for a
  curved set under `AutomaticFrame()`, an end face under `CylindricalFrame`, and a
  `ReferenceAxisFrame` parallel to a face normal.

## Phase 8: the volume term of scalar diffusion

YYYY With a real heat conduction or Darcy law (`TODO.md` section 10), the volume term must
be written so that the internal virtual work is positive, ``∫ \nabla δT \cdot k \nabla T``,
which is ``-∫ \nabla δT \cdot q`` for the physical flux ``q = -k \nabla T``. Written the
other way, the sign of every normal flux reverses without any message. The present test of
flux signs uses a placeholder volume term, so it cannot catch this.

- YYYY Decide how the law and the term state it: the law returns the physical flux and the
  term carries the minus sign (which needs a negation in `Term` or a negated vertex), or
  the law returns ``k \nabla T`` under a tag of its own. Whichever is chosen, `MaterialFlux`
  and `SpatialFlux` say which way they point.
- YYYY Tests: a bar with a prescribed temperature at one end and a prescribed normal flux at
  the other, under both conventions, against the analytical gradient; and the same for a
  convective (Robin) end.

---

## Open questions

- YYYY **The default convention.** `TensionPositive()` matches continuum mechanics and the
  libraries underneath; `CompressionPositive()` matches much of the geomechanics
  literature, which is the package's main audience. The recommendation is
  `TensionPositive()` as the default, with every example stating the keyword explicitly,
  and that is what Phase 1 built; it is easily changed while few problems depend on it.
- YYYY **Negative Robin coefficients.** They are destabilising in almost every physical
  setting, but a negative stiffness has its uses. The options are an error, a report in
  strict mode, or silence; the recommendation is a report in strict mode, and that is
  what Phase 2 built.
- YYYY **Second-gradient quantities.** Whether `DoubleForce` and the essential
  `NormalGradientTrace` flip with the convention. They are not tension or compression
  quantities, so the recommendation is that they do not; to be settled when those loads are
  integrated (`TODO.md` section 8).
- YYYY **Shear directions that vary in space.** `Tangential(direction = d)` takes a constant
  ``d`` in this plan; a direction given as a function of ``X`` (down-dip on a curved fault)
  can follow, checked in the same way.
- YYYY **The tolerances** for a direction nearly parallel to a normal and for a set to count
  as flat: named constants with defaults, or keywords. Constants first.

## Rejected alternatives

- YYYY **"Positive outwards" for everything.** A traction on the global axes has no
  outwards, and an outward pressure would be tensile, against universal usage.
- YYYY **A switch that flips every boundary value.** Flipping tractions given on the global
  axes would make ``(1, 0)`` push along ``-x``.
- YYYY **The cyclic rule applied at every point as the general default.** It never divides
  by zero, but its frame jumps by a quarter turn wherever two components of ``N`` are equal
  in magnitude: four times around a tunnel, and arbitrarily on faces at 45° to the axes.
  It depends on the orientation of the model, and on reduced meshes it would make the
  in-plane shear component 1 on some faces and component 2 on others. It survives only as
  the default for flat sets, applied once to the set's normal.
- YYYY **A global reference axis.** It fails on exactly the commonest geomechanical face, a
  horizontal ground surface under a vertical axis.
- YYYY **A convention per phase.** Inputs and outputs of one analysis would then disagree
  with each other.
