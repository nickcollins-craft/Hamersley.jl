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
- YYYY **Directional quantities never flip; frames follow the right-hand rule about the
  user's normal.** Vectors given on the global axes (tractions, displacements, edge forces,
  reactions on the axes) and shears along a given direction mean the same thing under both
  conventions. Components written in a frame, and the automatic in-plane tangent of a
  two-dimensional mesh, are taken about the user's normal ``ν`` (``N`` or ``-N``), so the
  frame the user writes in is right-handed under either convention.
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
- YYYY **Frames are built on the user's normal and are right-handed**, ``(ν, t_1, t_2)``
  with ``ν = s N`` and ``t_2 = ν \times t_1``. Reversing ``ν`` reverses ``t_2``; ``t_1``
  is kept, except on a two-dimensional mesh, where the in-plane tangent reverses with ``ν``
  so that ``t_2`` stays the fixed direction off the plane. (This revises the first version
  of the plan, under which the convention flipped the normal component only, which made
  the user's frame left-handed under `CompressionPositive()`.)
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
| shear traction (`Tangential()`, 2D mesh) | along ``N`` turned a quarter turn | along ``-N`` turned a quarter turn |
| frame components (`FrameComponents`) | ``(N, t_1, N \times t_1)`` | ``(-N, t_1, -N \times t_1)`` (2D: ``t_1`` reversed too) |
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

## Phase 4: built

YYYY `Tangential(; direction = d)` carries an optional direction (three numbers on the
global axes). A natural condition on it takes a scalar and claims every tangential
component. The kernels lower the selection to a tangent rule (`lowered_selection`):
`ShearDirection` (the normalised projection of ``d``, `projected_direction`),
`InPlaneTangent` on a two-dimensional mesh without a direction (the user's normal ``ν``
turned a quarter turn from the first mesh axis towards the second, `in_plane_tangent`, so
that it reverses with the convention, as revised with Phase 7), or `NoTangent` on a
three-dimensional mesh without a direction, where the verification admits only a value of
zero (`tangential_issues`). The verification also reports a direction on an essential
condition, any tangential selection under `UniaxialStrain()`, a direction off the plane of
a two-dimensional mesh and a direction of zero length; `grid_issues` reports a direction
whose projection onto some facet is shorter than `MINIMUM_SHEAR_PROJECTION` (``10^{-2}``),
naming the facet (`shear_direction_issues`). The kernels refuse a pressure or a Robin value
on tangential components, and the tangential part of a traction written on the axes (what
remains when a later phase takes its normal component), which is not yet evaluated.

## Phase 5: built

YYYY `NormalTangential(c_n, c_t)` (`core/prescriptions.jl`) is a Robin coefficient; the
coefficient of `Robin` is a `Float64` or a `NormalTangential`, a type parameter, so a
kernel knows which it has. The kernels evaluate a split Robin load themselves, since it
needs the lifted reference normal: ``σ_Q (c_n w_n + c_t (w - w_n)) + f Q_0`` with ``w = v -
v_\text{ref}``, and its variation ``σ_Q (c_n δv_n + c_t (δv - δv_n))``
(`normal_tangential_product`). The convention converts only the offset, a traction on the
axes, which is never flipped, so the whole load is the same under both conventions. The
verification refuses a split coefficient on anything but every component of the value of a
vector field loaded by a `ReferenceTraction` (or a `SpatialTraction` under small strains),
and strict mode reports a negative part; the kernels refuse the same, as a guard. The
refusals of a Robin value on `Normal()` and on `Tangential(...)` point to it. Tests: on a
face turned by 30°, the tangent of `NormalTangential(4, 1)` is ``4`` along the normal and
``1`` across it, with no coupling; it and the load are the same under both conventions;
equal parts are a plain Robin value; `NormalTangential(k, 0)` lets the face slide; the
tangent is consistent. Coefficients that vary over the face, and the Lysmer–Kuhlemeyer
example (which needs Robin values of rates), are left to `TODO.md` section 8.

## Phase 6: essential values, outputs and initial stresses

YYYY The rest of the convention, each piece built with the runtime item it belongs to.

- YYYY Essential `Normal()` values (with the constraint handler, `TODO.md` section 2,
  built): the prescribed ``u \cdot N`` is measured along ``s N``, so ``u \cdot N = s v``. The same holds for the essential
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

## Phase 7: built

YYYY `core/frames.jl` holds the frames (`AutomaticFrame`, `ReferenceAxisFrame`,
`CylindricalFrame`, `PrescribedFrame`) and the tangent rules that evaluate them and shear
directions (moved there from `evaluation.jl`, so that the grid check can use them):
`CyclicTangent`, `CylindricalTangent` and `PrescribedTangent` join `ShearDirection`,
`InPlaneTangent` and `NoTangent`. `FrameComponents(frame, components)` (`core/regions.jl`)
selects frame components by index, with the overlaps and removals planned (what is left of
a frame selection stays in the frame, as `AllComponentsExcept` where needed, since the
number of components is not known there). A load lowers it to a `FrameRule{A,K,V}`, which
knows the mesh axes (to lift the position), the frame components acted on and those the
value is written for; the load is ``s c_1 N + c_2 t_1 + c_3 t_2``. The verification refuses
frame components on an essential condition, on anything but the value of a vector field
loaded by a traction, and beyond the field's components; the kernels refuse a Robin value
on them. `grid_issues` runs `frame_set_issues`: a curved set (or one whose normals choose
different dominant axes) under `AutomaticFrame()` on a three-dimensional mesh, an axis
(nearly) parallel to a normal, a point on a cylinder's axis or a facet in a radial plane, a
prescribed tangent that is not three numbers, of unit length and normal, and a tangent off
the plane of a two-dimensional mesh.

YYYY Frames are built on the user's normal ``ν = s N`` (`user_normal`), in the kernels and
in the grid check: the load is ``c_1 ν + c_2 t_1 + c_3 (ν \times t_1)``, and a
`PrescribedFrame` is called as ``f(X, ν)``. The automatic in-plane tangent is that of
``ν``, for `Tangential()` as well as for `AutomaticFrame()`. A shear direction, the cyclic
rule and the circumferential direction project the same way onto ``ν`` and ``N``, so they
do not change with the convention.

YYYY Departures from the plan. `CylindricalFrame` is ``(ν, θ̂, ν \times θ̂)``, with the
circumferential direction ``θ̂`` (projected onto the face) as ``t_1``, rather than ``t_1``
axial. The origin then matters, the circumferential direction is kept on every face, and
end faces work, so the check reports points on the axis and radial planes instead of end
faces. Wherever ``ν = e_r`` the frame is the cylindrical basis ``(e_r, e_θ, e_z)``: on a
tunnel or borehole wall under `CompressionPositive()`, and on the outer surface of a
cylinder under `TensionPositive()`; where ``ν = -e_r`` it is ``(-e_r, e_θ, -e_z)``. No
right-handed frame keeps both tangents on faces whose normals are opposite, and the
circumferential direction is the one with a direction everywhere but on the axis (on a
closed surface every tangent field vanishes somewhere). The frame chosen for each set is
not listed in a compile report, which does not yet exist; the label of a frame selection
names its frame in every message. Robin coefficients diagonal in a frame, and essential
conditions in a frame (affine constraints), are not built.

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
