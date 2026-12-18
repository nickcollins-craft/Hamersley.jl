# Architecture

This page records how Hamersley is organised, and tries to give some explanation as to _why_
it is organised that way. What remains to be built is listed in `TODO.md`.

Hamersley is a finite element framework for higher-order and multiphysics solid mechanics,
built on [Ferrite](https://ferrite-fem.github.io/Ferrite.jl/stable/). It is designed to be
able to handle finite strains, and solves them in a total Lagrangian manner.

## Layers

The source is organised in layers, each of which only uses the ones above it.

| Directory         | Responsibility                                                            |
| ----------------- | ------------------------------------------------------------------------- |
| `core/`           | Configurations, kinematic assumptions, quantity tags, traces              |
| `time/`           | Time steps, and the time integrators that problems assign to their fields |
| `constitutive/`   | The constitutive law interface and the material library                   |
| `expressions/`    | Fields, operators, kinematics, transforms and constitutive closures       |
| `formulation/`    | Weak terms, equations, boundary conditions, problems and verification     |
| `discretisation/` | Interpolations, grids, dofs, quadrature                                   |
| `state/`          | Step state: history, iterate and lagged values per group; boundary state  |
| `compile/`        | The single step from a formulation to type-stable element kernels         |
| `assembly/`       | Assembly modes, element kernels, global assembly                          |
| `solvers/`        | Newton and cached-factorisation strategies                                |
| `io/`             | Output                                                                    |
| `meshing/`        | The `Meshing` submodule, the only place that loads Gmsh                   |

The initial layers (`core` to `formulation`) describe the continuous problem and check that
the formulation makes sense. The compile step turns a checked formulation into explicitly
typed kernels so that the solver can proceed as fast as possible. How quadrature is chosen
per term, how point data follows the rule that created it, and how kernels are kept safe to
call from several tasks at once is set out on the quadrature and assembly design page.

## Kinematic assumptions

Every problem needs to declare `kinematics = SmallStrain()` or
`kinematics = FiniteStrain(motion = :u)`. Here, `motion = :u` indicates that the
displacement field is named `:u`, and it is being used for the finite strain. If the
displacement field has a different name (e.g. `:d`), that should be used instead. Equally,
it can be worthwhile to name fields to clarify their role (e.g. in a Biot-type formulation,
one may use `:u_s` to make clear that it is the solid motion that defines the
configuration). Any operation that depends on the distinction between configurations but
isn't explicitly specified will result in the verification throwing an error.

- Under `SmallStrain`, `F ≈ I` and `J ≈ 1`: the reference and current configurations
  coincide, all of the stress measures also coincide with the Cauchy stress, and the
  pull-back is simply the identity (so it doesn't do anything). Cauchy stress paired with
  `ε` over the reference volume is valid and will pass the verification check.
- Under `FiniteStrain`, the reference and current configurations are distinct from each
  other, and every integral is taken over the reference configuration, requiring pull-backs
  to bring the terms into that configuration.

## Dimensional reductions

Constitutive laws are written in three dimensions, but a mesh should have as few dimensions
as the problem allows. A problem says how its mesh sits in three-dimensional space with
`reduction = …`: `NoReduction()` (the default, for a three-dimensional grid),
`PlaneStrain()`, `Axisymmetric()` (the mesh's coordinates are `(r, z)`, lifted into the
right-handed basis `(e_r, e_θ, e_z)`) or `UniaxialStrain()` (a one-dimensional grid along
`x_1`). A grid of fewer than three dimensions without a reduction is an error, checked
wherever the problem first meets the grid: how the mesh sits in three dimensions is never
assumed.

Every field operator is **lifted** into three dimensions before anything reads it, at the
point where Ferrite's values are read (`assembly/lifting.jl`). A value is placed on the axes
the field lies along; a gradient has its rows on the field's axes and its columns on the
mesh's axes, with zeros elsewhere; under axisymmetry the hoop terms `u_r / r` and `-u_θ / r`
are added; and the divergence, symmetric gradient and deformation gradient are taken of the
lifted gradient. So `ε₃₃ = 0` and `F₃₃ = 1` in plane strain, and `ε_θθ = u_r / r` under
axisymmetry, without any law, kinematic map or weak term knowing. Laws, kinematic maps and
weak terms only ever see three-dimensional quantities, so a law is written once and its
internal state is three-dimensional (the out-of-plane plastic strain of a plane-strain
problem is not zero, even though the out-of-plane total strain is).

Lifting is the reason this is done at the field operators, rather than in a law or a
kinematic map. The lift is linear, so the variation of a lifted quantity is the lift of the
variation: the test side and the linearisation come out of the same functions as the values,
and a stress paired with a lifted variation does no work through the components the mesh
does not carry (`σ₃₃` is computed, can be output, and works against `δε₃₃ = 0`). The loads
of natural conditions and the normals of facets are lifted the same way, so that they pair
with the lifted test functions.

By default a vector field lies along the mesh's axes. A field may say otherwise with
`axes = …`, which is how a plane mesh carries an out-of-plane displacement
(`axes = (1, 2, 3)`), the micro-rotation of a plane Cosserat continuum (`axes = (3,)`), or
the swirl of a body of revolution in torsion (`axes = (1, 2, 3)` under `Axisymmetric()`,
whose second axis is the hoop direction). The field's components are numbered in the order
of its axes, which is the numbering boundary conditions select from.

Integrals are per unit thickness in plane strain and per unit section in uniaxial strain;
under axisymmetry they are over the whole body of revolution (`dV = 2π r dr dz`), so a
prescribed traction acts all the way round. The automatic quadrature adds a degree for the
radius, and gives the hoop terms the degree of the field's value (they are not polynomials).

Plane stress is not a reduction in this sense: its out-of-plane strain is unknown, and is
fixed by the material through `σ₃₃ = 0`, so it would be a law (a wrapper around a
three-dimensional law that eliminates `ε₃₃` with `solve_local`) rather than a kinematic
lift. Integral nonlocal averages are not yet available under axisymmetry, whose
neighbourhoods are rings rather than discs of the meridian plane; under plane strain the
average is taken over the plane.

## Formulations as a dataflow graph

A formulation (when looked at from a very high level) is a small directed graph:

```
fields → operators → tagged quantities → constitutive laws → tagged quantities → weak terms
```

The fields are the quantities that are interpolated by the finite elements (displacement,
temperature etc), operators are applied to those fields (gradients, divergence etc), tagged
quantities are the stresses and strains (and their analogues for other fields) which are
linked by constitutive laws (there is a tagged quantity that is input into the constitutive
law, and a tagged quantity that is an output of the consitutive law), and the weak terms are
the componenets of the overall formulation that the finite element method discretises. The
**tag** in a tagged quantity says what it _represents_ (which stress or strain measure,
which configuration it is measured per unit of, how it transforms). There are many different
possibilities for where its value comes from. For example, it may be interpolated directly
from a field (`Value(:σ)` for a field declared with `represents = CauchyStress()`), derived
by an operator (`DeformationGradient(:u)`), or returned by a constitutive law
(`output(binding, :P)`). The formulation verification checks conjugacy and configurations
based on the tags alone, so mixed formulations don't require any special treatment.

Every field declares the tag its value carries (`represents = Displacement()`), so that
every binding of a field to a law is checked; there is no untagged field that a binding
would have to wave through. The vocabulary is open: a field whose meaning the library does
not name carries a tag the user defines as a subtype of `AbstractFieldValue` of its shape,
or, explicitly, the generic `FieldValue` of its shape. A law's input slot declares either a
tag, which the bound vertex must carry exactly, or an abstract tag type, which accepts every
tag of that type (`tag_matches`), so that a law meaning the same thing for several physical
quantities (a diffusion law, for heat and for moisture) is written once. A rate's tag
records its order (a second rate is `RateOf(RateOf(q))`), except along the motion, where the
rate of `Displacement` is `Velocity` and the rate of `Velocity` is `Acceleration`. A law
that needs the acceleration asks for `Acceleration()`, and so accepts it whether the
displacement or the velocity is the unknown, while a rate of the wrong order is reported.

YYYY The operators keep the meaning of their field. A gradient, divergence or second
gradient records the tag of the field it acts on (`MaterialGradient(Displacement())` is
``∇_0 u``, `MaterialGradient(MicroRotation())` is ``∇_0 ω``), so that a law, a kinematic
relation or a pairing can tell apart quantities of the same shape: the couple stress pairs
with ``∇δω`` and not with ``∇δu``. A slot that does not care which field names the type
(`MaterialGradient{ScalarField}`). The kinematic vertices declare the fields they may be
built from (`accepted_field_quantity`), and the formulation verification reports any other:
``F``, ``E`` and ``J`` are built from the displacement alone, while the small strain, being
linear in its field, accepts any field of the motion and takes its tag from it, so that
`InfinitesimalStrain(:v)` of a velocity field is the strain rate, the same quantity as
`Rate(InfinitesimalStrain(:u))`. The material operators commute with the rate along the
motion, so the rate of ``∇_0 u`` (and of ``F``) is ``∇_0 v``; the spatial gradient does not
commute, and its rate stays wrapped.

Each weak term names what elements are playing the role of test functions explicitly with
`Variation`: `Term(Variation(DeformationGradient(:u)), P, ReferenceVolume())` is
`∫ P : δF \, \mathrm{d}v_0`, and
`Term(Variation(GreenLagrangeStrain(:u)), S, ReferenceVolume())` is
`∫ S : δE \, \mathrm{d}v_0`. They are different terms with different linearisations.

YYYY A variation is the _partial_ variation with respect to the test field of the equation
the term belongs to. That is what lets a kinematic quantity built from several fields be
defined once, as a `KinematicMap`, and varied in each field's equation. As with constitutive
laws, the relation (`KinematicRelation`: the function, the tags it expects of its inputs,
the tag of its result, and its linearity: nonlinear, affine or linear) is separate from its
binding to vertices (`KinematicMap(relation, inputs)`), and every binding is checked against
the relation. A linear relation (`linearity = :linear`) may also be bound to the rates of
its inputs, all of one order, and the map then carries the rate of the relation's quantity:
the Cosserat relation bound to `∇v` and `ω̇` carries the strain rate, the same tag as the
rate of the strain bound to `∇u` and `ω`. An affine relation with a constant term (`ε - α (T
- T_0)`) is not lifted, since its rate is not the same function of the rates. The
small-strain Cosserat strain `ε = ∇u - E ⋅ ω` gives `δ_u ε = ∇δu` in the momentum equation
and `δ_ω ε = -E ⋅ δω` in the moment equation, from the same vertex. `split_by_test_field`
takes the weak form written once, as a virtual work (`∫ σ : δε + m : δκ`), and adds each
term to the equation of every field its test side depends on, so that the coupled blocks of
the tangent come from the same pairing. The traces of each field come from the operators
acting on that field inside the varied vertex: here `∇δu` leaves the displacement's value
trace, while `-E ⋅ δω` leaves no trace of the micro-rotation. A kinematic map is stateless,
which is what distinguishes it from a constitutive law, and why it may appear on the test
side.

### Materials that vary through the body

Different materials in different parts of the body are different terms restricted to cell
sets (`Term(…; on = :steel)`, `Term(…; on = :rubber)`), each with its own binding. Terms
with the same rule share an integration group and its points, and each class of cells lowers
only the laws its own terms read, so a law is never evaluated where it does not act. A law's
internal state is stored only at the points of the cells its own terms cover, with a layout
of its own (`StepState.state_points`), and the kernel finds a law's slot by the point's
cell. Two bindings of the same law (steel and aluminium, both linear elastic) are told apart
by name, `ConstitutiveClosure(…; name = :steel)`, which is how messages and a lagged
`StateOf` refer to them. Against the grid, a cell that no volume term of an equation covers is an
error (its rows would be empty), as are overlapping volume terms with the same material role
in one equation. A term without an explicit domain covers the whole grid.

YYYY A material parameter that varies continuously (a graded modulus, a density that increases
with depth) is given on the binding, not in the law:
`ConstitutiveClosure(law, inputs; parameters = (shear_modulus = SpatiallyVarying(X -> …),))`.
A law declares which of its parameters may vary (`constitutive_law_parameters`), under ASCII
names, and holds plain values, so its update still reads like the paper. At each point the
kernel evaluates the prescriptions at the reference position, at the end of the step, and
calls `constitutive_update` with a copy of the law holding those values (`with_parameters`),
of the same type so that the kernel stays type-stable. A parameter does not depend on the
unknowns, so it is never differentiated and changes neither the linearity nor the sparsity
of the problem. A parameter that may change in time (a `Prescribed` function of `(X, t)`, a
table) does change the tangent between steps, so a term reading one is not cached; one given
as `SpatiallyVarying` is. The automatic quadrature counts a parameter given as a function of
position as degree 1, added to the degree of the law's inputs. Only the parameters an
output reads count, for its degree and for whether its term is cached: a law declares which
outputs read which parameters (`parameter_dependencies`), and by default every output reads
every parameter except the density, which no output reads (see Inertia below). A density
that varies in space therefore leaves the stiffness at its own rule, and a modulus that
changes in time leaves the mass cached.

The initial state of a law varies through the body the same way:
`ConstitutiveClosure(law, inputs; initial_state = (κ = SpatiallyVarying(X -> …),))` names
some of the variables of the law's own `initial_state`, and each is evaluated at the reference
position of every point when the `StepState` is built, converted to the type of the law's
own value so that every point holds the same type. The variables not named keep the law's
values.

### Inertia

YYYY The inertial force per unit reference volume, ``f = ρ_0 a``, is the same for every
material, so no law computes it. Every law may hold a density (optional or mandatory, as the
law decides: `IsotropicLinearElasticity(; bulk_modulus, shear_modulus, density = nothing)`),
which it returns from `density(law)` and never reads in its update, and the framework builds
the force from it with `inertia`:

```julia
steel = ConstitutiveClosure(
    IsotropicLinearElasticity(bulk_modulus = K, shear_modulus = G, density = ρ),
    (ε = InfinitesimalStrain(:u),),
)
Term(Variation(InfinitesimalStrain(:u)), output(steel, :σ), ReferenceVolume())
Term(Variation(Value(:u)), inertia(steel, Rate(Value(:u); order = 2)), ReferenceVolume())
```

YYYY Keeping the force out of the law keeps three things apart that would otherwise be
tied. A quasi-static problem binds no acceleration, even though its law has a density. The
mass term has its own rule (degree 2 on linear triangles) while the stiffness keeps its own,
and a law with state is not evaluated at the mass's points at all, since the force reads
only the parameter. And the mass is cached as the piece ``K_2``, built once and scaled by the
integrator's factor, whatever the law's own affinity or dependence on the step: a nonlinear
or a Maxwell law does not make the mass be rebuilt. The density is a parameter like any
other, so a binding may give it as `SpatiallyVarying` (which raises the degree of the mass
alone) or as a prescription in time (which puts the mass, and only the mass, in the variable
part). `inertia` on a law with no density, or with an acceleration of the wrong order, is
reported by the formulation verification.

YYYY A law whose density evolves (a porosity that plasticity stores, or one that follows
from the volume ratio) computes the density as a scalar output tagged
`ReferenceVolumeDensity(ScalarField())` and names it with `density_output(law)`; `inertia`
then reads that output in place of the parameter, and `inertia(ρ, a)` reads any other
scalar vertex. The force is then a product of two quantities that vary, so it is not affine:
the mass is rebuilt at every iteration (never frozen at the start of the step, which would
not be the formulation as written), and its tangent gains ``a ⊗ ∂ρ_0/∂(\cdot)``, which is not
symmetric. A law with state whose density output the force reads puts the mass and the
stiffness on one rule, as anything that reads point data does. A law whose density is a
fixed parameter must not name a density output, or it pays for all of this for nothing.

YYYY Writing ``ρ_0 a`` assumes that mass the body gains or loses moves with it. The momentum
of a reference volume is ``ρ_0 v``, and mass supplied at the rate ``\dot{ρ}_0`` with the
velocity ``\hat{v}`` brings the momentum ``\dot{ρ}_0 \hat{v}``, so that

```math
ρ_0 a + \dot{ρ}_0 (v - \hat{v}) = \operatorname{Div} P + ρ_0 b .
```

When the mass arrives at the body's own velocity (growth, or a porous body in the u–p
approximation, which neglects the fluid's relative acceleration), the second term vanishes
and ``ρ_0 a`` is exact. Otherwise the term is not yet written (see the to-do list).

### Fields on part of the body

YYYY A field may be defined on only part of the body:
`Field(:p, ScalarField(), Lagrange, 1; represents = Pressure(), on = :porous)`. The pore
pressure of a saturated porous medium with stiff, impermeable inclusions lives only on the
porous cells, and the auxiliary stresses of a perfectly matched layer only on the cells of
the layer (see the boundary-condition design page, Absorbing boundaries). `on` names a cell
set, as it does for a term (a union of several is a cell set of its own). A field without
`on` is defined everywhere, so existing problems are unchanged. We call the cells on which a
field is defined its _domain_.

YYYY The field of the motion cannot be restricted. The deformation defines the
configurations, which must exist on every cell, so the verification reports a `motion` field
with `on`. (A void is a hole in the mesh, not a set of cells without a displacement.)

YYYY **Discretisation.** A subdomain is the set of cells of one type that carry the same
fields: `subdomains(grid, problem)` partitions the grid by the pair (cell type, fields
present), and `build_dofhandler` adds to each `SubDofHandler` only the fields of its own
cells, which Ferrite supports directly. A field is continuous within its domain, so a node
on the edge of the domain carries the field's degrees of freedom, taken from the cells of
the domain. Little else changes: the history of each field is held over its own degrees of
freedom (`field_dofs` gathers them per sub-handler), the integration groups follow the
subdomains, and the sparsity pattern only couples two fields on the cells that carry both.
A group's interpolations, and so its values, kernels and scratch, hold only the fields of
its subdomain, and a term covers nothing on a subdomain that lacks one of the fields it
reads (`term_fields`: its test field, every field named beneath either side, and those of
its measure).

YYYY **The boundary of a field's domain.** Where a domain meets the rest of the body, the
field has a boundary inside the mesh, and the traces that its operators leave (see Boundary
traces) exist there just as they do on the outer boundary. These interior facets are a
region, `InterfaceSet(:porous)`, or `InterfaceSet(:porous, :inclusions)` for the part shared
with another cell set (see the boundary-condition design page, _Where_: regions and
components). The facets are taken from the cells of the first set, so the normal points out
of the field's domain.

YYYY Unspecified traces there default to homogeneous natural conditions, as they do
everywhere else, and this is usually exactly the physics. For the pore pressure, the default
is zero normal flux into an impermeable inclusion, so the inclusions need nothing written.
`explain(problem)` reports the traces of every restricted field on the interior boundary of
its domain, and `strict_boundaries = true` asks for a condition there, as on any other
facet. A field that should instead continue across the interface into another field is
coupled to it by interface terms over the shared facets, which are not yet built.

YYYY **Verification.** Restriction adds the following rules, some checked by the formulation
verification and some, where they need the cell sets themselves, by the grid check.

- YYYY A volume term may read a restricted field (on its test side, in its flux, or through
  any law, kinematic map or average beneath it) only on cells of the field's domain. A term
  without `on` that reads a restricted field is reported by the formulation verification,
  which suggests restricting it; a term restricted to another set is checked against the
  grid, which must place every cell of the term inside the domain. So in a Biot-type
  formulation the coupling `-α p ∇⋅δu` is written `on = :porous`, while the elastic term of
  the solid is written everywhere.
- YYYY The rule that every cell is covered by a volume term of every equation (otherwise its
  rows would be empty) becomes a rule per equation: every cell of the domain of the
  equation's test field is covered.
- YYYY A condition or boundary term on a field acts on the part of its region that bounds
  the field's domain, so that a facet set drawn around the whole specimen may be used for a
  field that covers only part of it. A region with no facet on the domain is reported by the
  grid check (`domain_issues`). For a boundary term this follows from the subdomains, since
  its facets on cells that do not carry the field are left out of its groups; for an
  essential condition it follows from the constraint handler, since Ferrite adds the
  condition to each sub-handler that carries the field, on the entities of its own cells.
- YYYY An integral nonlocal average of a quantity built from a restricted field averages
  over the field's domain only. `Renormalised()` renormalises over that domain, so a
  constant is still preserved next to an inclusion.

YYYY **Output.** A restricted field has no value outside its domain, so it is written there
as `NaN`, which ParaView shows as missing, rather than as zero, which would be
indistinguishable from a real zero pressure.

## Linearisation

- **Linearisation needs to pass through the whole graph, not only the constitutive laws.**
  Each vertex supplies its derivative with respect to the fields, and the compile step
  applies the chain rule from each weak term back to the fields. Typically these links are
  trivial: field operators are linear, and under small strains so is every kinematic vertex,
  leaving the constitutive laws as the only nonlinearity (in the case that they are
  nonlinear, they could be linear too!). Under finite strains the linearisation of the
  kinematic vertices is not trivial: the geometric stiffness comes from `δE` (equivalently
  `F` in `P = F S`) depending on `u`, and the load stiffness from pulled-back follower
  loads.
- **Laws typically differentiate their time-discrete update.** For history-dependent
  materials the tangent is (in general) the algorithmic tangent, with respect to the
  current-step inputs. A local return mapping provides its Jacobian so that the implicit
  function theorem gives the consistent tangent. However, it is possible (and occasionally
  desirable) to write a different tangent within the constitutive law. There are
  circumstances where a theoretically sub-optimal tangent being returned by the constitutive
  law will result in desirable global behaviours. This is left to the expertise of the user.
- **Laws declare dependencies per output.** The global sparsity pattern and the off-diagonal
  blocks of a multiphysics tangent are built from these, so structurally zero blocks can be
  declared. This helps build efficient assembly routines.
- **Rates take their factor from the time integrator.** A `Rate` vertex is an ordinary
  constitutive law input; the integrator supplies the relevant time integration factor.
  Which values are converged history, which belong to the current Newton iterate, and which
  are lagged is set out on the time-integration design page.
- **What can be differentiated is separate from what a solver actually uses.** A staggered
  scheme may use only the diagonal blocks whereas a classical Newton--Raphson solve will use
  them all.
- **Affine laws say whether their slope follows the step.** The tangent of an affine term is
  assembled once and reused, scaled by its integrator's factors; a law whose slope depends
  on the step length (a Maxwell model) keeps the default `tangent_depends_on_step = true`,
  so its piece is rebuilt when the step length changes. Reuse is always exact (see the
  quadrature and assembly design page).
- **Tangent symmetry is declared.** A constitutive law says whether the tangent it returns
  is symmetric (`tangent_is_symmetric`). This is useful as it potentially allows the
  exploitation of symmetry in the global solver. However, a symmetric constitutive tangent
  does not by itself make the global system symmetric: follower loads and non-symmetric
  multiphysics couplings can still break the symmetry of the global stiffness matrix and
  thus preclude exploiting the symmetric system solvers.

## Pull-backs and push-forwards

There is a `PullBack` vertex and a `PushForward` vertex. The specific transformation rule
that is applied depends on the quantity's tag, so users don't need to write it. Under small
strains both push-forward and pull-back vertices are the identity.

The formulation verification rejects a quantity integrated over the wrong configuration and
suggests the transform, but it won't insert one without any prompting: where a transform
goes (before or after a constitutive law, on a quantity or on its rate) is a modelling
decision. Under finite strains, rates are taken of reference quantities (`\dot{E}`,
`\dot{J}`, `\dot{T}`), which are objective automatically.

## Boundary traces

The traces of each field are derived from the operators acting on its test function in the
volume terms: a gradient leaves the value, a second gradient leaves the value, the normal
gradient and edge values, and a divergence leaves the normal component. Natural conditions
infer their trace from the quantity they prescribe. Whether an essential condition can be
imposed strongly follows from Ferrite's conformity of the interpolation. Lagrange elements,
the only family admitted so far, support a strong imposition, but this is not the case for
every element available in Ferrite.

Unspecified traces default to homogeneous natural conditions (that can be thought of as
analogous to "if a boundary doesn't specify a traction or a displacement, it experiences a
zero traction"). `explain(problem)` reports the status of every trace on every named
boundary, and `strict_boundaries = true` turns the default non-standard trace into a
formulation verification error, so that explicitly accounting for every boundary can be
imposed if need be. Formulation templates (a second-gradient continuum discretised
micromorphically, say) translate continuum boundary conditions onto the discretised fields.
A translation maps the field, the trace and the selection of components
(`translate_condition`), because it may change which part of a trace is meant: the normal
gradient `∂u/∂n` of a second-gradient continuum is carried by an auxiliary gradient field
`ψ ≈ ∇u` as `ψ n`, so it translates to the value of `ψ` contracted with the normal
(`Normal()`), not to the whole value of `ψ`, which would also prescribe the tangential
gradient that the value of `u` already fixes. Where a condition acts (its trace, its
imposition, its claims and its boundary term) is checked on the translated target; its value
is written for the continuum quantity, so its shape is checked against the field it was
written on. The boundary-condition design is described in full on its own page.

## Elements

YYYY Fields declare a Ferrite family and an order
(`Field(:u, VectorField(), Lagrange, 2; represents = Displacement())`). The
family is resolved against each subdomain's reference shape at compile time. Currently the
system admits only Lagrange elements, but extending to admitting another family should only
need a new method of `is_supported_family`, because:

- conformity is read from Ferrite rather than declared;
- only scalar families are vectorised;
- kernels evaluate through Ferrite's cell values, reinitialise with the cell itself, and
  never treat degrees of freedom as nodal values (in assembly, boundary conditions, output,
  or mass lumping).

The verification also checks that each field's interpolation is regular enough for the
operators applied to it (`supports_operator`): a gradient needs `H^1`, a divergence `H^1` or
`H(div)`, and a second gradient `H^2`, which no Ferrite family provides. A second-gradient
volume term on `C^0` Lagrange elements is therefore reported: the normal gradient jumps
across faces, so the term is not consistent, and on first-order simplices it vanishes. Such
continua are written in mixed (micromorphic) form, with an auxiliary gradient field
`ψ ≈ ∇u`; `C^0` interior-penalty terms, which need interface terms, are the alternative. The
constraint `ψ = ∇u` then holds only as well as the coupling enforces it: to the order of the
inverse coupling modulus when it is energetic (a relative strain `ψ - ∇u` in the energy),
and weakly when it is imposed by a multiplier field. (This is not the "relaxed micromorphic"
model of Neff and co-workers, whose micro-distortion enters only through its Curl and lives
in `H(curl)`.)

Element-local fields (discontinuous pressures or stresses) are part of the structure so that
they can be statically condensed.

## Nonlocal models

There are two ways to make a material point depend on its neighbourhood, and they fit the
structure differently.

**Implicit-gradient (PDE) models** need nothing new. The nonlocal variable is a field with
its own equation, `ẽ - c ∇²ẽ = e(ε)` (Peerlings et al.), which is the integral average with
the Green's function of that operator as its kernel. The usual boundary condition,
`∇ẽ · n = 0`, is exactly the default homogeneous natural condition, so it needs no writing.
Eringen's differential (stress-gradient) form is the same pattern, with an interpolated
stress field. This is the recommended route for nonlocal regularisation.

**Integral models** average a local quantity over a neighbourhood,
`ẽ(X) = ∫ α(|X - ξ|) e(ξ) dV / ∫ α dV`. In the graph the average is one more vertex,
`NonlocalAverage(vertex; kernel, boundary)`: it carries the tag of what it averages, depends
on the same fields, and is affine whenever its input is. Kernels (`BellKernel(R)`,
`GaussianKernel(ℓ)`) define the weight and the interaction radius, and the boundary
treatment either renormalises the weights inside the body (`Renormalised()`, which preserves
constants) or keeps the whole-space normalisation (`Truncated()`). Distances are measured in
the reference configuration.

What changes is assembly, which can no longer go one cell at a time. A problem with averages
is assembled in three passes (`evaluation_passes`): the inputs of every average are
evaluated at every quadrature point; they are averaged with neighbour lists built once at
compile time from the reference geometry (`neighbour_list`, `average!`); and then the cells
are assembled as usual, with the laws that read an average given its stored value. The
element-kernel contract is written to allow this: a kernel never assumes that everything it
needs comes from its own cell.

The tangent has blocks between every pair of cells within the radius (`interacting_cells`),
which the sparsity pattern must hold. `NewtonStrategy` chooses between the exact tangent
(`NonlocalTangent()`, quadratic convergence, denser) and the local one (`LocalTangent()`,
which drops those blocks and converges linearly). An affine nonlocal problem keeps its
cached factorisation, but only with the exact tangent.

Integral models fall into two cases, and the difference is whether each point can be updated
with its neighbourhood held fixed within one global iteration (every nonlinear model needs
the global Newton iteration itself).

1. **The averaged quantity depends only on the current global iterate.** The equivalent
   strain of standard nonlocal damage, an energy release rate, a local damage computed from
   local history, or Eringen's integral elasticity: the inputs are evaluated, averaged, and
   then each point updates its own state with the average. The local updates stay local, and
   the three passes are all that is needed. 2. **The averaged quantity is produced by the
   local update that reads it.** Nonlocal plasticity averages the plastic strain, but the
   yield function at each point reads that average, so the return mappings of neighbouring
   points are coupled and form one nonlinear system (see Bažant and Jirásek, 2002; Jirásek
   and Rolshoven, 2003). There are two ways to write it:
   - **as an implicit-gradient model** (recommended): the nonlocal plastic strain is a field
     with its own Helmholtz equation, sourced by the local plastic strain (Engelen, Geers
     and Baaijens, 2003). The return mapping reads the field from the current iterate, so it
     stays local; the field breaks the cycle, and Newton's method solves the coupling with a
     consistent tangent. This needs nothing new.
   - **as an integral model with lagged state**: the law declares the state variable that
     may be averaged (`constitutive_law_state`), and its binding reads
     `NonlocalAverage(StateOf(:closure, :κ; quantity = ...); kernel)`, the average of that
     variable as it stood at the previous iteration. The lag keeps the graph acyclic within
     an iteration, so every check runs as before. The coupling is iterated together with the
     global Newton iteration, and a step converges only when the averaged state has also
     stopped changing (`lag_tolerance` of `NewtonStrategy`). Convergence is linear with
     `LocalTangent()`, and quadratic only if the law supplies the consistent nonlocal
     tangent.

The verification keeps averages off the test side (their variation would couple each test
function to its whole neighbourhood) and rules out an average of an average, which three
passes cannot evaluate. It checks every lagged state like any other vertex: it must name a
law that exactly one binding uses, a state variable that law declares, with the declared
tag, and a law that carries state, and it must be beneath an average, where alone the lag
means anything. The grid check reports an interaction radius no larger than the largest
cell.

Fully nonlocal theories without derivatives (peridynamics) and fractional operators are not
weak forms in Hamersley's sense, and are out of scope.

## Linear problems

Linearity is inferred (`is_affine`) or claimed (`linear = true`); a claim is checked once,
by the formulation verification, and then trusted. A linear problem uses the same backend as
a nonlinear problem, as it is equivalent to one (guaranteed-to-converge) Newton step with a
cached factorisation, which is exact because the residual is affine. The factorisation is
reused for as long as its key (time step, parameters, constrained set) is unchanged;
changing essential values only changes the right-hand side of the problem, so factorisations
can be reused without issue in this case. Kernels can assemble the residual only, the
tangent only, or both.

A claim of `linear = false` is always honoured and selects Newton's method, since Newton on
an affine residual converges in one iteration; only `linear = true` needs checking. It is
possible for a problem to be both affine and also have internal state variables, for example
a linear Maxwell model is affine, but its stress history must still be updated and committed
every step, so the cached-factorisation strategy evaluates the constitutive laws once more
at the solution whenever any constitutive law carries internal state.

## Dependencies

- Ferrite, Tensors, LinearAlgebra and SparseArrays are core dependencies.
- Gmsh and FerriteGmsh are ordinary dependencies, used only by the `Meshing` submodule,
  whose sole output is a `Ferrite.Grid` with named sets. Meshes from anywhere else are just
  as good.
- NonlinearSolve is not a dependency. Material-point solves go through `solve_local`, which
  hides the choice of local solver from the material library.
