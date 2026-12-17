# To do

This page lists what remains to be built. Each section is one high-level item, with a short
statement of what it is and what it waits on, followed by its parts. The formulation layer
(graph, verification, schedules, boundary-condition classification), the discretisation, the
step state and the assembly of residuals and tangents exist and are tested; most of what is
left is the runtime that drives them.

The design pages beside this one hold the reasoning: `architecture.md`,
`boundary_conditions.md`, `time_integration.md` and `quadrature_and_assembly.md`. They
describe the design as a whole, built or not, and this page is the one place that records
what is not yet built, and which questions are still open. Where an item comes from one of
the design pages, we name the section. Each placeholder in the source throws
`NotYetImplemented` (see `core/errors.jl`), so `grep not_yet_implemented src` finds them.

The sections are in roughly the order in which the dependencies allow them to be built. The
first four together give the first problem that can be solved from end to end.

---

## 1. Compilation

`compile(problem, grid)` verifies the problem and checks the grid, then throws.
`CompiledProblem` is an empty struct. Everything below it (kernels, `GlobalAssembly`,
`StepState`) exists, so this is mostly putting the pieces together.

- [ ] Fix the fields of `CompiledProblem`: the degree-of-freedom handler, the constraint
      handler (section 2), one `GlobalAssembly` per phase, the sparsity pattern, and the
      initial `StepState`.
- [ ] Build the assemblies of every phase at compile time, or lazily on first use, so that
      changing phase does not rebuild kernels mid-analysis.
- [ ] Move the strict-boundaries check of a remainder ("all components except 3") here,
      since whether it is empty depends on the spatial dimension (`boundary_conditions.md`,
      _Where_: regions and components).
- [ ] Check the shapes of `Prescribed` values here, by evaluating each once at a point of
      its region (`boundary_conditions.md`, _How much_: value prescriptions).

## 2. Essential conditions and the constraint handler

Essential conditions are classified, checked and reported, but nothing imposes them yet.
`begin_step!` notes that essential values at `t_{n+1}` wait for the constraint handler.

- [ ] Build a Ferrite `ConstraintHandler` per phase from the active `EssentialBC`s,
      component selection included.
- [ ] Apply the essential values at `t_{n+1}` in `begin_step!`, so that the predictor
      already satisfies them.
- [ ] Use `value_components` of a narrowed `EssentialBC` (stored, but unused until now), as
      `LoadNode` already does for natural conditions.
- [ ] Include the constrained set in the `FactorisationKey`, so that a phase that frees or
      fixes a component forces a refactorisation, while new essential values do not.
- [ ] Affine constraints for `Normal()` and `Tangential()` on oblique faces (Ferrite's
      `AffineConstraint`); the selections themselves exist (`boundary_conditions.md`,
      _Where_: regions and components).
- [ ] Weak imposition by Nitsche's method (`WeakImposition`), for interpolations that are
      not conforming. Not needed while only Lagrange elements are admitted.

## 3. Solver strategies

`solve_step!` throws for every strategy. The strategies' types, options and the choice of
default per phase exist.

- [ ] `NewtonStrategy`: assemble, apply constraints, solve, update the iterate; test the
      residual against both tolerances; cut back after `maximum_iterations`.
- [ ] Use `block_selection` (full or block-diagonal tangent) when assembling.
- [ ] Use `nonlocal_tangent` and `lag_tolerance` once nonlocal evaluation exists (section
      7).
- [ ] `CachedFactorisationStrategy`: factorise once per `FactorisationKey`; apply essential
      values to the right-hand side only (`get_rhs_data`, `apply_rhs!`); when a law has
      internal state, assemble once more at the solution to write it, and use the norm of
      that residual as a check on the declared affinity.
- [ ] `StaggeredStrategy(groups; passes)`: solve groups of fields in turn with the others
      held in the lagged store; repeat to a tolerance for alternate minimisation; verify
      that every field is in exactly one group (`time_integration.md`, Solution strategies).
- [ ] Choose a symmetric factorisation only when the global tangent is symmetric; follower
      loads and non-symmetric couplings make it non-symmetric (`boundary_conditions.md`,
      Follower loads).
- [ ] A failed local solve sets an atomic flag that every task sees, so the step is cut back
      once the pass ends (`quadrature_and_assembly.md`, Threaded assembly).

## 4. The analysis driver and step control

Nothing yet runs a schedule: there is no loop over steps and phases, and no step controller.

- [ ] A driver that runs a problem through its schedule: `begin_step!`, `solve_step!`,
      `commit!` or `rollback!` with a shorter step, and output.
- [ ] Switch to the next phase's assembly and constraints when a phase ends, and carry the
      current phase in the boundary state (section 6).
- [ ] A step controller that lands exactly on `AtTime` triggers and on the `breakpoints` of
      `Prescribed` and `Tabulated` values.
- [ ] Adaptive step lengths: shorten after a cut-back, lengthen after easy steps.
- [ ] `When(observable, threshold)` triggers: observables of the solution (a reaction, a
      displacement), and location of the crossing within a step (`boundary_conditions.md`,
      _When_: phases and triggers).
- [ ] Initial conditions. The history at `t_0` has to be given, and how initial values and
      rates of fields are declared (per field, per region, as prescriptions of `X`) is not
      yet decided. For Newmark, `\ddot{u}_0` is usually computed from
      `M \ddot{u}_0 = f_0 - f_\text{int}(u_0)`, which is a solve of its own.
- [ ] Generalised-α and HHT-α: the evaluation point (`evaluation_point(integrator)`), and
      how laws with internal state are treated. Blending the inputs (evaluating laws at
      `x_{n+α_f}`) and blending the outputs (`(1 - α_f) f_n + α_f f_{n+1}`) agree for linear
      laws only. Blending outputs needs the internal forces at `t_n` in the history;
      blending inputs makes the law state at `t_{n+α_f}` something to commit or discard.
      This is an open question.
- [ ] BDF2, whose coefficients depend on the ratio of successive step lengths when the step
      changes, so that the step controller and the history have to agree on it.

## 5. Output

`write_output` throws.

- [ ] Write fields to VTK by evaluating them at output points through Ferrite, never by
      reshaping the solution vector node by node.
- [ ] Write quadrature-point quantities (stresses, internal state), projected to the nodes
      or written per cell.
- [ ] Write reactions and other observables of each step to a table, which is also what
      `When` triggers read.
- [ ] Choose when output is written: every step, at phase ends, or at given times.
- [ ] YYYY Write a field defined on part of the body as `NaN` outside its domain
      (`architecture.md`, Fields on part of the body).

## 6. Meshing

`read_mesh` works. The generators are declared but throw.

- [ ] Standard geotechnical geometries.
- [ ] Named edge sets, which Ferrite grids do not carry (an edge is currently the meeting of
      two facet sets, `EdgeSet(:top, :front)`).
- [ ] Helpers that add the standard bounding-box facet, edge and corner sets to a grid.

## 7. Vertices that cannot yet be evaluated

The kernels evaluate values, reference gradients, divergences, small strains, deformation
gradients, constitutive outputs, rates and previous values of those operators, and the
supported boundary loads. Anything else is refused by `evaluation_issues` when the kernel is
built.

- [ ] `GreenLagrangeStrain` and `VolumeRatio`, which are nonlinear in the displacement.
- [ ] Test sides that depend on the solution, with their second variation, such as `δE : S`.
      This gives the geometric stiffness, which the kernels do not produce, since every test
      side is currently a field operator whose variation is constant.
- [ ] `KinematicMap`, evaluated and differentiated through its function.
- [ ] `PullBack` and `PushForward`, with each transformation rule (Piola, Kirchhoff,
      covariant, volume density, Nanson).
- [ ] Measures other than the reference measures under finite strains (a term written over
      the current volume or boundary).
- [ ] `SecondGradient`, through the hessians that the cell values already build where a
      second gradient is taken.
- [ ] Traces other than the value on boundaries: the normal gradient and the normal
      component (`evaluation.jl`, `BoundaryTrace`).
- [ ] Rates and previous values of derived quantities, which need the stored `PointHistory`;
      `StepState` throws when a problem needs one, because its value types come from the
      compiled kernels.
- [ ] A coefficient vertex: a known function of position (and time) inside a weak term, so
      that a body force or a source that varies through the body can be written without a
      constitutive law.
- [ ] Whether a law may declare its own quadrature degree, rather than taking the largest of
      its inputs. The output of a nonlinear law is not a polynomial of its inputs, so the
      present rule is a convention, exact on linear simplices.

## 8. Boundary conditions that need the runtime

Everything in `boundary_conditions.md` beyond the formulation layer, and the loads that the
kernels do not yet integrate.

- [ ] Follower loads under finite strains (`SpatialPressure`, `SpatialTraction`, values that
      depend on the current position), with their load stiffness.
- [ ] A pressure on some components, or with a `Robin` value.
- [ ] A Robin value on a trace other than the value.
- [ ] YYYY Robin values of rates, `Robin(h; order)` and the form of several orders
      `Robin((0 => k, 1 => c); …)`, compiled to boundary terms that read rates of the trace,
      with the check that the field's integrator defines every order
      (`boundary_conditions.md`, Robin values of rates).
- [x] YYYY `NormalTangential` coefficients on the value trace of a vector field, with
      numbers for both coefficients (`sign_conventions.md`, Phase 5).
- [ ] YYYY Robin coefficients that vary over the face (`SpatiallyVarying`), both for a
      number and for either part of a `NormalTangential` coefficient. The coefficient is a
      `Float64` or a `NormalTangential` of two `Float64` (`core/prescriptions.jl`) until
      then.
- [ ] YYYY `NormalTangential` with a follower quantity, whose current normal depends on the
      motion and would add to the load stiffness. Not yet designed.
- [ ] YYYY The sign of `BoundaryPressure` in the residual, which depends on how the mixed
      volume term is written. Its meaning to the user is fixed (compressive positive under
      either sign convention, `sign_conventions.md`, Phase 3).
- [ ] A `BoundaryState` with `old` and `new` copies: rate-integrated values, held values and
      the current phase.
- [ ] `Hold()`: the value at the start of the phase, with a check that a `Hold()` in the
      first phase has an initial solution to read.
- [ ] `PrescribedRate(f; order, initial, initial_rate)`, integrated by the same integrator
      as the field, with the check that the integrator defines the order.
- [ ] Global unknowns, their sparsity entries, and their reduction in threaded assembly
      (summed in a fixed order after the colour loop).
- [ ] Rigid bodies, rigid ties and frames on top of global unknowns, with their verification
      rules (every tied body declared, every condition on a body names one of its unknowns,
      `frame = Body()` only for translations and forces), the rotational geometric stiffness
      of a tie under finite rotations, and the `StickAndContact` check after each step.
- [ ] `PeriodicBC`, with prescribed offsets first and then unknown ones (an unknown
      macroscopic gradient is a global unknown), the `Paired()` trace status, a pinned point
      applied to the master degree of freedom of its pair, and the constraint entries of the
      sparsity pattern (`add_constraint_entries!`).
- [ ] Trace status that counts rigid ties and periodic pairs.
- [ ] Line loads (`EdgeForce`, which needs an edge measure) and concentrated forces at
      vertex sets; `DoubleForce` on facets of second-gradient continua.
- [ ] Boundary terms over the whole boundary, which must currently name a facet set.
- [ ] Fields that live only on the boundary, for multipliers on a curved rigid surface and
      any later contact or mortar coupling. Not yet planned in any design.

## 9. Nonlocal models at run time

The vertex, kernels, boundary treatments, lagged state, neighbour lists, averaging,
interacting cells, the pass structure and the verification exist. The passes themselves do
not yet run.

- [ ] Store the averaged inputs and the averages between passes, in the lagged part of the
      `StepState`.
- [ ] Run the three passes (`evaluation_passes`), with barriers between them in threaded
      assembly.
- [ ] Read the previous iteration's state for a `StateOf` in the first pass.
- [ ] The nonlocal blocks of the tangent, and the matching entries of the sparsity pattern
      from `interacting_cells`.
- [ ] The convergence test on the lagged state (`lag_tolerance`).
- [ ] Nested averages, if a model ever needs one (three passes cannot evaluate them, so they
      are refused).
- [ ] Neighbour lists across the partitions of a distributed run (see section 12).

## 10. Materials

YYYY The library holds `IsotropicLinearElasticity` and `NeoHookean`, each with an optional
density from which `inertia` builds the inertial force (`architecture.md`, Inertia), with
`PlaceholderConstitutiveLaw` for exercising the formulation layer.

- [ ] `solve_local`: compare a hand-written Newton iteration on static arrays (no
      allocation, returns `∂R/∂x`) against SimpleNonlinearSolve, and choose
      (`local_solve.jl`; NonlinearSolve stays out until then).
- [ ] The first plasticity model, with a return mapping through `solve_local` and the
      consistent tangent by the implicit function theorem. This is the first law with real
      internal state, and the first test of state stored per region.
- [ ] A linear viscoelastic (Maxwell) law, as the test case of an affine law with state and
      of `tangent_depends_on_step = true`.
- [ ] Laws for the other physics the formulation layer already describes: heat conduction,
      Darcy flow for Biot-type coupling, and Cosserat elasticity.
- [ ] Nonlocal plasticity in its integral form with `StateOf`, and its implicit-gradient
      form, to check that both routes give the same answer.
- [ ] YYYY Velocity-based dynamics: strain rates are available (`InfinitesimalStrain(:v)`
      and `ReferenceGradient(:v)` carry ``\dot{ε}`` and ``\dot{F}``, and a linear
      `KinematicRelation` bound to rates carries the rate of its quantity), but the strain
      itself of a formulation whose unknown is the velocity has to be built from it (the
      displacement at ``t_n`` plus the increment the integrator gives), which the kinematic
      graph cannot yet express.
- [ ] YYYY The rest of the sign convention (`boundary_conditions.md`, Sign conventions):
      outputs, essential values and initial stresses (Phase 6 of `sign_conventions.md`,
      which waits on the runtime) and the volume term of scalar diffusion (Phase 8).
- [ ] YYYY In a frame (`FrameComponents`): Robin coefficients diagonal in the frame,
      generalising `NormalTangential`, and essential conditions imposed by affine
      constraints; a report of the frame chosen for each set once a compile report exists.
- [ ] YYYY A product vertex of a scalar and a vector, with its variation by the product
      rule, on which `InertialForce` could be rebuilt (it is the only product the graph
      has).
- [ ] YYYY Mass that arrives with another velocity than the body's: a ``\dot{ρ}_0`` output,
      computed by the law over the step from the density in its state, and the term
      ``\dot{ρ}_0 (v - \hat{v})`` of the balance of momentum (`architecture.md`, Inertia).
      A rate of a law's output is not something the graph can express, so the law gives
      the rate itself.
- [ ] YYYY Mass carried through the body by a flux rather than supplied at a point: a
      density field with its own balance, ``\dot{ρ}_0 + \operatorname{Div} R = m``, whose
      value `inertia(Value(:ρ), a)` already reads, and the momentum the flux carries in the
      volume and across the boundary. This is a two-phase formulation, and the full Biot
      equations are probably the better route.
- [ ] YYYY A `wave_speeds` helper, and the impedances ``ρ c_p`` and ``ρ c_s`` of the
      Lysmer–Kuhlemeyer boundary (`boundary_conditions.md`, Absorbing boundaries), from a
      law's density and moduli; an estimate of the critical step of an explicit scheme
      from the same speeds.
- [ ] YYYY A perfectly matched layer for elastodynamics (`boundary_conditions.md`, Absorbing
      boundaries): laws with memory variables and spatially varying damping profiles, and,
      for the mixed forms, an auxiliary stress field defined only on the layer. A helper
      that builds its terms would spare users writing the standard forms by hand.

## 11. Element technology

Only Lagrange elements are admitted, and only scalar and vector fields can be interpolated.

- [ ] Interpolation of `SymmetricTensorField` and `TensorField` fields (`vectorise` in
      `interpolations.jl`), for mixed stress formulations.
- [ ] Further families through `is_supported_family`, starting with an `H(\mathrm{div})`
      family for mixed flux formulations.
- [ ] Static condensation of element-local fields, which are currently refused by the
      verification and would otherwise be part of the solution vector.
- [ ] Interface terms over interior facets (`ReferenceInterface`), coloured as pairs of
      cells, which `C^0` interior-penalty second-gradient terms and discontinuous Galerkin
      methods need.
- [ ] YYYY `InterfaceSet` regions, derived from cell sets through Ferrite's topology, and
      the trace status of a restricted field on the interior boundary of its domain
      (`explain`, strict mode).
- [ ] YYYY What is left of fields defined on part of the body (`architecture.md`, Fields on
      part of the body), whose discretisation, assembly and checks exist: essential
      conditions on such a field acting on the part of their region that bounds its domain
      (with the constraint handler, section 2), nonlocal averages of a quantity built from
      one renormalised over its domain (section 9), and its output written as `NaN` off
      its domain (section 5).
- [ ] Formulation templates beyond `NoTemplate`, starting with a second-gradient continuum
      discretised micromorphically, which translates continuum boundary conditions onto the
      auxiliary gradient field (`architecture.md`, Boundary traces).
- [ ] Hourglass modes of reduced integration: decide whether to warn, or to offer
      stabilisation. An explicit degree is honoured as it is.
- [ ] Dimensional reductions (`architecture.md`, Dimensional reductions) lift every field
      operator into three dimensions. What remains: integral nonlocal averages under
      `Axisymmetric()`, whose neighbourhoods are rings (refused by the grid check);
      generalised plane strain, whose uniform `ε₃₃` is one global unknown (waits on global
      unknowns, section 8); and, once essential conditions are imposed (section 2), a check
      that the components they select exist among the field's axes.

## 12. Performance and parallelism

- [ ] Choose the defaults for chunking and the number of tasks, once a full threaded
      assembly can be timed.
- [ ] Take the residual of a cached affine term as a sparse product with its piece, plus its
      constant part, instead of an element loop, if timing shows that it matters
      (`quadrature_and_assembly.md`, Global assembly).
- [ ] Profile the lookup of a law's state slot by entity (one `Dict` lookup per point for
      each stateful law), and replace it with an offset table if it costs measurably.
- [ ] Distributed assembly across processes, which is not yet part of any design.

## 13. Documentation and housekeeping

- [ ] `docs/make.jl` still lists the design pages that have moved from `docs/src` to `dev`,
      so the documentation build will fail. Decide which pages users should read, and either
      build them from `dev` or keep them out of the site.
- [ ] Write user-facing pages: installation, a first linear elastic problem from mesh to
      output, and a worked finite-strain example.
- [ ] Turn the test problems into examples once a problem can be solved from end to end.
- [ ] Verification against analytical solutions, once the solvers run.

---

## Out of scope

These have been considered and set aside, and are recorded so that they are not reopened by
accident.

- Penalty methods and a contact solver: constraints are exact, by elimination, and the
  assumptions that replace contact are checked after each step.
- Fully nonlocal theories without derivatives (peridynamics) and fractional operators, which
  are not weak forms in Hamersley's sense.
- Explicit time integration as an integrator: it would be a strategy of its own, since it
  assembles no stiffness.
- Ferrite's atomic assemblers: colouring gives bit-for-bit reproducible results, which a
  Newton iteration being diagnosed needs.
- An explicit (frozen) mass matrix: a mass matrix is cached only when it is exactly
  constant.
