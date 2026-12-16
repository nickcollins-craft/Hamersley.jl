#=
YYYY
Tests of boundary conditions: regions and component selections, value prescriptions,
the boundary terms that natural conditions (Robin values included) become, the conflict
rule, schedules of phases, and conditions on several regions.
=#


"""
    TwoRegionTie(field, regions, components)

XXXX A stand-in for a future periodic pair: an essential condition on two regions at once,
used to check that claims, conflicts, inheritance and releases treat such conditions as
a whole.
"""
struct TwoRegionTie{C} <: Hamersley.AbstractEssentialCondition
    field::Symbol
    trace::ValueTrace
    regions::Tuple{FacetSet,FacetSet}
    components::C
    value::Constant{Float64}
end

TwoRegionTie(field, regions; components=nothing) = TwoRegionTie(
    field,
    ValueTrace(),
    regions,
    Hamersley.component_selection(components),
    Constant(0.0),
)

Hamersley.condition_regions(bc::TwoRegionTie) = bc.regions
Hamersley.condition_label(::TwoRegionTie) = "a two-region tie"
Hamersley.with_components(bc::TwoRegionTie, components) =
    TwoRegionTie(bc.field, bc.trace, bc.regions, components, bc.value)


"""
    with_conditions(base, conditions; kinematics = base.kinematics,
                    reduction = base.reduction, strict = false)

XXXX Return `base` with its boundary conditions replaced by `conditions` (and, if given,
its kinematic assumption and dimensional reduction).
"""
function with_conditions(
    base,
    conditions;
    kinematics=base.kinematics,
    reduction=base.reduction,
    strict=false,
)
    problem = Problem(;
        fields=base.fields,
        equations=base.equations,
        boundary_conditions=conditions,
        kinematics=kinematics,
        reduction=reduction,
        strict_boundaries=strict,
    )
    return problem
end


"""
    with_schedule(base, schedule)

XXXX Return `base` with its boundary conditions replaced by `schedule`.
"""
function with_schedule(base, schedule)
    problem = Problem(;
        fields=base.fields,
        equations=base.equations,
        schedule=schedule,
        kinematics=base.kinematics,
        reduction=base.reduction,
    )
    return problem
end


@testset "Boundary conditions" begin
    elasticity = small_strain_elasticity()
    thermomechanics = finite_strain_thermomechanics()

    @testset "Regions and component selections" begin
        @test Hamersley.as_region(:top) == FacetSet(:top)
        @test Hamersley.region_label(EdgeSet(:top, :front)) ==
            "edge between top and front"
        @test Hamersley.component_selection(nothing) isa Hamersley.AllComponents
        @test Hamersley.component_selection([3, 1, 3]) == Hamersley.SomeComponents((1, 3))

        # Selections overlap without the dimension being known.
        some = Hamersley.SomeComponents
        except = Hamersley.AllComponentsExcept
        @test Hamersley.overlaps(some((1, 2)), some((2,)))
        @test !Hamersley.overlaps(some((1,)), some((2,)))
        @test !Hamersley.overlaps(some((3,)), except((3,)))
        @test Hamersley.overlaps(Hamersley.AllComponents(), some((2,)))

        # Removing components is how inherited conditions are restricted.
        @test Hamersley.remove_components(Hamersley.AllComponents(), some((3,))) ==
            except((3,))
        @test Hamersley.remove_components(except((3,)), some((1,))) == except((1, 3))
        @test Hamersley.remove_components(some((1, 2)), some((1, 2))) === nothing
        @test Hamersley.remove_components(Hamersley.AllComponents(), except((2,))) ==
            some((2,))

        # Normal and tangential parts complement each other, and never overlap.
        @test Hamersley.remove_components(Hamersley.AllComponents(), Normal()) ==
            Tangential()
        @test !Hamersley.overlaps(Normal(), Tangential())
        @test Hamersley.overlaps(Normal(), some((1,)))
        @test Hamersley.remove_components(Normal(), Normal()) === nothing
        @test Hamersley.selection_label(Normal(2)) == " [normal component, components 2]"
    end

    @testset "Value prescriptions" begin
        @test Hamersley.prescription(1.0) == Constant(1.0)
        @test Hamersley.prescription((X, t) -> t) isa Prescribed

        # A table interpolates linearly and holds its end values.
        ramp = Tabulated((0.0, 2.0), (0.0, 10.0))
        @test Hamersley.prescribed_value(ramp, nothing, 0.5) ≈ 2.5
        @test Hamersley.prescribed_value(ramp, nothing, -1.0) == 0.0
        @test Hamersley.prescribed_value(ramp, nothing, 3.0) == 10.0
        vector_ramp = Tabulated((0.0, 1.0), ((0.0, 0.0), (2.0, -4.0)))
        @test all(Hamersley.prescribed_value(vector_ramp, nothing, 0.5) .≈ (1.0, -2.0))
        @test Hamersley.breakpoints(ramp) == (0.0, 2.0)

        # Functions declare their kinks, and may see the current position.
        kinked = Prescribed((X, t) -> abs(t - 1); breakpoints=(1.0,))
        @test Hamersley.breakpoints(kinked) == (1.0,)
        hydrostatic = Prescribed((X, x, t) -> 10.0 - x[2]; current_position=true)
        @test Hamersley.prescribed_value(hydrostatic, (0.0, 0.0), 0.0; x=(0.0, 1.0)) == 9.0

        # Malformed tables and wrongly shaped values are reported.
        @test !isempty(Hamersley.table_issues(Tabulated((1.0, 0.0), (0.0, 1.0))))
        @test !isempty(Hamersley.table_issues(Tabulated((0.0, 1.0), (0.0,))))
        @test isempty(
            Hamersley.prescription_shape_issues(
                Constant((1.0, 2.0)),
                Hamersley.VectorValue(2),
            )
        )
        @test !isempty(
            Hamersley.prescription_shape_issues(
                Constant(1.0),
                Hamersley.VectorValue(nothing),
            )
        )
    end

    @testset "Checks on single conditions" begin
        # A traction needs a vector, and a scalar field has no components.
        scalar_traction =
            NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=1.0)
        @test has_issue(verification(with_conditions(elasticity, (scalar_traction,))),
            "needs a tuple of numbers")
        scalar_components = EssentialBC(:T; on=:left, value=0.0, components=1)
        @test has_issue(
            verification(with_conditions(thermomechanics, (scalar_components,))),
            "selects components of a scalar",
        )

        # A selected component may be given as a number, and must have the right length.
        @test passed(
            verification(
                with_conditions(
                    elasticity,
                    (EssentialBC(:u; on=:left, value=0.0, components=2),),
                )
            )
        )
        @test has_issue(
            verification(
                with_conditions(
                    elasticity,
                    (EssentialBC(:u; on=:left, value=(0.0, 0.0), components=2),),
                )
            ),
            "needs a tuple of 1 numbers",
        )

        # Area loads cannot act on points, and only follower loads may see the position.
        point_traction = NaturalBC(
            :u;
            on=VertexSet(:corner),
            quantity=ReferenceTraction(),
            value=(1.0, 0.0),
        )
        @test has_issue(verification(with_conditions(elasticity, (point_traction,))),
            "concentrated forces")
        dead_position = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            value=Prescribed((X, x, t) -> (x[1], 0.0); current_position=true),
        )
        @test has_issue(verification(with_conditions(elasticity, (dead_position,))),
            "only a follower")

        # A pinned point of a field with no traces is discrete, so it is not reported.
        u = Field(:u, VectorField(), Lagrange, 2; represents=Displacement())
        p = Field(:p, ScalarField(), Lagrange, 1; represents=Pressure())
        saddle = Problem(;
            fields=(u, p),
            equations=(
                Equation(
                    :incompressibility,
                    :p,
                    Term(Variation(Value(:p)), Divergence(:u), ReferenceVolume()),
                ),
            ),
            boundary_conditions=(EssentialBC(:p; on=VertexSet(:corner), value=0.0),),
            kinematics=SmallStrain(),
        )
        @test !has_issue(verification(saddle), "does not appear in the weak form")
    end

    @testset "Natural conditions as boundary terms" begin
        # Every natural condition becomes a term of its field's equation.
        @test length(Hamersley.problem_terms(elasticity)) == 2
        @test length(Hamersley.weak_form_terms(elasticity)) == 1

        # A follower pressure makes finite strains nonlinear and couples to the motion.
        pressure = NaturalBC(:u; on=:right, quantity=SpatialPressure(), value=1.0)
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
        linear_piola = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :linear_piola;
                inputs=(F=DeformationGradientTensor(),),
                outputs=(P=FirstPiolaStress(),),
                affine=true,
            ),
            (F=DeformationGradient(:u),),
        )
        momentum = Equation(
            :momentum,
            :u,
            Term(
                Variation(DeformationGradient(:u)),
                output(linear_piola, :P),
                ReferenceVolume(),
            ),
        )
        finite = Problem(;
            fields=(u,),
            equations=(momentum,),
            boundary_conditions=(pressure,),
            kinematics=FiniteStrain(motion=:u),
        )
        @test passed(verification(finite))
        @test !Hamersley.is_affine(finite)
        dead = Problem(;
            fields=(u,),
            equations=(momentum,),
            boundary_conditions=(
                NaturalBC(:u; on=:right, quantity=ReferencePressure(), value=1.0),
            ),
            kinematics=FiniteStrain(motion=:u),
        )
        @test Hamersley.is_affine(dead)

        # A pressure that depends on the current position depends on the motion itself.
        hydrostatic = NaturalBC(
            :u;
            on=:right,
            quantity=SpatialPressure(),
            value=Prescribed((X, x, t) -> 10.0 - x[2]; current_position=true),
        )
        term = Hamersley.condition_term(finite, hydrostatic)
        @test Hamersley.vertex_fields(Hamersley.term_flux(term), finite.kinematics) == [:u]
        @test Hamersley.vertex_fields(Hamersley.term_flux(term), SmallStrain()) == Symbol[]
    end

    @testset "Robin conditions and boundary terms" begin
        # A convective face is a natural condition with a Robin value: it is loaded.
        convection = NaturalBC(
            :T;
            on=:outer,
            quantity=ReferenceNormalFlux(),
            value=Robin(10.0; reference=293.15, offset=5.0),
        )
        robin = with_conditions(thermomechanics, (convection,))
        @test passed(verification(robin))
        @test occursin("outer: T ValueTrace() — Loaded", explain(robin))

        # The Robin load is affine in T, and couples the heat equation to T.
        term = Hamersley.condition_term(robin, convection)
        @test Hamersley.is_affine(Hamersley.term_flux(term), robin.kinematics)
        @test Hamersley.term_dependencies(term, robin.kinematics) == [:T]
        @test Hamersley.is_affine(robin, 1) == Hamersley.is_affine(thermomechanics)

        # A positive coefficient resists. A normal flux leaves the body, so it loads
        # q_n = h (T - T_∞) + q_0; a traction acts on the body, so it loads
        # t = -k (u - u_∞), entry by entry for vectors.
        @test Hamersley.robin_value(
            convection.value,
            ReferenceNormalFlux(),
            nothing,
            0.0,
            303.15,
        ) ≈ 105.0
        support = Robin(2.0; reference=(0.0, 1.0))
        @test all(
            Hamersley.robin_value(support, ReferenceTraction(), nothing, 0.0, (1.0, 1.0)) .≈
                (-2.0, 0.0)
        )
        @test Hamersley.robin_slope(support, ReferenceTraction()) == -2.0
        @test Hamersley.robin_slope(convection.value, ReferenceNormalFlux()) == 10.0

        # The sign depends on the quantity, so a Robin value is never evaluated without it.
        @test_throws ArgumentError Hamersley.prescribed_value(
            support,
            nothing,
            0.0;
            trace=(1.0, 1.0),
        )

        # A negative coefficient pushes the trace away from its reference. It has its uses,
        # so only strict mode reports it.
        heating = NaturalBC(
            :T;
            on=:outer,
            quantity=ReferenceNormalFlux(),
            value=Robin(-10.0; reference=293.15),
        )
        @test passed(verification(with_conditions(thermomechanics, (heating,))))
        @test has_issue(
            verification(with_conditions(thermomechanics, (heating,); strict=true)),
            "negative Robin coefficient",
        )
        @test !has_issue(
            verification(with_conditions(thermomechanics, (convection,); strict=true)),
            "negative Robin coefficient",
        )

        # Being natural, it shares a face with neither another natural condition nor an
        # essential one.
        heat_flux = NaturalBC(:T; on=:outer, quantity=ReferenceNormalFlux(), value=5.0)
        @test has_issue(
            verification(with_conditions(thermomechanics, (convection, heat_flux))),
            "claimed by both a natural condition and a natural condition",
        )
        fixed = EssentialBC(:T; on=:outer, value=300.0)
        @test has_issue(
            verification(with_conditions(thermomechanics, (convection, fixed))),
            "claimed by both a natural condition and an essential condition",
        )

        # Only natural conditions take Robin values, and Robin parts cannot nest.
        @test has_issue(
            verification(
                with_conditions(
                    thermomechanics,
                    (EssentialBC(:T; on=:outer, value=Robin(1.0)),),
                )
            ),
            "only a natural condition may have",
        )
        nested = NaturalBC(
            :T;
            on=:outer,
            quantity=ReferenceNormalFlux(),
            value=Robin(1.0; reference=Robin(2.0)),
        )
        @test has_issue(verification(with_conditions(thermomechanics, (nested,))),
            "depends on the solution")

        # A Robin value works against any trace: a pressure on a mixed flux field.
        q = Field(:q, VectorField(), Lagrange, 1; represents=FieldValue(VectorField()))
        p = Field(:p, ScalarField(), Lagrange, 1; represents=Pressure())
        darcy = Problem(;
            fields=(q, p),
            equations=(
                Equation(
                    :darcy,
                    :q,
                    Term(Variation(Divergence(:q)), Value(:p), ReferenceVolume()),
                ),
            ),
            boundary_conditions=(
                NaturalBC(
                    :q;
                    on=:outlet,
                    quantity=BoundaryPressure(),
                    value=Robin(0.5; reference=1.0e5),
                ),
            ),
            kinematics=SmallStrain(),
        )
        outlet = Hamersley.condition_term(darcy, only(Hamersley.phase_conditions(darcy)))
        @test Hamersley.term_test(outlet).vertex ==
            Hamersley.BoundaryTrace(:q, NormalComponentTrace())
        @test Hamersley.term_dependencies(outlet, darcy.kinematics) == [:q]

        # A boundary term written in an equation also loads its trace.
        T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
        fourier = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :fourier;
                inputs=(g=MaterialGradient(Temperature()),),
                outputs=(q=MaterialFlux(),),
                affine=true,
            ),
            (g=ReferenceGradient(:T),),
        )
        radiation = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :radiation;
                inputs=(T=Temperature(),),
                outputs=(q=ReferenceNormalFlux(),),
            ),
            (T=Value(:T),),
        )
        heat = Problem(;
            fields=(T,),
            equations=(
                Equation(
                    :heat,
                    :T,
                    Term(
                        Variation(ReferenceGradient(:T)),
                        output(fourier, :q),
                        ReferenceVolume(),
                    ),
                    Term(
                        Variation(Value(:T)),
                        output(radiation, :q),
                        ReferenceBoundary();
                        on=:outer,
                    ),
                ),
            ),
            boundary_conditions=(EssentialBC(:T; on=:inner, value=300.0),),
            kinematics=SmallStrain(),
            strict_boundaries=true,
        )
        @test passed(verification(heat))
        @test occursin("outer: T ValueTrace() — LoadedByTerm", explain(heat))
    end

    @testset "Conflicts" begin
        clamp = EssentialBC(:u; on=:right, value=(0.0, 0.0))
        traction = NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.0))
        @test has_issue(verification(with_conditions(elasticity, (clamp, traction))),
            "claimed by both an essential condition and a natural condition")
        @test has_issue(verification(with_conditions(elasticity, (traction, traction))),
            "claimed by both a natural condition and a natural condition")

        # Different components of one face do not conflict.
        roller = EssentialBC(:u; on=:right, value=0.0, components=1)
        shear = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            value=1.0,
            components=2,
        )
        mixed = with_conditions(elasticity, (roller, shear))
        @test passed(verification(mixed))
        @test occursin("right: u ValueTrace() [components 1] — Prescribed", explain(mixed))

        # A sliding face prescribes the normal component, by affine constraints off the
        # axes, and leaves the tangential ones loaded by default.
        sliding = with_conditions(
            elasticity,
            (EssentialBC(:u; on=:right, value=0.0, components=Normal()),),
        )
        @test passed(verification(sliding))
        @test Hamersley.imposition(
            only(Hamersley.phase_conditions(sliding)),
            first(
                elasticity.fields,
            )
        ) isa Hamersley.AffineImposition
        text = explain(sliding)
        @test occursin("right: u ValueTrace() [normal component] — Prescribed", text)
        @test occursin("right: u ValueTrace() [tangential components] — DefaultedToZero",
            text)

        # Two pins of the same point conflict too.
        pin = EssentialBC(:u; on=VertexSet(:corner), value=(0.0, 0.0))
        @test has_issue(verification(with_conditions(elasticity, (pin, pin))),
            "claimed by both an essential condition and an essential condition")
    end

    @testset "Schedules" begin
        # Traction on the right, then the second component held where it stopped.
        clamp = EssentialBC(:u; on=:left, value=(0.0, 0.0))
        traction = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            value=Tabulated((0.0, 1.0), ((0.0, 0.0), (1.0, -2.0))),
        )
        hold = EssentialBC(:u; on=:right, value=-0.01, components=2)
        schedule = Schedule(
            Phase(:loading; conditions=(clamp, traction), until=AtTime(1.0)),
            Phase(:holding; conditions=(hold,), until=AtTime(2.0)),
            Phase(:unloading; conditions=(Release(:u; on=:right),)),
        )
        problem = with_schedule(elasticity, schedule)
        @test passed(verification(problem))

        # The traction keeps every component but the one the later phase takes over.
        holding = Hamersley.phase_conditions(problem, :holding)
        kept = only(filter(bc -> bc isa NaturalBC, holding))
        @test Hamersley.bc_components(kept) == Hamersley.AllComponentsExcept((2,))
        @test length(Hamersley.phase_conditions(problem, :unloading)) == 1

        # The report shows each phase.
        text = explain(problem)
        @test occursin("phase holding (until AtTime(2.0)):", text)
        @test occursin("right: u ValueTrace() [all components except 2] — Loaded", text)
        @test occursin("right: u ValueTrace() [components 2] — Prescribed", text)

        # Malformed schedules are reported.
        bad = Schedule(
            Phase(:first; conditions=(clamp,), until=AtTime(2.0)),
            Phase(:first; conditions=(Release(:u; on=:top),), until=AtTime(1.0)),
            Phase(:third),
        )
        report = verification(with_schedule(elasticity, bad))
        @test has_issue(report, "phase first is declared more than once")
        @test has_issue(report, "which is not after 2.0")
        @test has_issue(report, "which it does not inherit")
        endless = Schedule(Phase(:first; conditions=(clamp,)), Phase(:second))
        @test has_issue(verification(with_schedule(elasticity, endless)),
            "is never reached")

        # A conflict in one phase names the phase.
        conflicting = Schedule(
            Phase(:first; conditions=(clamp, traction), until=AtTime(1.0)),
            Phase(
                :second;
                conditions=(EssentialBC(:u; on=:left, value=0.0, components=1),
                    NaturalBC(:u; on=:left, quantity=ReferenceTraction(), value=1.0,
                        components=1))
            ),
        )
        @test has_issue(verification(with_schedule(elasticity, conflicting)),
            "in phase second, trace ValueTrace() of field u on left")

        # Boundary conditions and a schedule cannot both be given.
        @test_throws ArgumentError Problem(;
            fields=elasticity.fields,
            boundary_conditions=(clamp,),
            schedule=schedule,
            kinematics=SmallStrain(),
        )
        @test_throws ArgumentError Hamersley.phase_conditions(problem, :missing)
    end

    @testset "Linearity per phase" begin
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
        linear_piola = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :linear_piola;
                inputs=(F=DeformationGradientTensor(),),
                outputs=(P=FirstPiolaStress(),),
                affine=true,
            ),
            (F=DeformationGradient(:u),),
        )
        momentum = Equation(
            :momentum,
            :u,
            Term(
                Variation(DeformationGradient(:u)),
                output(linear_piola, :P),
                ReferenceVolume(),
            ),
        )

        # A dead pressure, then a follower pressure on the same face.
        schedule = Schedule(
            Phase(
                :dead;
                conditions=(
                    NaturalBC(:u; on=:right, quantity=ReferencePressure(), value=1.0),
                ),
                until=AtTime(1.0),
            ),
            Phase(
                :follower;
                conditions=(
                    NaturalBC(:u; on=:right, quantity=SpatialPressure(), value=1.0),
                ),
            ),
        )
        problem = Problem(;
            fields=(u,),
            equations=(momentum,),
            schedule=schedule,
            kinematics=FiniteStrain(motion=:u),
        )
        @test passed(verification(problem))
        @test Hamersley.is_affine(problem, :dead)
        @test !Hamersley.is_affine(problem, :follower)
        @test !Hamersley.is_affine(problem)
        @test Hamersley.default_strategy(problem, :dead) isa CachedFactorisationStrategy
        @test Hamersley.default_strategy(problem, :follower) isa NewtonStrategy
    end

    @testset "Conditions on several regions" begin
        tie = TwoRegionTie(:u, (FacetSet(:left), FacetSet(:right)))

        # A condition on two regions claims both, and excludes other claims on either.
        claims = Hamersley.trace_claims(elasticity, [tie])
        @test [claim.region for claim in claims] == [FacetSet(:left), FacetSet(:right)]
        @test all(claim -> claim.status isa Hamersley.PrescribedTrace, claims)
        traction = NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.0))
        @test !isempty(Hamersley.verification_conflicts(elasticity, [tie, traction]))
        @test isempty(
            Hamersley.verification_conflicts(
                elasticity,
                [
                    tie,
                    NaturalBC(:u; on=:top, quantity=ReferenceTraction(), value=(1.0, 0.0))
                ],
            )
        )

        # Replacing components on one region restricts the pair as a whole, and releasing
        # either region removes it.
        schedule = Schedule(
            Phase(:tied; conditions=(tie,), until=AtTime(1.0)),
            Phase(
                :partly;
                conditions=(EssentialBC(:u; on=:right, value=0.0, components=1),),
                until=AtTime(2.0),
            ),
            Phase(:released; conditions=(Release(:u; on=:left),)),
        )
        problem = with_schedule(elasticity, schedule)
        partly = only(
            filter(bc -> bc isa TwoRegionTie,
                Hamersley.phase_conditions(problem, :partly))
        )
        @test Hamersley.bc_components(partly) == Hamersley.AllComponentsExcept((1,))
        released = Hamersley.phase_conditions(problem, :released)
        @test !any(bc -> bc isa TwoRegionTie, released)
        @test isempty(Hamersley.ineffective_releases(schedule))
    end

    @testset "Regions on grids" begin
        grid = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
        Ferrite.addvertexset!(grid, "corner", x -> x[1] ≈ -1 && x[2] ≈ -1)
        pinned = with_conditions(
            elasticity,
            (EssentialBC(:u; on=VertexSet(:corner), value=(0.0, 0.0)),),
        )
        @test isempty(Hamersley.grid_issues(grid, pinned))
        missing_vertex = with_conditions(
            elasticity,
            (EssentialBC(:u; on=VertexSet(:nowhere), value=(0.0, 0.0)),),
        )
        @test any(contains("no vertex set named nowhere"),
            Hamersley.grid_issues(grid, missing_vertex))

        # Edges are a 3D region, given as the meeting of two facet sets.
        edge = EssentialBC(:u; on=EdgeSet(:top, :left), value=(0.0, 0.0))
        @test any(contains("needs a 3D grid"),
            Hamersley.grid_issues(grid, with_conditions(elasticity, (edge,))))
        hexahedra = Ferrite.generate_grid(Ferrite.Hexahedron, (1, 1, 1))
        edge_problem = with_conditions(elasticity, (edge,); reduction=NoReduction())
        @test isempty(Hamersley.grid_issues(hexahedra, edge_problem))
        named_edge = EssentialBC(:u; on=EdgeSet(:crease), value=(0.0, 0.0))
        named_problem = with_conditions(elasticity, (named_edge,); reduction=NoReduction())
        @test any(contains("no named edge sets"),
            Hamersley.grid_issues(hexahedra, named_problem))
    end
end
