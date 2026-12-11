#=
YYYY
Tests of kinematic maps built from several fields, of their partial variations in the
equations of each field, of the traces those variations leave, and of writing a weak form
once and splitting it by test field. Small-strain Cosserat elasticity and a micromorphic
relative strain are the examples.
=#


# A user-defined tag, to check that new kinematic quantities and pairs can be added by
# dispatch alone: the micromorphic relative strain ∇u - χ and its conjugate stress.
struct RelativeStrainTensor <: Hamersley.AbstractKinematicQuantity end
struct RelativeStress <: Hamersley.AbstractStressMeasure end
Hamersley.quantity_configuration(::RelativeStrainTensor) = ReferenceConfiguration()
Hamersley.quantity_configuration(::RelativeStress) = ReferenceConfiguration()
Hamersley.is_conjugate_pair(::RelativeStrainTensor, ::RelativeStress) = true


"""
    cosserat_strain(values)

XXXX The small-strain Cosserat strain ``ε_{ij} = u_{j,i} + e_{ijk} ω_k`` (its value is not
needed by these tests, which only check the structure).
"""
cosserat_strain(values) = values.G


"""
    cosserat_relation(; affine = true)

XXXX The small-strain Cosserat strain as a kinematic relation of the displacement gradient
and the micro-rotation: linear, unless `affine` is `false`, when it stands for a strain of
finite rotations.
"""
cosserat_relation(; affine=true) = KinematicRelation(
    cosserat_strain;
    inputs=(G=MaterialGradient(Displacement()), ω=MicroRotation()),
    quantity=CosseratStrainTensor(),
    linearity=affine ? :linear : :nonlinear,
)


"""
    offset_thermal_strain(values)

XXXX The thermal strain ``ε - α (T - T_0) I``, with ``α = 10^{-5}`` and ``T_0 = 293``:
affine in the strain and the temperature, but not linear.
"""
offset_thermal_strain(values) = values.ε - 1.0e-5 * (values.T - 293.0) * one(values.ε)


"""
    small_strain_cosserat(; affine = true)

XXXX Small-strain Cosserat elasticity, written once as a virtual work and split into the
momentum and moment equations.
"""
function small_strain_cosserat(; affine=true)
    u = Field(:u, VectorField(), Lagrange, 2; represents=Displacement())
    ω = Field(:ω, VectorField(), Lagrange, 1; represents=MicroRotation())

    # The strain is shared by both fields; the wryness is the gradient of ω.
    ε = KinematicMap(
        cosserat_relation(; affine=affine),
        (G=ReferenceGradient(:u), ω=Value(:ω)),
    )
    κ = ReferenceGradient(:ω)
    law = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :cosserat_elasticity;
            inputs=(ε=CosseratStrainTensor(), κ=MaterialGradient(MicroRotation())),
            outputs=(σ=CosseratStress(), m=CoupleStress()),
            dependencies=(σ=(:ε,), m=(:κ,)),
            affine=true,
            symmetric_tangent=true,
        ),
        (ε=ε, κ=κ),
    )

    equations = split_by_test_field(
        Term(Variation(ε), output(law, :σ), ReferenceVolume()),
        Term(Variation(κ), output(law, :m), ReferenceVolume());
        names=(u=:momentum, ω=:moment),
    )
    problem = Problem(;
        fields=(u, ω),
        equations=equations,
        boundary_conditions=(
            EssentialBC(:u; on=:left, value=(0.0, 0.0, 0.0)),
            EssentialBC(:ω; on=:left, value=(0.0, 0.0, 0.0)),
        ),
        kinematics=SmallStrain(),
    )
    return problem
end


@testset "Kinematic maps" begin
    @testset "Cosserat elasticity" begin
        problem = small_strain_cosserat()
        @test passed(verification(problem))

        # The shared strain is varied in both equations; the wryness only in the moment one.
        momentum, moment = problem.equations
        @test Hamersley.equation_name(momentum) === :momentum
        @test length(Hamersley.equation_terms(momentum)) == 1
        @test length(Hamersley.equation_terms(moment)) == 2

        # Each field's traces come from the operators acting on it: ∇δu leaves δu, the
        # micro-rotation's value leaves nothing, and ∇δω leaves δω.
        @test Hamersley.derived_traces(problem, :u) == [ValueTrace()]
        @test Hamersley.derived_traces(problem, :ω) == [ValueTrace()]

        # The force stress depends on both fields, so both equations couple to both.
        @test Hamersley.is_affine(problem)
        @test Hamersley.coupling_matrix(problem) == [true true; true true]

        # A non-affine strain (finite rotations) makes the variations depend on both fields.
        finite = small_strain_cosserat(; affine=false)
        @test !Hamersley.is_affine(finite)
        @test Hamersley.coupling_matrix(finite) == [true true; true true]
    end

    @testset "Rates of linear relations" begin
        fields = (
            Field(:u, VectorField(), Lagrange, 2; represents=Displacement()),
            Field(:v, VectorField(), Lagrange, 2; represents=Velocity()),
            Field(:ω, VectorField(), Lagrange, 1; represents=MicroRotation()),
        )
        cosserat = cosserat_relation()
        ε = KinematicMap(cosserat, (G=ReferenceGradient(:u), ω=Value(:ω)))
        @test Hamersley.binding_rate_order(ε, fields) == 0
        @test Hamersley.quantity(ε, fields) === CosseratStrainTensor()

        # The strain rate ∇v - E ⋅ ω̇ is the same relation of the rates, and carries the
        # same tag as the rate of the strain, whichever field is the unknown.
        ε_dot = KinematicMap(cosserat, (G=ReferenceGradient(:v), ω=Rate(Value(:ω))))
        rate = Hamersley.RateOf(CosseratStrainTensor())
        @test Hamersley.binding_rate_order(ε_dot, fields) == 1
        @test Hamersley.quantity(ε_dot, fields) === rate
        @test Hamersley.quantity(Rate(ε), fields) === rate
        @test isempty(Hamersley.kinematic_binding_issues(ε_dot, fields))
        lifted = KinematicMap(cosserat, (G=Rate(ReferenceGradient(:u)), ω=Rate(Value(:ω))))
        @test Hamersley.quantity(lifted, fields) === rate

        # The second rate, from ∇a = (∇v)˙ and ω̈.
        ε_ddot = KinematicMap(
            cosserat,
            (G=Rate(ReferenceGradient(:v)), ω=Rate(Value(:ω); order=2)),
        )
        @test Hamersley.quantity(ε_ddot, fields) === Hamersley.RateOf(rate)

        # Inputs at different orders do not make a rate of anything.
        mixed = KinematicMap(cosserat, (G=ReferenceGradient(:v), ω=Value(:ω)))
        @test Hamersley.binding_rate_order(mixed, fields) === nothing
        issues = Hamersley.kinematic_binding_issues(mixed, fields)
        @test any(contains("input G expects"), issues)
        @test any(contains("every input must be a rate of the same order"), issues)

        # An affine relation that is not linear is not lifted: the rate of ε - α (T - T_0)
        # is not ε̇ - α (Ṫ - T_0).
        T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
        fields_T = (fields[2], T)
        thermal = KinematicRelation(
            offset_thermal_strain;
            inputs=(ε=InfinitesimalStrainTensor(), T=Temperature()),
            quantity=InfinitesimalStrainTensor(),
            linearity=:affine,
        )
        @test !Hamersley.is_linear(thermal)
        thermal_rate =
            KinematicMap(thermal, (ε=InfinitesimalStrain(:v), T=Rate(Value(:T))))
        @test Hamersley.binding_rate_order(thermal_rate, fields_T) === nothing
        @test any(
            contains("only if the relation is linear"),
            Hamersley.kinematic_binding_issues(thermal_rate, fields_T),
        )

        # A linear relation is affine, and a linearity outside the three is an error.
        @test Hamersley.is_affine(cosserat)
        @test Hamersley.is_affine(thermal)
        @test_throws ArgumentError KinematicRelation(
            cosserat_strain;
            inputs=(G=MaterialGradient(Displacement()), ω=MicroRotation()),
            quantity=CosseratStrainTensor(),
            linearity=:bilinear,
        )

        # The rate of a pattern is the pattern of its rates.
        pattern = AbstractFieldValue{ScalarField}
        @test Hamersley.tag_matches(
            Hamersley.rate_of(pattern),
            Hamersley.RateOf(Temperature()),
        )
    end

    @testset "Partial variations" begin
        ε = KinematicMap(cosserat_relation(), (G=ReferenceGradient(:u), ω=Value(:ω)))
        @test Hamersley.varied_fields(ε) == [:u, :ω]
        @test Hamersley.vertex_fields(ε, SmallStrain()) == [:u, :ω]
        @test Hamersley.boundary_traces(ε, :u) == (ValueTrace(),)
        @test Hamersley.boundary_traces(ε, :ω) == ()
        @test Hamersley.map_name(ε) === :cosserat_strain

        # A map is checked against its relation: the gradient of the micro-rotation is not
        # the gradient of the displacement, even though the two have the same shape.
        fields = (
            Field(:u, VectorField(), Lagrange, 2; represents=Displacement()),
            Field(:ω, VectorField(), Lagrange, 1; represents=MicroRotation()),
        )
        @test isempty(Hamersley.kinematic_binding_issues(ε, fields))
        swapped = KinematicMap(cosserat_relation(), (G=ReferenceGradient(:ω), ω=Value(:ω)))
        @test only(Hamersley.kinematic_binding_issues(swapped, fields)) ==
            "kinematic relation cosserat_strain input G expects " *
            "$(MaterialGradient(Displacement())) but is bound to a vertex carrying " *
            "$(MaterialGradient(MicroRotation()))"
        unbound = KinematicMap(cosserat_relation(), (G=ReferenceGradient(:u),))
        @test any(
            contains("input ω is not bound to any vertex"),
            Hamersley.kinematic_binding_issues(unbound, fields),
        )

        # The couple stress pairs with ∇δω, and no longer with ∇δu.
        small = SmallStrain()
        ∇ω, ∇u = MaterialGradient(MicroRotation()), MaterialGradient(Displacement())
        @test Hamersley.are_conjugate(small, ∇ω, CoupleStress())
        @test !Hamersley.are_conjugate(small, ∇u, CoupleStress())
        @test !Hamersley.are_conjugate(small, ∇ω, CauchyStress())

        # A term varying the strain in an equation of a third field is rejected.
        base = small_strain_cosserat()
        T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
        stray = Problem(;
            fields=(base.fields..., T),
            equations=(
                base.equations...,
                Equation(:heat, :T, Hamersley.equation_terms(first(base.equations))...),
            ),
            kinematics=SmallStrain(),
        )
        @test has_issue(verification(stray), "is tested by T but one of its terms varies")

        # A constitutive output beneath a kinematic map is still not allowed on the test
        # side.
        law = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :strain_law;
                inputs=(G=MaterialGradient(Displacement()),),
                outputs=(E=CosseratStrainTensor(),),
            ),
            (G=ReferenceGradient(:u),),
        )
        through_law = KinematicMap(
            KinematicRelation(
                identity;
                inputs=(E=CosseratStrainTensor(),),
                quantity=CosseratStrainTensor(),
            ),
            (E=output(law, :E),),
        )
        stress = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :stress;
                inputs=(ε=CosseratStrainTensor(),),
                outputs=(σ=CosseratStress(),),
            ),
            (ε=through_law,),
        )
        varied_law = Problem(;
            fields=(Field(:u, VectorField(), Lagrange, 1; represents=Displacement()),),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(Variation(through_law), output(stress, :σ), ReferenceVolume()),
                ),
            ),
            kinematics=SmallStrain(),
        )
        @test has_issue(verification(varied_law), "varies a constitutive output")
    end

    @testset "Micromorphic relative strain" begin
        u = Field(:u, VectorField(), Lagrange, 2; represents=Displacement())
        χ = Field(:χ, TensorField(), Lagrange, 1; represents=FieldValue(TensorField()))
        relative = KinematicMap(
            KinematicRelation(
                (values) -> values.G - values.χ;
                inputs=(G=MaterialGradient(Displacement()), χ=FieldValue(TensorField())),
                quantity=RelativeStrainTensor(),
                linearity=:affine,
                name=:relative_strain,
            ),
            (G=ReferenceGradient(:u), χ=Value(:χ)),
        )
        law = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :micromorphic;
                inputs=(e=RelativeStrainTensor(),),
                outputs=(s=RelativeStress(),),
                affine=true,
            ),
            (e=relative,),
        )
        equations = split_by_test_field(
            Term(Variation(relative), output(law, :s), ReferenceVolume());
            names=(u=:momentum, χ=:micro),
        )
        problem = Problem(;
            fields=(u, χ),
            equations=equations,
            boundary_conditions=(EssentialBC(:u; on=:left, value=(0.0, 0.0)),),
            kinematics=SmallStrain(),
        )
        @test passed(verification(problem))
        @test Hamersley.derived_traces(problem, :χ) == []
        @test Hamersley.is_affine(problem)
    end

    @testset "Splitting by test field" begin
        ε = KinematicMap(
            cosserat_relation(; affine=false),
            (G=ReferenceGradient(:u), ω=Value(:ω)),
        )
        σ = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :law;
                inputs=(ε=CosseratStrainTensor(),),
                outputs=(σ=CosseratStress(),),
            ),
            (ε=ε,),
        )
        term = Term(Variation(ε), output(σ, :σ), ReferenceVolume())

        # Every field a test side depends on needs a name, and every name a term.
        @test_throws ArgumentError split_by_test_field(term; names=(u=:momentum,))
        @test_throws ArgumentError split_by_test_field(
            term;
            names=(u=:momentum, ω=:moment, T=:heat),
        )
        equations = split_by_test_field(term; names=(ω=:moment, u=:momentum))
        @test [Hamersley.equation_name(eq) for eq in equations] == [:moment, :momentum]
    end
end


"""
    AuxiliaryGradientTemplate()

XXXX A template for a second-gradient continuum discretised with an auxiliary gradient field
``ψ ≈ ∇u``: the normal gradient of ``u`` is carried by ``ψ`` contracted with the normal.
"""
struct AuxiliaryGradientTemplate <: Hamersley.AbstractFormulationTemplate end

function Hamersley.translate_condition(
    ::AuxiliaryGradientTemplate,
    field::Symbol,
    trace::Hamersley.AbstractTrace,
    selection::Hamersley.AbstractComponentSelection,
)
    if field === :u && trace isa NormalGradientTrace
        return (:ψ, ValueTrace(), Normal(selection))
    end
    return (field, trace, selection)
end


"""
    micromorphic_second_gradient(conditions; template = AuxiliaryGradientTemplate())

XXXX A second-gradient continuum in micromorphic form, with an auxiliary gradient field
``ψ``
coupled energetically to ``∇u``: the relative strain ``ψ - ∇u`` and the gradient of ``ψ``,
written once and split by test field.
"""
function micromorphic_second_gradient(conditions; template=AuxiliaryGradientTemplate())
    u = Field(:u, VectorField(), Lagrange, 2; represents=Displacement())
    ψ = Field(:ψ, TensorField(), Lagrange, 1; represents=FieldValue(TensorField()))
    relative = KinematicMap(
        KinematicRelation(
            (values) -> values.ψ - values.G;
            inputs=(ψ=FieldValue(TensorField()), G=MaterialGradient(Displacement())),
            quantity=RelativeStrainTensor(),
            linearity=:affine,
            name=:relative_strain,
        ),
        (ψ=Value(:ψ), G=ReferenceGradient(:u)),
    )
    law = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :micromorphic_second_gradient;
            inputs=(
                e=RelativeStrainTensor(),
                K=MaterialGradient(FieldValue(TensorField())),
            ),
            outputs=(s=RelativeStress(), T=HyperStress()),
            dependencies=(s=(:e,), T=(:K,)),
            affine=true,
        ),
        (e=relative, K=ReferenceGradient(:ψ)),
    )
    equations = split_by_test_field(
        Term(Variation(relative), output(law, :s), ReferenceVolume()),
        Term(Variation(ReferenceGradient(:ψ)), output(law, :T), ReferenceVolume());
        names=(u=:momentum, ψ=:micro),
    )
    problem = Problem(;
        fields=(u, ψ),
        equations=equations,
        boundary_conditions=conditions,
        kinematics=SmallStrain(),
        template=template,
    )
    return problem
end


@testset "Second-gradient continua in mixed form" begin
    # The normal gradient of u is prescribed on ψ, contracted with the normal, and checked
    # against ψ: it can be imposed (by components or affine constraints), and leaves the
    # tangential part of ψ to the default.
    clamp = EssentialBC(:u; on=:left, value=(0.0, 0.0))
    normal_gradient =
        EssentialBC(:u; on=:left, trace=NormalGradientTrace(), value=(0.0, 0.0))
    problem = micromorphic_second_gradient((clamp, normal_gradient))
    @test passed(verification(problem))
    text = explain(problem)
    @test occursin("left: ψ ValueTrace() [normal component] — Prescribed", text)
    @test occursin("left: ψ ValueTrace() [tangential components] — DefaultedToZero", text)
    target, trace, selection = Hamersley.translated_condition(problem, normal_gradient)
    @test (target, trace, selection) == (:ψ, ValueTrace(), Normal())
    @test Hamersley.essential_imposition(problem.fields[2], trace, selection) isa
        Hamersley.AffineImposition

    # The value is written for ∂u/∂n, so its shape is that of u.
    scalar_gradient = EssentialBC(:u; on=:left, trace=NormalGradientTrace(), value=0.0)
    @test has_issue(verification(micromorphic_second_gradient((clamp, scalar_gradient))),
        "needs a tuple of numbers")

    # The double force is checked against its continuum trace, and loads ψ.
    double_force = NaturalBC(:u; on=:right, quantity=DoubleForce(), value=(1.0, 0.0))
    loaded = micromorphic_second_gradient((clamp, double_force))
    @test passed(verification(loaded))
    @test occursin("right: ψ ValueTrace() [normal component] — Loaded", explain(loaded))

    # Prescribing ψ n directly as well claims the same components twice.
    direct = EssentialBC(:ψ; on=:left, value=(0.0, 0.0), components=Normal())
    @test has_issue(
        verification(micromorphic_second_gradient((clamp, normal_gradient, direct))),
        "claimed by both an essential condition [normal component] and an essential",
    )

    # Without the template, the normal gradient of u does not exist in the mixed form.
    untranslated = micromorphic_second_gradient(
        (clamp, normal_gradient);
        template=Hamersley.NoTemplate(),
    )
    @test has_issue(verification(untranslated), "does not appear in the weak form")
end
