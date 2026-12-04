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
    small_strain_cosserat(; affine = true)

XXXX Small-strain Cosserat elasticity, written once as a virtual work and split into the
momentum and moment equations.
"""
function small_strain_cosserat(; affine=true)
    u = Field(:u, VectorField(), Lagrange, 2)
    ω = Field(:ω, VectorField(), Lagrange, 1)

    # The strain is shared by both fields; the wryness is the gradient of ω.
    ε = KinematicMap(
        cosserat_strain;
        inputs=(G=ReferenceGradient(:u), ω=Value(:ω)),
        quantity=CosseratStrainTensor(),
        affine=affine,
    )
    κ = ReferenceGradient(:ω)
    law = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :cosserat_elasticity;
            inputs=(ε=CosseratStrainTensor(), κ=MaterialGradient(VectorField())),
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

    @testset "Partial variations" begin
        ε = KinematicMap(
            cosserat_strain;
            inputs=(G=ReferenceGradient(:u), ω=Value(:ω)),
            quantity=CosseratStrainTensor(),
            affine=true,
        )
        @test Hamersley.varied_fields(ε) == [:u, :ω]
        @test Hamersley.vertex_fields(ε, SmallStrain()) == [:u, :ω]
        @test Hamersley.boundary_traces(ε, :u) == (ValueTrace(),)
        @test Hamersley.boundary_traces(ε, :ω) == ()
        @test ε.name === :cosserat_strain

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
                inputs=(G=MaterialGradient(VectorField()),),
                outputs=(E=CosseratStrainTensor(),),
            ),
            (G=ReferenceGradient(:u),),
        )
        through_law = KinematicMap(
            identity;
            inputs=(E=output(law, :E),),
            quantity=CosseratStrainTensor(),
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
            fields=(Field(:u, VectorField(), Lagrange, 1),),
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
        u = Field(:u, VectorField(), Lagrange, 2)
        χ = Field(:χ, TensorField(), Lagrange, 1)
        relative = KinematicMap(
            (values) -> values.G - values.χ;
            inputs=(G=ReferenceGradient(:u), χ=Value(:χ)),
            quantity=RelativeStrainTensor(),
            affine=true,
            name=:relative_strain,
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
            cosserat_strain;
            inputs=(G=ReferenceGradient(:u), ω=Value(:ω)),
            quantity=CosseratStrainTensor(),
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
    u = Field(:u, VectorField(), Lagrange, 2)
    ψ = Field(:ψ, TensorField(), Lagrange, 1)
    relative = KinematicMap(
        (values) -> values.ψ - values.G;
        inputs=(ψ=Value(:ψ), G=ReferenceGradient(:u)),
        quantity=RelativeStrainTensor(),
        affine=true,
        name=:relative_strain,
    )
    law = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :micromorphic_second_gradient;
            inputs=(e=RelativeStrainTensor(), K=MaterialGradient(TensorField())),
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
