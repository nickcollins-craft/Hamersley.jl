#=
YYYY
Tests of the constitutive law interface and the library declarations.
=#


@testset "Material interface" begin
    @testset "Library declarations" begin
        elasticity =
            IsotropicLinearElasticity(bulk_modulus=1, shear_modulus=2.0)
        @test elasticity.K === 1.0
        @test Hamersley.constitutive_law_inputs(elasticity) ==
            (ε=InfinitesimalStrainTensor(),)
        @test Hamersley.constitutive_law_outputs(elasticity) == (σ=CauchyStress(),)
        @test Hamersley.is_affine(elasticity)
        @test Hamersley.tangent_is_symmetric(elasticity)

        neo_hookean = NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0)
        @test Hamersley.constitutive_law_inputs(neo_hookean) ==
            (F=DeformationGradientTensor(),)
        @test !Hamersley.is_affine(neo_hookean)
        @test Hamersley.tangent_is_symmetric(neo_hookean)

        # By default every output depends on every input.
        @test Hamersley.output_dependencies(neo_hookean) == (P=(:F,),)
    end

    @testset "Densities" begin
        # The density is optional: without it the law declares only its moduli, and with
        # it the density too, promoted to the type of the moduli. (Calling both methods
        # also checks that they are not ambiguous.)
        without = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=2.0)
        with = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=2.0, density=3)
        @test Hamersley.density(without) === nothing
        @test Hamersley.density(with) === 3.0
        @test Hamersley.constitutive_law_parameters(without) ==
            (bulk_modulus=1.0, shear_modulus=2.0)
        @test Hamersley.constitutive_law_parameters(with) ==
            (bulk_modulus=1.0, shear_modulus=2.0, density=3.0)
        rubber = NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0, density=1100)
        @test Hamersley.density(rubber) === 1100.0
        @test Hamersley.density(NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0)) ===
            nothing

        # A copy with other parameters keeps the density, and the type.
        stiffer = Hamersley.with_parameters(with, (shear_modulus=5,))
        @test stiffer isa typeof(with)
        @test (stiffer.G, stiffer.ρ) == (5.0, 3.0)
        lighter = Hamersley.with_parameters(with, (density=1,))
        @test lighter.ρ === 1.0

        # No output reads the density, so a varying density raises no output's degree.
        @test Hamersley.parameter_dependencies(with) == (σ=(:bulk_modulus, :shear_modulus),)
        @test Hamersley.declared_parameter_dependencies(with, :σ) ==
            (:bulk_modulus, :shear_modulus)

        # A law whose density does not evolve names no density output.
        @test Hamersley.density_output(with) === nothing
        @test isempty(Hamersley.density_output_issues(with))
    end

    @testset "Placeholder laws" begin
        law = PlaceholderConstitutiveLaw(
            :coupled;
            inputs=(F=DeformationGradientTensor(), T=Temperature()),
            outputs=(P=FirstPiolaStress(),),
        )
        @test Hamersley.output_dependencies(law) == (P=(:F, :T),)
        @test Hamersley.constitutive_law_name(law) === :coupled

        # An output the declaration leaves out depends on every input, and only an
        # explicit empty tuple makes it depend on none.
        partial = PlaceholderConstitutiveLaw(
            :partial;
            inputs=(F=DeformationGradientTensor(), T=Temperature()),
            outputs=(P=FirstPiolaStress(), r=ReferenceVolumeDensity(ScalarField())),
            dependencies=(r=(:T,),),
        )
        @test Hamersley.declared_dependencies(partial, :P) == (:F, :T)
        @test Hamersley.declared_dependencies(partial, :r) == (:T,)
        constant = PlaceholderConstitutiveLaw(
            :constant;
            inputs=(F=DeformationGradientTensor(),),
            outputs=(P=FirstPiolaStress(),),
            dependencies=(P=(),),
        )
        @test Hamersley.declared_dependencies(constant, :P) == ()
        step = TimeStep(t_n=0.0, dt=1.0)
        @test_throws NotYetImplemented Hamersley.constitutive_update(
            law,
            (;),
            nothing,
            step,
        )

        # A law whose own method is untyped in the step is not ambiguous with the fallback.
        signature = (typeof(law), Any, Any, Any)
        @test length(methods(Hamersley.constitutive_update, signature)) == 1
    end

    @testset "Bindings" begin
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
        neo_hookean = NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0)

        # A binding with the right tag has no issues.
        good = ConstitutiveClosure(neo_hookean, (F=DeformationGradient(:u),))
        @test isempty(Hamersley.binding_issues(good, (u,)))

        # A binding with the wrong tag, or an unknown slot, is reported.
        wrong_tag = ConstitutiveClosure(neo_hookean, (F=GreenLagrangeStrain(:u),))
        @test length(Hamersley.binding_issues(wrong_tag, (u,))) == 1
        unknown_slot =
            ConstitutiveClosure(neo_hookean, (F=DeformationGradient(:u), E=Value(:u)))
        @test length(Hamersley.binding_issues(unknown_slot, (u,))) == 1

        # The inertia accepts the acceleration however it is obtained, and reports a rate
        # of the wrong order.
        v = Field(:v, VectorField(), Lagrange, 1; represents=Velocity())
        dense = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0, density=3.0)
        material = ConstitutiveClosure(dense, (ε=InfinitesimalStrain(:u),))
        second_rate = inertia(material, Rate(Value(:u); order=2))
        @test isempty(Hamersley.inertia_issues(second_rate, (u,)))
        velocity_rate = inertia(material, Rate(Value(:v)))
        @test isempty(Hamersley.inertia_issues(velocity_rate, (u, v)))
        first_rate = inertia(material, Rate(Value(:u)))
        @test length(Hamersley.inertia_issues(first_rate, (u,))) == 1

        # A law with no density is reported, and so is a density vertex of the wrong tag.
        light = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0)
        weightless = inertia(
            ConstitutiveClosure(light, (ε=InfinitesimalStrain(:u),)),
            Rate(Value(:u); order=2),
        )
        issues = Hamersley.inertia_issues(weightless, (u,))
        @test length(issues) == 1
        @test occursin("density = ", only(issues))
        stress_as_density = inertia(output(material, :σ), Rate(Value(:u); order=2))
        @test length(Hamersley.inertia_issues(stress_as_density, (u,))) == 1

        # The force is a vector per unit reference volume, affine in the acceleration when
        # its density is a parameter, and depends on the fields of the acceleration alone.
        @test Hamersley.quantity(second_rate, (u,)) ==
            ReferenceVolumeDensity(VectorField())
        @test Hamersley.is_affine(second_rate, SmallStrain())
        @test Hamersley.vertex_fields(second_rate, SmallStrain()) == [:u]
        @test Hamersley.collect_constitutive(second_rate) == [material]

        # A slot that declares an abstract type accepts every tag of that type, and a rate
        # of one accepts rates of the same order only.
        @test Hamersley.tag_matches(AbstractFieldValue{ScalarField}, Temperature())
        @test Hamersley.tag_matches(AbstractFieldValue{ScalarField}, Pressure())
        @test !Hamersley.tag_matches(AbstractFieldValue{ScalarField}, Displacement())
        @test !Hamersley.tag_matches(Temperature(), Pressure())
        @test Hamersley.tag_matches(AbstractMotion, Acceleration())
        scalar_rate = RateOf(AbstractFieldValue{ScalarField})
        @test Hamersley.tag_matches(scalar_rate, RateOf(Temperature()))
        @test !Hamersley.tag_matches(scalar_rate, RateOf(RateOf(Temperature())))
        @test !Hamersley.tag_matches(scalar_rate, Temperature())
    end

    @testset "Local solves" begin
        @test_throws NotYetImplemented Hamersley.solve_local(identity, 0.0, nothing)
    end
end
