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
        u = Field(:u, VectorField(), Lagrange, 1)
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
    end

    @testset "Local solves" begin
        @test_throws NotYetImplemented Hamersley.solve_local(identity, 0.0, nothing)
    end
end
