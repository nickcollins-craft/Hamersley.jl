#=
YYYY
Tests of the formulation verification: the cases that motivated the restructure
(small-strain
elasticity, finite-strain PK1 and PK2, and a pulled-back thermo-mechanical problem), and
the mistakes it must catch.
=#


@testset "Formulation verification" begin
    u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
    F = DeformationGradient(:u)
    finite = FiniteStrain(motion=:u)

    @testset "Valid formulations" begin
        # Small-strain linear elasticity: rejected by the previous structure.
        @test passed(verification(small_strain_elasticity()))

        # Finite-strain neo-Hookean, ∫ P : δF dv_0.
        neo_hookean = ConstitutiveClosure(
            NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0),
            (F=F,),
        )
        pk1 = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(
                        Variation(F),
                        output(neo_hookean, :P),
                        ReferenceVolume(),
                    ),
                ),
            ),
            kinematics=finite,
        )
        @test passed(verification(pk1))

        # Finite strains with S and δE, ∫ S : δE dv_0.
        E = GreenLagrangeStrain(:u)
        saint_venant = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :saint_venant_kirchhoff;
                inputs=(E=GreenLagrangeStrainTensor(),),
                outputs=(S=SecondPiolaStress(),),
            ),
            (E=E,),
        )
        pk2 = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(
                        Variation(E),
                        output(saint_venant, :S),
                        ReferenceVolume(),
                    ),
                ),
            ),
            kinematics=finite,
        )
        @test passed(verification(pk2))

        # Finite-strain thermo-mechanics with a pulled-back spatial heat flux.
        @test passed(verification(finite_strain_thermomechanics()))
    end

    @testset "Cauchy stress over the reference volume" begin
        cauchy_law = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :spatial;
                inputs=(F=DeformationGradientTensor(),),
                outputs=(σ=CauchyStress(),),
            ),
            (F=F,),
        )
        term = Term(Variation(F), output(cauchy_law, :σ), ReferenceVolume())
        problem = Problem(;
            fields=(u,),
            equations=(Equation(:momentum, :u, term),),
            kinematics=finite,
        )
        report = verification(problem)
        @test !passed(report)
        @test has_issue(report, "not work-conjugate")
        @test has_issue(report, "wrap the flux in PullBack")
    end

    @testset "Infinitesimal strain under finite strains" begin
        problem = Problem(;
            fields=(u,),
            equations=Hamersley.problem_equations(small_strain_elasticity()),
            kinematics=finite,
        )
        @test has_issue(verification(problem), "only meaningful under SmallStrain")
    end

    @testset "Test sides" begin
        # A term whose variation acts on a different field than the equation's.
        T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
        source = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :source;
                inputs=(T=Temperature(),),
                outputs=(r=ReferenceVolumeDensity(ScalarField()),),
            ),
            (T=Value(:T),),
        )
        wrong_field = Problem(;
            fields=(u, T),
            equations=(
                Equation(
                    :heat,
                    :T,
                    Term(
                        Variation(Value(:u)),
                        output(source, :r),
                        ReferenceVolume(),
                    ),
                ),
            ),
            kinematics=SmallStrain(),
        )
        @test has_issue(verification(wrong_field), "is tested by T")

        # Undeclared fields and test fields.
        undeclared = Problem(;
            fields=(u,),
            equations=(Equation(:heat, :T),),
            kinematics=SmallStrain(),
        )
        @test has_issue(verification(undeclared), "undeclared test field T")
    end

    @testset "Motion field" begin
        problem = Problem(; fields=(u,), kinematics=FiniteStrain(motion=:v))
        @test has_issue(verification(problem), "motion field v is not declared")

        # The motion of a finite-strain problem is the displacement, F = I + ∇_0 u.
        v = Field(:v, VectorField(), Lagrange, 1; represents=Velocity())
        velocity_motion = Problem(; fields=(v,), kinematics=FiniteStrain(motion=:v))
        @test has_issue(
            verification(velocity_motion),
            "motion field v must represent Displacement(), but represents Velocity()",
        )
    end

    @testset "Kinematic vertices" begin
        # A strain of a field that is not the motion is reported, naming the field.
        T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
        v = Field(:v, VectorField(), Lagrange, 1; represents=Velocity())
        heat_strain = Problem(;
            fields=(u, T),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(
                        Variation(InfinitesimalStrain(:u)),
                        InfinitesimalStrain(:T),
                        ReferenceVolume(),
                    ),
                ),
            ),
            kinematics=SmallStrain(),
        )
        @test has_issue(
            verification(heat_strain),
            "InfinitesimalStrain(:T) must be built from a field representing the motion",
        )

        # A deformation gradient of a velocity is not Ḟ, and the message says what is.
        velocity_gradient = Problem(;
            fields=(v,),
            equations=(
                Equation(
                    :momentum,
                    :v,
                    Term(
                        Variation(ReferenceGradient(:v)),
                        output(
                            ConstitutiveClosure(
                                NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0),
                                (F=DeformationGradient(:v),),
                            ),
                            :P,
                        ),
                        ReferenceVolume(),
                    ),
                ),
            ),
            kinematics=SmallStrain(),
        )
        @test has_issue(
            verification(velocity_gradient),
            "Ḟ = ∇_0 v is ReferenceGradient(:v)",
        )

        # A viscous law asking for the strain rate accepts it from either unknown.
        viscous = PlaceholderConstitutiveLaw(
            :viscous;
            inputs=(ε_dot=RateOf(InfinitesimalStrainTensor()),),
            outputs=(σ=CauchyStress(),),
        )
        from_displacement =
            ConstitutiveClosure(viscous, (ε_dot=Rate(InfinitesimalStrain(:u)),))
        from_velocity = ConstitutiveClosure(viscous, (ε_dot=InfinitesimalStrain(:v),))
        @test isempty(Hamersley.binding_issues(from_displacement, (u,)))
        @test isempty(Hamersley.binding_issues(from_velocity, (v,)))
        from_strain = ConstitutiveClosure(viscous, (ε_dot=InfinitesimalStrain(:u),))
        @test length(Hamersley.binding_issues(from_strain, (u,))) == 1
    end

    @testset "Unknown outputs" begin
        neo_hookean = ConstitutiveClosure(
            NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0),
            (F=F,),
        )
        problem = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(
                        Variation(F),
                        output(neo_hookean, :S),
                        ReferenceVolume(),
                    ),
                ),
            ),
            kinematics=finite,
        )
        @test has_issue(verification(problem), "please choose from: P")
    end

    @testset "Dependence on unknowns" begin
        # A law whose stress output is declared to depend on no input leaves the momentum
        # equation without any unknown, so its rows of the tangent would be empty.
        function momentum_with(dependencies)
            mechanics = ConstitutiveClosure(
                PlaceholderConstitutiveLaw(
                    :hyperelastic;
                    inputs=(F=DeformationGradientTensor(),),
                    outputs=(P=FirstPiolaStress(),),
                    dependencies=dependencies,
                ),
                (F=F,),
            )
            problem = Problem(;
                fields=(u,),
                equations=(
                    Equation(
                        :momentum,
                        :u,
                        Term(Variation(F), output(mechanics, :P), ReferenceVolume()),
                    ),
                ),
                kinematics=finite,
            )
            return problem
        end
        @test has_issue(
            verification(momentum_with((P=(),))),
            "check the dependency declarations of hyperelastic",
        )

        # Leaving the output out of the declaration falls back to every input.
        undeclared_output = momentum_with(NamedTuple())
        @test passed(verification(undeclared_output))
        @test Hamersley.coupling_matrix(undeclared_output) == reshape([true], 1, 1)

        # An equation without terms is reported too.
        empty = Problem(;
            fields=(u,),
            equations=(Equation(:momentum, :u),),
            kinematics=finite,
        )
        @test has_issue(verification(empty), "equation momentum has no terms")

        # An unknown output is reported once, by rule 6, and not again as a missing
        # dependence.
        neo_hookean = ConstitutiveClosure(
            NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0),
            (F=F,),
        )
        unknown_output = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(Variation(F), output(neo_hookean, :S), ReferenceVolume()),
                ),
            ),
            kinematics=finite,
        )
        @test !has_issue(verification(unknown_output), "does not depend on any unknown")
    end

    @testset "Throwing on error" begin
        problem = Problem(; fields=(u,), kinematics=FiniteStrain(motion=:v))
        @test_throws ArgumentError verification(problem; throw_on_error=true)
    end

    @testset "Sign convention" begin
        # Tension is positive unless the problem says otherwise, and the report says which.
        default = small_strain_elasticity()
        @test Hamersley.sign_convention(default) === TensionPositive()
        @test occursin("sign convention: TensionPositive()", explain(default))

        # Compression positive is kept as declared, and changes nothing the verification
        # looks at.
        compressive = small_strain_elasticity(; sign_convention=CompressionPositive())
        @test Hamersley.sign_convention(compressive) === CompressionPositive()
        @test occursin("sign convention: CompressionPositive()", explain(compressive))
        @test passed(verification(compressive))

        # The convention measures normal quantities along the outward normal, or the
        # inward one.
        @test Hamersley.normal_sign(TensionPositive()) == 1
        @test Hamersley.normal_sign(CompressionPositive()) == -1

        # Anything else is refused when the problem is built.
        @test_throws TypeError Problem(;
            fields=(u,),
            kinematics=SmallStrain(),
            sign_convention=:compression,
        )
    end
end
