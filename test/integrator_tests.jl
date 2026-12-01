#=
YYYY
Tests of the time integrators: the rate factors they supply to the linearisation, their
assignment to fields, and the verification of every rate against them (rule 12).
=#


"""
    time_integration_messages(problem)

XXXX Return the messages of rule 12 alone for `problem`.
"""
time_integration_messages(problem) = Hamersley.verification_time_integration(problem)


@testset "Time integrators" begin
    @testset "Rate factors" begin
        Δt = 0.1

        @test Hamersley.rate_factor(QuasiStatic(), 1, Δt) == 0.0
        @test Hamersley.rate_factor(BackwardEuler(), 1, Δt) ≈ 1/Δt
        @test_throws ArgumentError Hamersley.rate_factor(BackwardEuler(), 2, Δt)

        # Average-acceleration Newmark: γ/(βΔt) and 1/(βΔt²).
        newmark = Newmark(beta = 1/4, gamma = 1/2)
        @test Hamersley.rate_factor(newmark, 1, Δt) ≈ (1/2)/((1/4)*Δt)
        @test Hamersley.rate_factor(newmark, 2, Δt) ≈ 1/((1/4)*Δt^2)
    end

    @testset "Orders and labels" begin
        @test Hamersley.max_order(QuasiStatic()) == 2
        @test Hamersley.max_order(BackwardEuler()) == 1
        @test Hamersley.max_order(Newmark(beta = 1/4, gamma = 1/2)) == 2
        @test Hamersley.integrator_label(Newmark(beta = 0.25, gamma = 0.5)) ==
            "Newmark(beta = 0.25, gamma = 0.5)"
        @test Hamersley.rate_label(Rate(Value(:T))) == "Rate(Value(:T); order = 1)"
        @test Hamersley.rate_label(Rate(Value(:T); order=2, field=:T)) ==
            "Rate(Value(:T); order = 2, field = :T)"
    end

    @testset "Assignment to fields" begin
        # Integrators are given per field; a field left out has none.
        problem = thermoviscous_problem(
            (T_dot=Rate(Value(:T)),);
            time_integration=(u=Newmark(beta = 1/4, gamma = 1/2), T=BackwardEuler()),
        )
        @test Hamersley.field_integrator(problem, :T) === BackwardEuler()
        @test Hamersley.field_integrator(problem, :u) isa Newmark
        @test Hamersley.field_integrator(thermoviscous_problem((;)), :u) === nothing

        # Only integrators are accepted.
        @test_throws ArgumentError thermoviscous_problem(
            (;);
            time_integration=(u=:backward_euler,),
        )

        # The report lists every integrator, or says there is none.
        @test occursin(
            "time integration: u: Newmark(beta = 0.25, gamma = 0.5), T: BackwardEuler()",
            explain(problem),
        )
        @test occursin("time integration: none", explain(small_strain_elasticity()))
    end

    @testset "Verification of rates (rule 12)" begin
        both = (u=BackwardEuler(), T=BackwardEuler())
        newmark = Newmark(beta = 1/4, gamma = 1/2)

        # Rates of fields with integrators that define their order pass.
        good = thermoviscous_problem(
            (ε_dot=Rate(InfinitesimalStrain(:u)), T_dot=Rate(Value(:T)));
            time_integration=both,
        )
        @test passed(verification(good))
        @test passed(
            verification(
                thermoviscous_problem(
                    (a=Rate(InfinitesimalStrain(:u); order=2),);
                    time_integration=(u=newmark,),
                ),
            ),
        )

        # A problem without rates needs no integrators.
        @test isempty(time_integration_messages(thermoviscous_problem((;))))

        # A rate of a field without an integrator is reported, not silently zero...
        missing_T = time_integration_messages(
            thermoviscous_problem(
                (T_dot=Rate(Value(:T)),);
                time_integration=(u=BackwardEuler(),),
            ),
        )
        @test length(missing_T) == 1
        @test occursin(
            "Rate(Value(:T); order = 1) is integrated by field(s) T, which have no time " *
            "integrator",
            only(missing_T),
        )
        @test occursin("time_integration = (T = BackwardEuler(),)", only(missing_T))

        # ... while an explicit QuasiStatic() is a deliberate steady solve.
        @test isempty(
            time_integration_messages(
                thermoviscous_problem(
                    (T_dot=Rate(Value(:T)),);
                    time_integration=(T=QuasiStatic(),),
                ),
            ),
        )

        # An integrator must belong to a declared field.
        undeclared = time_integration_messages(
            thermoviscous_problem((;); time_integration=(w=BackwardEuler(),)),
        )
        @test only(undeclared) ==
            "time_integration names undeclared field w, please choose from: u, T"

        # The integrator must define the order of the rate.
        too_high = time_integration_messages(
            thermoviscous_problem(
                (T_ddot=Rate(Value(:T); order=2),);
                time_integration=both,
            ),
        )
        @test occursin(
            "Rate(Value(:T); order = 2) has order 2, which BackwardEuler() does not define",
            only(too_high),
        )
    end

    @testset "Rates of quantities of several fields" begin
        mixed = (u=Newmark(beta = 1/4, gamma = 1/2), T=BackwardEuler())

        # Fields that share an integrator agree, so nothing needs naming.
        @test isempty(
            time_integration_messages(
                thermoviscous_problem(
                    (θ_dot=Rate(THERMAL_STRAIN),);
                    time_integration=(u=BackwardEuler(), T=BackwardEuler()),
                ),
            ),
        )

        # Fields with different integrators must be resolved by naming one.
        ambiguous = time_integration_messages(
            thermoviscous_problem((θ_dot=Rate(THERMAL_STRAIN),); time_integration=mixed),
        )
        @test occursin("depends on fields with different time integrators", only(ambiguous))
        @test occursin(
            "u (Newmark(beta = 0.25, gamma = 0.5)), T (BackwardEuler())",
            only(ambiguous),
        )
        @test occursin("Rate(…; field = :u)", only(ambiguous))
        @test isempty(
            time_integration_messages(
                thermoviscous_problem(
                    (θ_dot=Rate(THERMAL_STRAIN; field=:T),);
                    time_integration=mixed,
                ),
            ),
        )

        # The named field decides alone: its order is checked against its integrator.
        @test occursin(
            "does not define",
            only(
                time_integration_messages(
                    thermoviscous_problem(
                        (θ_ddot=Rate(THERMAL_STRAIN; order=2, field=:T),);
                        time_integration=mixed,
                    ),
                ),
            ),
        )

        # A named field must be one the rate depends on.
        @test occursin(
            "names field w, which its vertex does not depend on, please choose from: u, T",
            only(
                time_integration_messages(
                    thermoviscous_problem(
                        (θ_dot=Rate(THERMAL_STRAIN; field=:w),);
                        time_integration=mixed,
                    ),
                ),
            ),
        )

        # Under small strains a field's own rate depends on that field alone, so
        # naming it is never needed.
        @test isempty(
            time_integration_messages(
                thermoviscous_problem(
                    (ε_dot=Rate(InfinitesimalStrain(:u)), T_dot=Rate(Value(:T)));
                    time_integration=mixed,
                ),
            ),
        )
    end

    @testset "Rates of vertices without fields" begin
        lagged = Rate(StateOf(:law, :κ; quantity=InfinitesimalStrainTensor()))
        messages = time_integration_messages(
            thermoviscous_problem((κ_dot=lagged,); time_integration=(u=BackwardEuler(),)),
        )
        @test occursin("depends on no field, so no time integrator applies", only(messages))
    end
end


@testset "Time steps" begin
    # A step runs from its start for its length, in a common type.
    step = TimeStep(t_n=1, dt=0.5)
    @test step isa TimeStep{Float64}
    @test step === TimeStep(1.0, 0.5)
    @test Hamersley.start_time(step) == 1.0
    @test Hamersley.step_length(step) == 0.5
    @test Hamersley.end_time(step) == 1.5

    # A step must move forward by a finite amount, from a finite time.
    @test_throws ArgumentError TimeStep(t_n=0.0, dt=0.0)
    @test_throws ArgumentError TimeStep(t_n=0.0, dt=-0.1)
    @test_throws ArgumentError TimeStep(t_n=0.0, dt=Inf)
    @test_throws ArgumentError TimeStep(t_n=NaN, dt=0.1)
    @test_throws ArgumentError TimeStep(t_n=0.0, dt=NaN)
end


@testset "Rates, predictors and history" begin
    step = TimeStep(t_n=0.0, dt=0.5)
    newmark = Newmark(beta = 1/4, gamma = 1/2)

    # Backward Euler: the difference quotient, with its factor.
    @test Hamersley.rate(BackwardEuler(), 1, 3.0, [1.0], step) == (4.0, 2.0)
    @test_throws ArgumentError Hamersley.rate(BackwardEuler(), 2, 3.0, [1.0], step)
    @test Hamersley.rate(QuasiStatic(), 2, [1.0, 2.0], [[0.0, 0.0]], step) ==
        ([0.0, 0.0], 0.0)

    # Average-acceleration Newmark is exact for a constant acceleration: u = t²/2.
    levels = [[0.0], [0.0], [1.0]]
    x = [step.Δt^2 / 2]
    acceleration, factor = Hamersley.rate(newmark, 2, x, levels, step)
    @test acceleration ≈ [1.0]
    @test factor ≈ 1 / (newmark.β * step.Δt^2)
    @test first(Hamersley.rate(newmark, 1, x, levels, step)) ≈ [step.Δt]

    # The predictor keeps the acceleration of the start of the step, which here is exact.
    guess = zeros(1)
    Hamersley.predictor!(guess, newmark, levels, step)
    @test guess ≈ x
    Hamersley.predictor!(guess, BackwardEuler(), [[0.25]], step)
    @test guess == [0.25]

    # Updating the history computes every rate from the old history first.
    Hamersley.update_history!(newmark, levels, x, step)
    @test levels ≈ [[step.Δt^2 / 2], [step.Δt], [1.0]]
    euler = [[1.0], [0.0]]
    Hamersley.update_history!(BackwardEuler(), euler, [2.0], step)
    @test euler == [[2.0], [2.0]]
    quasi_static = [[1.0]]
    Hamersley.update_history!(QuasiStatic(), quasi_static, [5.0], step)
    @test quasi_static == [[5.0]]
end
