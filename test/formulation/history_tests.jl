#=
YYYY
Tests of previous values (`Previous`) and of the history that a step must keep from the
start of the step, read off the graph by `history_requirements`.
=#


"""
    field_orders(requirements)

XXXX Return a dictionary from each field to the orders its history keeps.
"""
field_orders(requirements) =
    Dict(entry.field => entry.orders for entry in requirements.fields)


"""
    point_orders(requirements)

XXXX Return a vector of `(vertex, orders)` pairs for the history kept at quadrature points.
"""
point_orders(requirements) = [(entry.vertex, entry.orders) for entry in requirements.points]


"""
    thermal_expansion(values)

XXXX A strain affine in the strain and the temperature, ``ε - α T I`` with ``α =
10^{-5}``, as a
kinematic quantity of both fields.
"""
thermal_expansion(values) = values.ε - 1.0e-5 * values.T * one(values.ε)

const EXPANSION = KinematicMap(
    KinematicRelation(
        thermal_expansion;
        inputs=(ε=InfinitesimalStrainTensor(), T=Temperature()),
        quantity=InfinitesimalStrainTensor(),
        linearity=:affine,
    ),
    (ε=InfinitesimalStrain(:u), T=Value(:T)),
)


@testset "History" begin
    ε = InfinitesimalStrain(:u)
    backward_euler = (u=BackwardEuler(), T=BackwardEuler())
    newmark = Newmark(beta=1/4, gamma=1/2)
    mixed = (u=newmark, T=BackwardEuler())
    fields = (Field(:u, VectorField(), Lagrange, 1; represents=Displacement()),)

    @testset "Previous values" begin
        # A previous value carries its vertex's tag but depends on no field of the iterate.
        @test Hamersley.quantity(Previous(ε), fields) === InfinitesimalStrainTensor()
        @test isempty(Hamersley.vertex_fields(Previous(ε), SmallStrain()))
        @test Hamersley.is_affine(
            Previous(GreenLagrangeStrain(:u)), FiniteStrain(motion=:u),
        )
        @test Hamersley.subvertices(Previous(ε)) == (ε,)

        # Older values belong to the integrator.
        @test_throws ArgumentError Previous(Previous(ε))

        # Labels nest through rates.
        @test Hamersley.vertex_label(Previous(Rate(Value(:T)))) ==
            "Previous(Rate(Value(:T); order = 1))"
        @test Hamersley.vertex_label(Rate(Previous(Value(:T)))) ==
            "Rate(Previous(Value(:T)); order = 1)"

        # A law output stops depending on the fields that only reach it through Previous.
        problem = thermoviscous_problem((T_n=Previous(Value(:T)),))
        σ = Hamersley.term_flux(only(Hamersley.equation_terms(first(problem.equations))))
        @test Hamersley.vertex_fields(σ, SmallStrain()) == [:u]
        @test passed(verification(problem))
    end

    @testset "Verification of previous values" begin
        # A previous value of something that depends on no field is reported.
        lagged = Previous(StateOf(:law, :κ; quantity=InfinitesimalStrainTensor()))
        messages = Hamersley.verification_time_integration(
            thermoviscous_problem((κ_n=lagged,)),
        )
        @test any(
            message ->
                occursin("Previous(", message) &&
                    occursin("depends on no field; Previous only applies", message),
            messages,
        )

        # A rate of a previous value depends on no field either.
        rate_of_previous = Hamersley.verification_time_integration(
            thermoviscous_problem(
                (r=Rate(Previous(Value(:T))),);
                time_integration=backward_euler,
            ),
        )
        @test occursin(
            "Rate(Previous(Value(:T)); order = 1) depends on no field",
            only(rate_of_previous),
        )

        # The test side cannot be a previous value.
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
        elasticity = ConstitutiveClosure(
            IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0),
            (ε=ε,),
        )
        varied_previous = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(Variation(Previous(ε)), output(elasticity, :σ), ReferenceVolume()),
                ),
            ),
            kinematics=SmallStrain(),
        )
        @test any(
            message -> occursin("varies a previous value", message),
            Hamersley.issue_messages(verification(varied_previous)),
        )
    end

    @testset "Field histories" begin
        # Every field keeps its value; integrators add the levels they need.
        @test field_orders(Hamersley.history_requirements(thermoviscous_problem((;)))) ==
            Dict(:u => [0], :T => [0])
        @test field_orders(
            Hamersley.history_requirements(
                thermoviscous_problem((;); time_integration=mixed),
            ),
        ) == Dict(:u => [0, 1, 2], :T => [0])
        @test field_orders(
            Hamersley.history_requirements(
                thermoviscous_problem((;); time_integration=(u=QuasiStatic(),)),
            ),
        ) == Dict(:u => [0], :T => [0])

        # Rates and values of affine kinematic quantities come from their fields.
        affine_rates = Hamersley.history_requirements(
            thermoviscous_problem(
                (ε_dot=Rate(ε), T_dot=Rate(Value(:T)), ε_n=Previous(ε));
                time_integration=backward_euler,
            ),
        )
        @test field_orders(affine_rates) == Dict(:u => [0], :T => [0])
        @test isempty(affine_rates.points)

        # A rate at the start of the step adds that order to the field's history...
        previous_rate = Hamersley.history_requirements(
            thermoviscous_problem(
                (ε_dot=Rate(ε), ε_dot_n=Previous(Rate(ε)));
                time_integration=backward_euler,
            ),
        )
        @test field_orders(previous_rate)[:u] == [0, 1]
        @test isempty(previous_rate.points)

        # ... unless the rate vanishes.
        quasi_static = Hamersley.history_requirements(
            thermoviscous_problem(
                (T_dot_n=Previous(Rate(Value(:T))),);
                time_integration=(T=QuasiStatic(),),
            ),
        )
        @test field_orders(quasi_static)[:T] == [0]
        @test isempty(quasi_static.points)
    end

    @testset "Point histories" begin
        # The rate of a law output is integrated by itself, so its levels are stored.
        rate_of_output = Hamersley.history_requirements(
            thermoviscous_problem(
                (; θ_dot=Rate(THERMAL_STRAIN)); time_integration=backward_euler,
            ),
        )
        @test point_orders(rate_of_output) == [(THERMAL_STRAIN, [0])]
        @test field_orders(rate_of_output) == Dict(:u => [0], :T => [0])

        # Its levels are those of the integrator that integrates it.
        named = Hamersley.history_requirements(
            thermoviscous_problem(
                (θ_dot=Rate(THERMAL_STRAIN; field=:u),);
                time_integration=mixed,
            ),
        )
        @test point_orders(named) == [(THERMAL_STRAIN, [0, 1, 2])]

        # Previous values and previous rates of the same vertex are merged.
        merged = Hamersley.history_requirements(
            thermoviscous_problem(
                (
                    θ_n=Previous(THERMAL_STRAIN),
                    θ_dot=Rate(THERMAL_STRAIN),
                    θ_dot_n=Previous(Rate(THERMAL_STRAIN)),
                );
                time_integration=backward_euler,
            ),
        )
        @test point_orders(merged) == [(THERMAL_STRAIN, [0, 1])]

        # A rate without a single integrator is left to the verification.
        ambiguous = Hamersley.history_requirements(
            thermoviscous_problem((θ_dot=Rate(THERMAL_STRAIN),); time_integration=mixed),
        )
        @test isempty(ambiguous.points)

        # An affine kinematic quantity whose fields have another integrator than the
        # rate's is integrated by itself: its value is rebuilt from the fields, but the
        # rates its integrator keeps are stored.
        expansion = Hamersley.history_requirements(
            thermoviscous_problem(
                (θ_dot=Rate(EXPANSION; field=:u),);
                time_integration=mixed,
            ),
        )
        @test point_orders(expansion) == [(EXPANSION, [1, 2])]
        @test isempty(
            Hamersley.history_requirements(
                thermoviscous_problem(
                    (; θ_dot=Rate(EXPANSION)); time_integration=backward_euler,
                ),
            ).points,
        )
    end

    @testset "Nonlinear kinematic quantities" begin
        # Under finite strains a Green–Lagrange strain is not affine: its value is rebuilt
        # from the displacement, but its integrated rates must be stored.
        E = GreenLagrangeStrain(:u)
        finite = FiniteStrain(motion=:u)
        first_order = Hamersley.history_requirements(
            thermoviscous_problem(
                (E_dot=Rate(E),);
                time_integration=(u=BackwardEuler(),),
                kinematics=finite,
            ),
        )
        @test isempty(first_order.points)
        second_order = Hamersley.history_requirements(
            thermoviscous_problem(
                (E_ddot=Rate(E; order=2),);
                time_integration=(u=newmark,),
                kinematics=finite,
            ),
        )
        @test point_orders(second_order) == [(E, [1, 2])]
        @test field_orders(second_order)[:u] == [0, 1, 2]
    end

    @testset "Report" begin
        text = explain(
            thermoviscous_problem(
                (; θ_dot=Rate(THERMAL_STRAIN; field=:u)); time_integration=mixed,
            ),
        )
        @test occursin("history at t_n:", text)
        @test occursin("u: orders 0, 1, 2", text)
        @test occursin("T: orders 0", text)
        @test occursin("at quadrature points: orders 0, 1, 2", text)
    end
end
