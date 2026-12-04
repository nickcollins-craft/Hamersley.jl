#=
YYYY
Tests of the degree-of-freedom handler and of the state of a step: its layout by
integration group, the read-only history, and the lifecycle of a step (begin, iterate,
commit, roll back).
=#


@testset "Step state" begin
    grid = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
    ncells = Ferrite.getncells(grid)
    nnodes = Ferrite.getnnodes(grid)

    @testset "Degrees of freedom" begin
        # A quadratic displacement and a linear temperature on 2 × 2 × 2 triangles.
        dofhandler = Hamersley.build_dofhandler(finite_strain_thermomechanics(), grid)
        @test Ferrite.ndofs(dofhandler) == 2 * 25 + 9
        @test length(Hamersley.field_dofs(dofhandler, :u)) == 50
        @test length(Hamersley.field_dofs(dofhandler, :T)) == 9
        @test isempty(
            intersect(
                Hamersley.field_dofs(dofhandler, :u),
                Hamersley.field_dofs(dofhandler, :T),
            ),
        )
    end

    @testset "Layout" begin
        # Elastoplasticity with inertia whose density reads the plastic state: one group
        # of three points per cell, and the plastic law's state at each of them.
        state = Hamersley.StepState(inertial_plasticity(), grid)
        @test length(state.groups) == 1
        points = only(state.points)
        @test points.entities == collect(1:ncells)
        @test points.points == 3
        @test Hamersley.point_slot(points, 2, 1) == 4
        @test length(state.bindings) == 1
        key = (1, 1)
        @test length(state.history.constitutive_law_states[key]) == 3 * ncells
        @test first(state.history.constitutive_law_states[key]).n == 0.3
        @test isempty(state.lagged.constitutive_law_states)

        # Newmark keeps the displacement, velocity and acceleration of every node.
        @test Hamersley.start_time(state) == 0.0
        @test length(state.iterate.solution) == 2 * nnodes
        for order in 0:2
            @test length(Hamersley.history_level(state, :u, order)) == 2 * nnodes
        end
        @test_throws ArgumentError Hamersley.history_level(state, :u, 3)
        @test_throws ArgumentError Hamersley.history_level(state, :T, 0)

        # The history cannot be written through its views.
        @test_throws ArgumentError Hamersley.history_level(state, :u, 0)[1] = 1.0
        @test_throws ArgumentError Hamersley.history_constitutive_law_state(state, key)[1] =
            (ε_p=zeros(6), n=0.5)

        # Data stored at points that a stateless problem does not have is not allocated.
        elastic = Hamersley.StepState(small_strain_elasticity(), grid)
        @test isempty(elastic.history.constitutive_law_states)

        # Facets are stored in the order of their cell and local index.
        facets = elastic.points[2].entities
        @test issorted(facets; by=facet -> facet.idx)

        # The history of derived quantities needs the compiled kernels.
        @test_throws NotYetImplemented Hamersley.StepState(
            thermoviscous_problem(
                (θ_dot=Rate(THERMAL_STRAIN),);
                time_integration=(u=BackwardEuler(), T=BackwardEuler()),
            ),
            grid,
        )
    end

    @testset "A step" begin
        state = Hamersley.StepState(inertial_plasticity(), grid; t_0=1.0)
        key = (1, 1)
        u, v, a = (only(state.history.fields).levels...,)
        u .= 1.0
        v .= 2.0
        step = TimeStep(t_n=1.0, dt=0.5)

        # A step must start where the state is.
        @test_throws ArgumentError Hamersley.begin_step!(state, TimeStep(t_n=0.0, dt=0.5))

        # The iterate starts from the predictor, and the laws from their states at t_n.
        Hamersley.begin_step!(state, step)
        @test all(state.iterate.solution .≈ 1.0 + 0.5 * 2.0)

        # Writing the iterate's law state leaves the history alone.
        Hamersley.iterate_constitutive_law_state(state, key)[1] = (ε_p=ones(6), n=0.25)
        @test first(Hamersley.history_constitutive_law_state(state, key)).n == 0.3

        # A failed step returns to t_n.
        Hamersley.rollback!(state)
        @test all(state.iterate.solution .== 1.0)
        @test first(Hamersley.iterate_constitutive_law_state(state, key)).n == 0.3

        # A converged step becomes the new history, with Newmark's rates.
        Hamersley.begin_step!(state, step)
        state.iterate.solution .= 2.0
        Hamersley.iterate_constitutive_law_state(state, key)[1] = (ε_p=ones(6), n=0.25)
        Hamersley.commit!(state, step)
        @test Hamersley.start_time(state) == 1.5
        newmark = Newmark(beta=1/4, gamma=1/2)
        expected_acceleration = (2.0 - 1.0 - 0.5 * 2.0) / (newmark.β * 0.5^2)
        @test all(Hamersley.history_level(state, :u, 0) .== 2.0)
        @test all(Hamersley.history_level(state, :u, 2) .≈ expected_acceleration)
        @test all(
            Hamersley.history_level(state, :u, 1) .≈
                2.0 + 0.5 * newmark.γ * expected_acceleration,
        )
        @test first(Hamersley.history_constitutive_law_state(state, key)).n == 0.25
        @test first(Hamersley.history_constitutive_law_state(state, key)).ε_p !==
            first(Hamersley.iterate_constitutive_law_state(state, key)).ε_p
    end

    @testset "Lagged state" begin
        # Integral nonlocal plasticity reads its own state as it stood when the iteration
        # began.
        state = Hamersley.StepState(nonlocal_plasticity(), grid)
        key = only(keys(state.lagged.constitutive_law_states))
        step = TimeStep(t_n=0.0, dt=1.0)
        Hamersley.begin_step!(state, step)

        # Within an iteration, the lagged snapshot does not follow the iterate...
        Hamersley.iterate_constitutive_law_state(state, key)[1] = (κ=0.1,)
        @test first(Hamersley.lagged_constitutive_law_state(state, key)).κ == 0.0

        # ... and the next iteration reads what the last one left.
        Hamersley.begin_iteration!(state)
        @test first(Hamersley.lagged_constitutive_law_state(state, key)).κ == 0.1
        @test_throws ArgumentError Hamersley.lagged_constitutive_law_state(state, key)[1] =
            (κ=0.2,)

        # Rolling back returns the snapshot to t_n as well.
        Hamersley.rollback!(state)
        @test first(Hamersley.lagged_constitutive_law_state(state, key)).κ == 0.0
    end
end
