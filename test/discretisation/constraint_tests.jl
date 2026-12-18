#=
YYYY
Tests of the constraint handler: the essential conditions of every phase resolved against
the mesh (regions, component selections, values written for the components they were
given), the handlers shared by phases that inherit their conditions unchanged, the hash of
the constrained set, the values written into the iterate at the start of a step, and the
grid checks that keep a region from naming nothing.
=#


"""
    constrained_elasticity(; boundary_conditions = (), schedule = nothing,
                           reduction = PlaneStrain(), sign_convention = TensionPositive(),
                           order = 1, time_integration = (;))

XXXX Small-strain linear elasticity on elements of order `order`, with the essential (and
any other) conditions `boundary_conditions`, or the phases of `schedule`, and the
integrators `time_integration`.
"""
function constrained_elasticity(;
    boundary_conditions=(),
    schedule=nothing,
    reduction=PlaneStrain(),
    sign_convention=TensionPositive(),
    order=1,
    time_integration=(;),
)
    elasticity = ConstitutiveClosure(
        IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0),
        (ε=InfinitesimalStrain(:u),),
    )
    return elastic_problem(;
        flux=output(elasticity, :σ),
        test=InfinitesimalStrain(:u),
        boundary_conditions=boundary_conditions,
        schedule=schedule,
        reduction=reduction,
        sign_convention=sign_convention,
        order=order,
        time_integration=time_integration,
    )
end


"""
    phase_one_constraints(problem, grid)

XXXX Build the degree-of-freedom handler and the constraints of `problem` on `grid`, after
checking the grid, and return the handler with the constraints of the first phase.
"""
function phase_one_constraints(problem, grid)
    Hamersley.validate_grid(grid, problem)
    dofhandler = Hamersley.build_dofhandler(problem, grid)
    constraints = Hamersley.build_constraints(problem, dofhandler)
    return dofhandler, Hamersley.phase_constraints(constraints, 1)
end


"""
    rotated_grid(θ)

XXXX A 2 × 2 grid of quadrilaterals over [-1, 1]², turned by `θ` about the origin, so that
its facet sets are oblique; the outward normal of `:left` is ``-(\\cos θ, \\sin θ)``.
"""
function rotated_grid(θ)
    grid = Ferrite.generate_grid(Ferrite.Quadrilateral, (2, 2))
    c, s = cos(θ), sin(θ)
    Ferrite.transform_coordinates!(grid, X -> Ferrite.Vec{2}((c * X[1] - s * X[2], s * X[1] + c * X[2])))
    return grid
end


"""
    set_frames(problem, dofhandler, set; field = :u)

XXXX Return the nodes of the facet set `set` that carry `field`, with their normals (see
`facet_node_frames`).
"""
function set_frames(problem, dofhandler, set; field=:u)
    grid = Ferrite.get_grid(dofhandler)
    reduction = Hamersley.dimensional_reduction(problem)
    axes = Hamersley.field_axes(Hamersley.field_by_name(problem, field), reduction)
    entities = Hamersley.region_entities(grid, FacetSet(set))
    return Hamersley.facet_node_frames(dofhandler, field, entities, reduction, axes)
end


"""
    set_values(problem, dofhandler, constraints, set; t = 0.0)

XXXX Apply `constraints` at the time `t` to a solution of `dofhandler` whose free entries
all differ, and return the value of `:u` at every node of the facet set `set`, with the
node's normal, as pairs.
"""
function set_values(problem, dofhandler, constraints, set; t=0.0)
    solution = collect(range(-1.0, 1.0; length=Ferrite.ndofs(dofhandler)))
    Hamersley.apply_essential_values!(solution, constraints, t)
    return [
        (solution[frame.dofs], frame.n) for frame in set_frames(problem, dofhandler, set)
    ]
end


"""
    run_steps!(state, boundary, constraints, times)

XXXX Take a step between each pair of successive `times`, with the essential values of
`constraints` resolved from `boundary` and the history of `state`, and commit it with the
predicted (constrained) iterate: no solve is needed to test the constraints.
"""
function run_steps!(state, boundary, constraints, times)
    for (t_n, t_next) in zip(times[1:(end - 1)], times[2:end])
        step = TimeStep(t_n=t_n, dt=t_next - t_n)
        Hamersley.begin_step!(state, step, constraints, boundary)
        Hamersley.commit!(state, step)
        Hamersley.commit_boundary!(boundary)
    end
    return state
end


"""
    started(problem, grid)

XXXX Build the constraints of `problem` on `grid`, a step state and a boundary state that
has entered the first phase, and return them with the degree-of-freedom handler.
"""
function started(problem, grid)
    Hamersley.validate_grid(grid, problem)
    dofhandler = Hamersley.build_dofhandler(problem, grid)
    constraints = Hamersley.build_constraints(problem, dofhandler)
    state = Hamersley.StepState(problem, grid; dofhandler=dofhandler)
    boundary = Hamersley.BoundaryState()
    Hamersley.enter_phase!(boundary, constraints, 1, state)
    Hamersley.commit_boundary!(boundary)
    return dofhandler, constraints, state, boundary
end


@testset "Constraint handler" begin
    # A 2 × 2 grid over [-1, 1]², whose left facet set holds the three nodes at X₁ = -1.
    grid = Ferrite.generate_grid(Ferrite.Quadrilateral, (2, 2))

    @testset "Facet sets, components and values" begin
        # Each component is constrained by its own condition, so that the degrees of
        # freedom of each condition are those of one component.
        problem = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=1, value=(X, t) -> (X[2] + 1.0)*t),
                EssentialBC(:u; on=:left, components=2, value=(X, t) -> 2.0*t),
            ),
        )
        dofhandler, constraints = phase_one_constraints(problem, grid)
        first_condition, second_condition = constraints.conditions
        @test first_condition.components == [1]
        @test second_condition.components == [2]
        @test length(first_condition.dofs) == 3
        @test isempty(intersect(first_condition.dofs, second_condition.dofs))

        # At t = 0.5 the first component takes (X₂ + 1)/2 at X₂ = -1, 0, 1, and the second
        # 1 everywhere; nothing off the left edge is touched.
        solution = zeros(Ferrite.ndofs(dofhandler))
        Hamersley.apply_essential_values!(solution, constraints, 0.5)
        @test sort(solution[first_condition.dofs]) ≈ [0.0, 0.5, 1.0]
        @test all(≈(1.0), solution[second_condition.dofs])
        @test count(!iszero, solution) == 5

        # A table is interpolated linearly in time, and held beyond its last row.
        tabulated = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(
                    :u;
                    on=:left,
                    value=Tabulated([0.0, 1.0], [(0.0, 0.0), (2.0, -4.0)]),
                ),
            ),
        )
        dofhandler, constraints = phase_one_constraints(tabulated, grid)
        solution = zeros(Ferrite.ndofs(dofhandler))
        Hamersley.apply_essential_values!(solution, constraints, 0.25)
        dofs = only(constraints.conditions).dofs
        @test sort(solution[dofs]) ≈ [-1.0, -1.0, -1.0, 0.5, 0.5, 0.5]
        Hamersley.apply_essential_values!(solution, constraints, 3.0)
        @test sort(solution[dofs]) ≈ [-4.0, -4.0, -4.0, 2.0, 2.0, 2.0]

        # A value of the wrong length is reported when the constraints are built, since
        # closing a handler evaluates every value once, at t = 0.
        wrong = constrained_elasticity(;
            boundary_conditions=(EssentialBC(:u; on=:left, value=(X, t) -> (1.0, 2.0, 3.0)),),
        )
        @test_throws ArgumentError phase_one_constraints(wrong, grid)
    end

    @testset "Vertex sets" begin
        # Pinning one corner constrains its two components alone.
        pinned_grid = Ferrite.generate_grid(Ferrite.Quadrilateral, (2, 2))
        Ferrite.addvertexset!(pinned_grid, "corner", X -> X ≈ Ferrite.Vec(-1.0, -1.0))
        problem = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=VertexSet(:corner), value=(0.25, -0.5)),
            ),
        )
        dofhandler, constraints = phase_one_constraints(problem, pinned_grid)
        dofs = only(constraints.conditions).dofs
        @test length(dofs) == 2
        solution = zeros(Ferrite.ndofs(dofhandler))
        Hamersley.apply_essential_values!(solution, constraints, 0.0)
        @test sort(solution[dofs]) ≈ [-0.5, 0.25]
    end

    @testset "Edges where two facet sets meet" begin
        # On a 2 × 2 × 2 grid of quadratic hexahedra, the edge where left meets bottom
        # holds five nodes (three vertices and two mid-edge nodes).
        hex_grid = Ferrite.generate_grid(Ferrite.Hexahedron, (2, 2, 2))
        edge = EdgeSet(:left, :bottom)
        @test length(Hamersley.region_entities(hex_grid, edge)) > 0
        elasticity = ConstitutiveClosure(
            IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0),
            (ε=InfinitesimalStrain(:u),),
        )
        problem = elastic_problem(;
            flux=output(elasticity, :σ),
            test=InfinitesimalStrain(:u),
            boundary_conditions=(EssentialBC(:u; on=edge, components=3, value=0.0),),
            reduction=NoReduction(),
            order=2,
        )
        _, constraints = phase_one_constraints(problem, hex_grid)
        @test length(only(constraints.conditions).dofs) == 5

        # Two facet sets that never meet name no edge, which the grid check reports.
        apart = elastic_problem(;
            flux=output(elasticity, :σ),
            test=InfinitesimalStrain(:u),
            boundary_conditions=(
                EssentialBC(:u; on=EdgeSet(:left, :right), components=3, value=0.0),
            ),
            reduction=NoReduction(),
        )
        issues = Hamersley.grid_issues(hex_grid, apart)
        @test any(contains("share no edge"), issues)
    end

    @testset "Phases" begin
        # The first phase clamps both components; the second replaces the first component
        # alone, so the second keeps its value as written (its second entry); the third
        # inherits the second unchanged; the fourth releases the first component.
        clamp = EssentialBC(:u; on=:left, value=(1.0, 2.0))
        schedule = Schedule(
            Phase(:clamped; conditions=(clamp,), until=AtTime(1.0)),
            Phase(
                :sliding;
                conditions=(EssentialBC(:u; on=:left, components=1, value=5.0),),
                until=AtTime(2.0),
            ),
            Phase(:unchanged; until=AtTime(3.0)),
            Phase(:released; conditions=(Release(:u; on=:left, components=1),)),
        )
        problem = constrained_elasticity(; schedule=schedule)
        Hamersley.validate_grid(grid, problem)
        dofhandler = Hamersley.build_dofhandler(problem, grid)
        constraints = Hamersley.build_constraints(problem, dofhandler)
        clamped, sliding, unchanged, released =
            (Hamersley.phase_constraints(constraints, k) for k in 1:4)

        # The narrowed condition applies its second component with the second entry.
        narrowed = first(sliding.conditions)
        @test narrowed.components == [2]
        solution = zeros(Ferrite.ndofs(dofhandler))
        Hamersley.apply_essential_values!(solution, sliding, 0.0)
        @test all(≈(2.0), solution[narrowed.dofs])
        @test all(≈(5.0), solution[last(sliding.conditions).dofs])

        # A phase that inherits its essential conditions unchanged shares the handler.
        @test unchanged === sliding
        @test !(clamped === sliding)

        # The constrained set is the same in the first three phases, whatever the values,
        # so a cached factorisation survives them; releasing a component changes it.
        @test Hamersley.constrained_dofs_hash(clamped) ==
            Hamersley.constrained_dofs_hash(sliding)
        @test Hamersley.constrained_dofs_hash(released) !=
            Hamersley.constrained_dofs_hash(sliding)
        @test length(released.handler.prescribed_dofs) == 3
    end

    @testset "Fields on part of the body" begin
        # The top facet set spans both halves, but the pressure exists on the porous half
        # alone, so only its three nodes there (X₁ = -1, -0.5, 0) are constrained.
        porous = porous_grid()
        problem = partly_porous_problem(;
            boundary_conditions=(EssentialBC(:p; on=:top, value=3.0),),
        )
        dofhandler, constraints = phase_one_constraints(problem, porous)
        dofs = only(constraints.conditions).dofs
        @test length(dofs) == 3
        @test issubset(dofs, Hamersley.field_dofs(dofhandler, :p))

        # A region that never reaches the field's domain would constrain nothing, which
        # the grid check reports before Ferrite would.
        outside = partly_porous_problem(;
            boundary_conditions=(EssentialBC(:p; on=:right, value=3.0),),
        )
        issues = Hamersley.grid_issues(porous, outside)
        @test any(contains("no facet, edge or vertex on the cell set porous"), issues)
    end

    @testset "The start of a step" begin
        # The predictor is overwritten on the constrained degrees of freedom by the values
        # at the end of the step, and left alone elsewhere.
        problem = constrained_elasticity(;
            boundary_conditions=(EssentialBC(:u; on=:left, value=(X, t) -> (t, -t)),),
        )
        dofhandler, constraints = phase_one_constraints(problem, grid)
        state = Hamersley.StepState(problem, grid; dofhandler=dofhandler)
        Hamersley.begin_step!(state, TimeStep(t_n=0.0, dt=0.25), constraints)
        solution = state.iterate.solution
        dofs = only(constraints.conditions).dofs
        @test sort(solution[dofs]) ≈ [-0.25, -0.25, -0.25, 0.25, 0.25, 0.25]
        @test count(!iszero, solution) == 6

        # The reaction of a condition is the residual at its degrees of freedom.
        residual = collect(1.0:Ferrite.ndofs(dofhandler))
        @test Hamersley.condition_reaction(residual, only(constraints.conditions)) ==
            Float64.(dofs)
    end

    @testset "Normal and tangential selections" begin
        # On a set aligned with an axis the selections are Cartesian: the left normal is
        # -e₁, so u · N = s v gives u₁ = -s v, and the tangential part is u₂.
        for (convention, s) in ((TensionPositive(), 1), (CompressionPositive(), -1))
            problem = constrained_elasticity(;
                boundary_conditions=(
                    EssentialBC(:u; on=:left, components=Normal(), value=0.3),
                ),
                sign_convention=convention,
            )
            dofhandler, constraints = phase_one_constraints(problem, grid)
            @test only(constraints.conditions).components == [1]
            @test all(
                ((u, _),) -> u[1] ≈ -s * 0.3,
                set_values(problem, dofhandler, constraints, :left),
            )
        end
        problem = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=Tangential(), value=(X, t) -> (9.0, t)),
            ),
        )
        dofhandler, constraints = phase_one_constraints(problem, grid)
        @test only(constraints.conditions).components == [2]
        @test all(
            ((u, _),) -> u[2] ≈ 0.5,
            set_values(problem, dofhandler, constraints, :left; t=0.5),
        )

        # On an oblique set each node gets affine constraints, which hold for whatever the
        # free components are, on elements of either order and under either convention,
        # and whose values may change in time.
        θ = π / 6
        oblique = rotated_grid(θ)
        N = -[cos(θ), sin(θ)]
        P = [1.0 0.0; 0.0 1.0] - N * N'
        for order in (1, 2), (convention, s) in ((TensionPositive(), 1), (CompressionPositive(), -1))
            normal = constrained_elasticity(;
                boundary_conditions=(
                    EssentialBC(:u; on=:left, components=Normal(), value=(X, t) -> 0.3 * t),
                ),
                sign_convention=convention,
                order=order,
            )
            dofhandler, constraints = phase_one_constraints(normal, oblique)
            values = set_values(normal, dofhandler, constraints, :left; t=2.0)
            @test length(values) == 2 * order + 1
            @test all(((u, n),) -> n ≈ N && sum(u .* N) ≈ s * 0.6, values)
            @test length(only(constraints.conditions).dofs) == length(values)
        end
        tangential = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=Tangential(), value=(0.2, -0.5)),
            ),
        )
        dofhandler, constraints = phase_one_constraints(tangential, oblique)
        @test only(constraints.conditions).components == [2]
        @test all(
            ((u, _),) -> isapprox(P * u, P * [0.2, -0.5]; atol=1.0e-12),
            set_values(tangential, dofhandler, constraints, :left),
        )

        # Its reaction is the residual of every component at its nodes.
        @test length(only(constraints.conditions).reaction_dofs) == 6

        # The affine constraints never make a prescribed degree of freedom dependent: at the
        # corner where a Cartesian condition fixes every component, the normal condition is
        # redundant, and must agree with it.
        corner = (cos(θ) * -1.0 + sin(θ) * 1.0, sin(θ) * -1.0 - cos(θ) * 1.0)
        bottom = (0.1, 0.2)
        consistent = sum(N .* bottom)
        cornered = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=Normal(), value=consistent),
                EssentialBC(:u; on=:bottom, value=bottom),
            ),
        )
        dofhandler, constraints = phase_one_constraints(cornered, oblique)
        values = set_values(cornered, dofhandler, constraints, :left)
        @test all(((u, _),) -> sum(u .* N) ≈ consistent, values)
        @test count(((u, _),) -> u ≈ collect(bottom), values) == 1
        @test length(first(constraints.conditions).dofs) == 2
        disagreeing = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=Normal(), value=0.3),
                EssentialBC(:u; on=:bottom, value=bottom),
            ),
        )
        @test_throws ArgumentError phase_one_constraints(disagreeing, oblique)

        # Two oblique conditions that meet at a node are solved together there: the
        # corner of the rotated square is held in both directions.
        meeting = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=Normal(), value=0.1),
                EssentialBC(:u; on=:bottom, components=Normal(), value=0.2),
            ),
        )
        dofhandler, constraints = phase_one_constraints(meeting, oblique)
        M = [cos(θ - π / 2), sin(θ - π / 2)]
        @test all(
            ((u, _),) -> sum(u .* N) ≈ 0.1,
            set_values(meeting, dofhandler, constraints, :left),
        )
        @test all(
            ((u, _),) -> sum(u .* M) ≈ 0.2,
            set_values(meeting, dofhandler, constraints, :bottom),
        )

        # In three dimensions a tangential selection makes two components dependent.
        c, s = cos(θ), sin(θ)
        block = Ferrite.generate_grid(Ferrite.Hexahedron, (1, 1, 1))
        Ferrite.transform_coordinates!(
            block,
            X -> Ferrite.Vec{3}((c * X[1] - s * X[2], s * X[1] + c * X[2], X[3])),
        )
        sliding = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=Tangential(), value=(0.2, -0.5, 0.7)),
            ),
            reduction=NoReduction(),
        )
        dofhandler, constraints = phase_one_constraints(sliding, block)
        @test only(constraints.conditions).components == [2, 3]
        N₃ = -[c, s, 0.0]
        P₃ = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0] - N₃ * N₃'
        @test all(
            ((u, _),) -> isapprox(P₃ * u, P₃ * [0.2, -0.5, 0.7]; atol=1.0e-12),
            set_values(sliding, dofhandler, constraints, :left),
        )

        # The affine coefficients belong to the constrained set, and so to its hash.
        aligned = constrained_elasticity(;
            boundary_conditions=(EssentialBC(:u; on=:left, components=Normal(), value=0.0),),
        )
        _, aligned_constraints = phase_one_constraints(aligned, grid)
        _, oblique_constraints = phase_one_constraints(aligned, oblique)
        @test aligned_constraints.handler.prescribed_dofs ==
            oblique_constraints.handler.prescribed_dofs
        @test Hamersley.constrained_dofs_hash(aligned_constraints) !=
            Hamersley.constrained_dofs_hash(oblique_constraints)

        # On a curved set each node has the normal averaged from the facets that meet there,
        # and the condition holds along it; the set is not reported.
        curved = Ferrite.generate_grid(Ferrite.Quadrilateral, (2, 4))
        Ferrite.transform_coordinates!(curved, X -> Ferrite.Vec{2}((X[1] + 0.3 * X[2]^2, X[2])))
        @test isempty(Hamersley.grid_issues(curved, aligned))
        dofhandler, constraints = phase_one_constraints(aligned, curved)
        values = set_values(aligned, dofhandler, constraints, :left)
        @test all(((u, n),) -> abs(sum(u .* n)) < 1.0e-12 && sum(abs2, n) ≈ 1.0, values)
        @test !all(((_, n),) -> n ≈ first(values)[2], values)

        # A set with a kink is reported: a normal averaged at a corner means nothing.
        wrapped = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:wrapped, components=Normal(), value=0.0),
            ),
        )
        kinked = Ferrite.generate_grid(Ferrite.Quadrilateral, (2, 2))
        Ferrite.addfacetset!(
            kinked,
            "wrapped",
            union(Ferrite.getfacetset(kinked, "left"), Ferrite.getfacetset(kinked, "bottom")),
        )
        @test any(contains("has a kink at X = (-1.0, -1.0)"), Hamersley.grid_issues(kinked, wrapped))
    end

    @testset "Values that read the solution" begin
        # A face pushed in the first phase is held where it got to in the second.
        schedule = Schedule(
            Phase(
                :push;
                conditions=(EssentialBC(:u; on=:left, value=(X, t) -> (t, 0.0)),),
                until=AtTime(1.0),
            ),
            Phase(:hold; conditions=(EssentialBC(:u; on=:left, value=Hold()),)),
        )
        held = constrained_elasticity(; schedule=schedule)
        @test isempty(Hamersley.verification(held).issues)
        dofhandler, constraints, state, boundary = started(held, grid)
        run_steps!(state, boundary, Hamersley.phase_constraints(constraints, 1), [0.0, 0.5, 1.0])
        Hamersley.enter_phase!(boundary, constraints, 2, state)
        Hamersley.commit_boundary!(boundary)
        @test Hamersley.current_phase(boundary) == 2
        holding = Hamersley.phase_constraints(constraints, 2)
        run_steps!(state, boundary, holding, [1.0, 1.5])
        dofs = only(holding.conditions).dofs
        @test sort(unique(state.iterate.solution[dofs])) == [0.0, 1.0]

        # Without the step's history, a held value cannot be resolved.
        @test_throws ArgumentError Hamersley.update_essential_values!(holding, 1.5)

        # A normal selection holds u · N at each node.
        θ = π / 6
        oblique = rotated_grid(θ)
        N = -[cos(θ), sin(θ)]
        sliding = Schedule(
            Phase(
                :push;
                conditions=(
                    EssentialBC(:u; on=:left, components=Normal(), value=(X, t) -> 0.2 * t),
                ),
                until=AtTime(1.0),
            ),
            Phase(:hold; conditions=(EssentialBC(:u; on=:left, components=Normal(), value=Hold()),)),
        )
        problem = constrained_elasticity(; schedule=sliding)
        dofhandler, constraints, state, boundary = started(problem, oblique)
        run_steps!(state, boundary, Hamersley.phase_constraints(constraints, 1), [0.0, 1.0])
        Hamersley.enter_phase!(boundary, constraints, 2, state)
        run_steps!(state, boundary, Hamersley.phase_constraints(constraints, 2), [1.0, 2.0])
        @test all(
            frame -> sum(state.iterate.solution[frame.dofs] .* N) ≈ 0.2,
            set_frames(problem, dofhandler, :left),
        )

        # A prescribed rate is integrated by the field's own integrator from its initial
        # value: exactly, for a constant velocity under backward Euler, and for a constant
        # acceleration under Newmark's average acceleration.
        velocity = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=1, value=PrescribedRate(2.0; initial=0.5)),
            ),
            time_integration=(u=BackwardEuler(),),
        )
        @test isempty(Hamersley.verification(velocity).issues)
        dofhandler, constraints, state, boundary = started(velocity, grid)
        driven = Hamersley.phase_constraints(constraints, 1)
        run_steps!(state, boundary, driven, [0.0, 0.25, 0.5, 1.0])
        @test all(≈(2.5), state.iterate.solution[only(driven.conditions).dofs])
        acceleration = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(
                    :u;
                    on=:left,
                    components=1,
                    value=PrescribedRate(1.0; order=2, initial=0.0, initial_rate=0.1),
                ),
            ),
            time_integration=(u=Newmark(beta=0.25, gamma=0.5),),
        )
        dofhandler, constraints, state, boundary = started(acceleration, grid)
        driven = Hamersley.phase_constraints(constraints, 1)
        run_steps!(state, boundary, driven, collect(0.0:0.1:1.0))
        @test all(≈(0.6), state.iterate.solution[only(driven.conditions).dofs])

        # On an oblique set the rate is that of u · N.
        normal_rate = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(
                    :u;
                    on=:left,
                    components=Normal(),
                    value=PrescribedRate(2.0; initial=0.5),
                ),
            ),
            time_integration=(u=BackwardEuler(),),
        )
        dofhandler, constraints, state, boundary = started(normal_rate, oblique)
        run_steps!(state, boundary, Hamersley.phase_constraints(constraints, 1), [0.0, 0.5, 1.0])
        @test all(
            frame -> sum(state.iterate.solution[frame.dofs] .* N) ≈ 2.5,
            set_frames(normal_rate, dofhandler, :left),
        )

        # The formulation refuses what cannot be resolved.
        issues(problem) = [issue.message for issue in Hamersley.verification(problem).issues]
        quasi_static = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=1, value=PrescribedRate(2.0; initial=0.5)),
            ),
        )
        @test any(contains("quasi-static"), issues(quasi_static))
        second_order = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(
                    :u;
                    on=:left,
                    components=1,
                    value=PrescribedRate(1.0; order=2, initial=0.0, initial_rate=0.0),
                ),
            ),
            time_integration=(u=BackwardEuler(),),
        )
        @test any(contains("does not define"), issues(second_order))
        first_hold = constrained_elasticity(;
            boundary_conditions=(EssentialBC(:u; on=:left, value=Hold()),),
        )
        @test any(contains("in the first phase"), issues(first_hold))
        @test_throws ArgumentError PrescribedRate(1.0; order=2, initial=0.0)
        @test_throws ArgumentError PrescribedRate(1.0; initial=0.0, initial_rate=0.0)
    end

    @testset "Periodic pairs" begin
        # A square paired left to right and bottom to top, under a macroscopic gradient
        # that grows in time, with a pinned corner: every pair differs by Ḡ ΔX, the corner
        # (which the pairing constrains) stays put through its master, on elements of
        # either order.
        square = Ferrite.generate_grid(Ferrite.Quadrilateral, (3, 3))
        Ferrite.addvertexset!(square, "corner", X -> X ≈ Ferrite.Vec(-1.0, -1.0))
        G = [0.1 0.02; 0.0 -0.05]
        offset = MacroGradient((X, t) -> t * G)
        for order in (1, 2)
            problem = constrained_elasticity(;
                boundary_conditions=(
                    PeriodicBC(:u; mirror=:left, image=:right, offset=offset),
                    PeriodicBC(:u; mirror=:bottom, image=:top, offset=offset),
                    EssentialBC(:u; on=VertexSet(:corner), value=(0.0, 0.0)),
                ),
                order=order,
            )
            @test isempty(Hamersley.verification(problem).issues)
            dofhandler, constraints = phase_one_constraints(problem, square)
            @test length(constraints.periodic) == 1
            solution = collect(range(-1.0, 1.0; length=Ferrite.ndofs(dofhandler)))
            Hamersley.apply_essential_values!(solution, constraints, 2.0)
            boundary = union(
                (Ferrite.getfacetset(square, name) for name in ("left", "right", "bottom", "top"))...,
            )
            nodes = Dict{Tuple{Float64,Float64},Vector{Float64}}()
            for (dof, (X, c)) in Hamersley.facet_dof_positions(dofhandler, :u, boundary)
                key = (round(X[1]; digits=10), round(X[2]; digits=10))
                get!(nodes, key, zeros(2))[c] = solution[dof]
            end
            @test all(
                (((x, y), u),) -> !(x ≈ -1.0) || nodes[(1.0, y)] - u ≈ 2.0 * G * [2.0, 0.0],
                nodes,
            )
            @test all(
                (((x, y), u),) -> !(y ≈ -1.0) || nodes[(x, 1.0)] - u ≈ 2.0 * G * [0.0, 2.0],
                nodes,
            )
            @test nodes[(-1.0, -1.0)] == [0.0, 0.0]

            # The pairs couple the two sides, so the pattern has entries for them.
            plain = Hamersley.allocate_pattern(problem, dofhandler, Hamersley.FullTangent())
            paired = Hamersley.allocate_pattern(
                problem,
                dofhandler,
                Hamersley.FullTangent();
                constraints=Hamersley.build_constraints(problem, dofhandler),
            )
            @test Hamersley.nnz(paired) > Hamersley.nnz(plain)
        end

        # Two pins that the pairing relates must agree with it.
        Ferrite.addvertexset!(square, "opposite", X -> X ≈ Ferrite.Vec(1.0, -1.0))
        overpinned = constrained_elasticity(;
            boundary_conditions=(
                PeriodicBC(:u; mirror=:left, image=:right),
                EssentialBC(:u; on=VertexSet(:corner), value=(0.0, 0.0)),
                EssentialBC(:u; on=VertexSet(:opposite), value=(0.1, 0.0)),
            ),
        )
        @test_throws ArgumentError phase_one_constraints(overpinned, square)

        # The formulation pairs Cartesian components only, claims both sets, and refuses
        # anything else on them; the grid check refuses sets that do not pair up.
        issues(problem) = [issue.message for issue in Hamersley.verification(problem).issues]
        @test any(
            contains("only Cartesian components"),
            issues(
                constrained_elasticity(;
                    boundary_conditions=(
                        PeriodicBC(:u; mirror=:left, image=:right, components=Normal()),
                    ),
                ),
            ),
        )
        @test any(
            contains("claimed by both a periodic condition and an essential condition"),
            issues(
                constrained_elasticity(;
                    boundary_conditions=(
                        PeriodicBC(:u; mirror=:left, image=:right),
                        EssentialBC(:u; on=:right, value=(0.0, 0.0)),
                    ),
                ),
            ),
        )
        paired_problem = constrained_elasticity(;
            boundary_conditions=(PeriodicBC(:u; mirror=:left, image=:right),),
        )
        statuses = Hamersley.boundary_status(paired_problem)
        @test all(status -> status.status isa Hamersley.PairedTrace, statuses)
        uneven = Ferrite.generate_grid(Ferrite.Quadrilateral, (2, 3))
        Ferrite.addfacetset!(uneven, "upper", X -> X[1] ≈ 1.0 && X[2] > 0.0)
        mismatched = constrained_elasticity(;
            boundary_conditions=(PeriodicBC(:u; mirror=:left, image=:upper),),
        )
        @test any(contains("cannot pair"), Hamersley.grid_issues(uneven, mismatched))
        @test_throws ArgumentError PeriodicBC(:u; mirror=:left, image=:right, offset=[1.0 0.0; 0.0 1.0])

        # A later phase may release a pair on either of its sets.
        schedule = Schedule(
            Phase(:paired; conditions=(PeriodicBC(:u; mirror=:left, image=:right),), until=AtTime(1.0)),
            Phase(:free; conditions=(Release(:u; on=:right),)),
        )
        released = constrained_elasticity(; schedule=schedule)
        @test isempty(Hamersley.verification(released).issues)
        Hamersley.validate_grid(square, released)
        dofhandler = Hamersley.build_dofhandler(released, square)
        constraints = Hamersley.build_constraints(released, dofhandler)
        @test !isempty(Hamersley.phase_constraints(constraints, 1).handler.prescribed_dofs)
        @test isempty(Hamersley.phase_constraints(constraints, 2).handler.prescribed_dofs)
    end

    @testset "Conflicting values" begin
        # Two clamped sets that meet at a corner may agree there, but not disagree.
        agreeing = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:left, components=1, value=0.0),
                EssentialBC(:u; on=:bottom, value=(X, t) -> (0.0, t)),
            ),
        )
        dofhandler, constraints = phase_one_constraints(agreeing, grid)
        @test Hamersley.update_essential_values!(constraints, 1.0) === constraints
        disagreeing = constrained_elasticity(;
            boundary_conditions=(
                EssentialBC(:u; on=:top, components=2, value=(X, t) -> -t),
                EssentialBC(:u; on=:left, components=2, value=0.0),
            ),
        )
        dofhandler, constraints = phase_one_constraints(disagreeing, grid)
        @test_throws ArgumentError Hamersley.update_essential_values!(constraints, 1.0)
        message = try
            Hamersley.update_essential_values!(constraints, 1.0)
        catch error
            sprint(showerror, error)
        end
        @test contains(message, "on top") && contains(message, "on left")
    end
end
