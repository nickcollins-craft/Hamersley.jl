#=
YYYY
Tests of integral-type nonlocal averages: kernels, the vertex and its verification,
neighbour lists and averaging, the cells that interact, the grid check, the pass structure
and the choice of tangent.
=#


"""
    nonlocal_damage(; kernel = BellKernel(0.5))

XXXX Nonlocal damage: the equivalent strain of a stateless law is averaged, and the averaged
value drives the damage of the stress law.
"""
function nonlocal_damage(; kernel=BellKernel(0.5))
    u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
    ε = InfinitesimalStrain(:u)
    equivalent = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :equivalent_strain;
            inputs=(ε=InfinitesimalStrainTensor(),),
            outputs=(e=EquivalentStrain(),),
        ),
        (ε=ε,),
    )
    ẽ = NonlocalAverage(output(equivalent, :e); kernel=kernel)
    damage = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :damage;
            inputs=(ε=InfinitesimalStrainTensor(), ẽ=EquivalentStrain()),
            outputs=(σ=CauchyStress(),),
            initial_state=(κ=0.0,),
        ),
        (ε=ε, ẽ=ẽ),
    )
    problem = Problem(;
        fields=(u,),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(Variation(ε), output(damage, :σ),
                    ReferenceVolume())
            ),
        ),
        boundary_conditions=(EssentialBC(:u; on=:left, value=(0.0, 0.0)),),
        kinematics=SmallStrain(),
        reduction=PlaneStrain(),
    )
    return problem
end


@testset "Nonlocal averages" begin
    @testset "Kernels" begin
        bell = BellKernel(2.0)
        @test Hamersley.interaction_radius(bell) == 2.0
        @test Hamersley.kernel_value(bell, 0.0) == 1.0
        @test Hamersley.kernel_value(bell, 1.0) ≈ 0.5625
        @test Hamersley.kernel_value(bell, 2.0) == 0.0
        gaussian = GaussianKernel(1.0)
        @test Hamersley.interaction_radius(gaussian) == 3.0
        @test Hamersley.kernel_value(gaussian, 3.5) == 0.0
        @test_throws ArgumentError BellKernel(0.0)
        @test_throws ArgumentError GaussianKernel(1.0; cutoff=-1.0)

        # The whole-space integrals agree with a quadrature of the kernels in 1D.
        Δ = 1.0e-4
        points = -4.0:Δ:4.0
        @test sum(Hamersley.kernel_value(bell, abs(x)) for x in points)*Δ ≈
            Hamersley.kernel_integral(bell, 1) rtol = 1.0e-6
        @test sum(Hamersley.kernel_value(gaussian, abs(x)) for x in points)*Δ ≈
            Hamersley.kernel_integral(gaussian, 1) rtol = 1.0e-2
        @test Hamersley.kernel_integral(bell, 2) ≈ π*4/3
    end

    @testset "The vertex and its verification" begin
        problem = nonlocal_damage()
        @test passed(verification(problem))
        averages = Hamersley.nonlocal_averages(problem)
        @test length(averages) == 1
        average = only(averages)
        @test Hamersley.quantity(average, problem.fields) == EquivalentStrain()
        @test Hamersley.vertex_fields(average, SmallStrain()) == [:u]
        @test !Hamersley.is_affine(average, SmallStrain())
        @test Hamersley.coupling_matrix(problem) == reshape([true], 1, 1)

        # A nonlocal problem is assembled in three passes, a local one in one.
        @test Hamersley.evaluation_passes(problem) == (
            Hamersley.AverageInputsPass(),
            Hamersley.AveragingPass(),
            Hamersley.AssemblyPass(),
        )
        @test Hamersley.evaluation_passes(small_strain_elasticity()) ==
            (Hamersley.AssemblyPass(),)

        # Averages may not be varied, nor nested.
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
        averaged_strain =
            NonlocalAverage(InfinitesimalStrain(:u); kernel=BellKernel(0.5))
        elasticity = ConstitutiveClosure(
            IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0),
            (ε=InfinitesimalStrain(:u),),
        )
        varied = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(Variation(averaged_strain),
                        output(elasticity, :σ), ReferenceVolume())
                ),
            ),
            kinematics=SmallStrain(),
        )
        @test has_issue(verification(varied), "varies a nonlocal average")
        nested = ConstitutiveClosure(
            IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0),
            (ε=NonlocalAverage(averaged_strain; kernel=BellKernel(0.5)),),
        )
        twice = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(Variation(InfinitesimalStrain(:u)),
                        output(nested, :σ), ReferenceVolume())
                ),
            ),
            kinematics=SmallStrain(),
        )
        @test has_issue(verification(twice), "nested averages")

        # An average of an affine input is affine: Eringen's integral elasticity is linear.
        eringen = ConstitutiveClosure(
            IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0),
            (ε=averaged_strain,),
        )
        integral_elasticity = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(Variation(InfinitesimalStrain(:u)),
                        output(eringen, :σ), ReferenceVolume())
                ),
            ),
            kinematics=SmallStrain(),
        )
        @test passed(verification(integral_elasticity))
        @test Hamersley.is_affine(integral_elasticity)
    end

    @testset "Neighbour lists and averaging" begin
        Vec = Hamersley.Vec
        points = [Vec{1}((x,)) for x in 0.05:0.1:0.95]
        volumes = fill(0.1, length(points))
        kernel = BellKernel(0.25)

        # Renormalised weights preserve constants everywhere, the boundary included.
        renormalised = Hamersley.neighbour_list(points, volumes, kernel, Renormalised())
        averaged = zeros(length(points))
        Hamersley.average!(averaged, renormalised, ones(length(points)))
        @test all(averaged .≈ 1.0)
        row(i) = renormalised.neighbours[Hamersley.neighbour_range(renormalised, i)]
        @test all(i -> i in row(i), 1:10)
        @test sort(row(5)) == [3, 4, 5, 6, 7]

        # Truncated weights lose the part of the neighbourhood outside the body.
        truncated = Hamersley.neighbour_list(points, volumes, kernel, Truncated())
        Hamersley.average!(averaged, truncated, ones(length(points)))
        @test averaged[1] < averaged[5]
        @test averaged[5] ≈ 1.0 rtol = 0.1

        # A linear field is reproduced away from the boundary, and tensors can be averaged.
        Hamersley.average!(averaged, renormalised, [X[1] for X in points])
        @test averaged[5] ≈ points[5][1]
        tensors = [Vec{2}((X[1], 2.0)) for X in points]
        averaged_tensors = similar(tensors)
        Hamersley.average!(averaged_tensors, renormalised, tensors)
        @test averaged_tensors[5] ≈ Vec{2}((points[5][1], 2.0))

        # Points two apart in different cells interact; points beyond the radius do not.
        cell_of_point = [div(i - 1, 2) + 1 for i in 1:10]
        pairs = Hamersley.interacting_cells(renormalised, cell_of_point)
        @test (1, 2) in pairs && (2, 1) in pairs
        @test !((1, 5) in pairs)
        @test_throws ArgumentError Hamersley.neighbour_list(points, volumes[1:3], kernel,
            Renormalised())
    end

    @testset "Grid check and tangent" begin
        grid = Ferrite.generate_grid(Ferrite.Quadrilateral, (4, 4))
        @test Hamersley.largest_cell_diameter(grid) ≈ sqrt(2)*0.5
        wide = nonlocal_damage(; kernel=BellKernel(2.0))
        @test isempty(Hamersley.grid_issues(grid, wide))
        @test any(contains("not beyond the largest cell"),
            Hamersley.grid_issues(grid, nonlocal_damage(; kernel=BellKernel(0.5))))

        newton = NewtonStrategy(;
            relative_tolerance=1e-8,
            absolute_tolerance=1e-10,
            maximum_iterations=10,
        )
        @test newton.nonlocal_tangent isa NonlocalTangent
        cheap = NewtonStrategy(;
            relative_tolerance=1e-8,
            absolute_tolerance=1e-10,
            maximum_iterations=10,
            nonlocal_tangent=LocalTangent(),
        )
        @test cheap.nonlocal_tangent isa LocalTangent
    end
end


@testset "Lagged state" begin
    # A law averaging its own lagged state is checked like any other vertex.
    problem = nonlocal_plasticity()
    @test passed(verification(problem))
    @test Hamersley.has_lagged_state(problem)
    @test !Hamersley.has_lagged_state(nonlocal_damage())
    @test !Hamersley.is_affine(problem)
    @test Hamersley.default_strategy(problem) isa NewtonStrategy
    @test length(Hamersley.evaluation_passes(problem)) == 3
    @test Hamersley.constitutive_law_state(
        PlaceholderConstitutiveLaw(:none; inputs=(;), outputs=(;))
    ) ==
        (;)

    # Each way of naming the state wrongly is reported.
    @test has_issue(
        verification(
            nonlocal_plasticity(;
                state=StateOf(:elsewhere, :κ; quantity=EquivalentStrain()),
            )
        ),
        "names a binding that the problem does not use",
    )
    @test has_issue(
        verification(
            nonlocal_plasticity(;
                state=StateOf(:plasticity, :α; quantity=EquivalentStrain()),
            )
        ),
        "please choose from: κ",
    )
    @test has_issue(
        verification(
            nonlocal_plasticity(;
                state=StateOf(:plasticity, :κ; quantity=InfinitesimalStrainTensor()),
            )
        ),
        "but law plasticity declares EquivalentStrain()",
    )
    @test has_issue(
        verification(nonlocal_plasticity(; initial_state=nothing)),
        "which carries no state",
    )
    @test has_issue(
        verification(nonlocal_plasticity(; averaged=false)),
        "is not beneath a nonlocal average",
    )

    # Two regions of the same plastic law (with different initial hardening) are told
    # apart by their bindings' names: left under the law's name, a lagged state cannot say
    # which it reads.
    function two_region_plasticity(; names=nothing)
        ε = InfinitesimalStrain(:u)
        region_term(region, name) = begin
            law = PlaceholderConstitutiveLaw(
                :plasticity;
                inputs=(ε=InfinitesimalStrainTensor(), κ̃=EquivalentStrain()),
                outputs=(σ=CauchyStress(),),
                initial_state=(κ=region === :clay ? 0.0 : 0.1,),
                state_quantities=(κ=EquivalentStrain(),),
            )
            state =
                StateOf(something(name, :plasticity), :κ; quantity=EquivalentStrain())
            averaged = NonlocalAverage(state; kernel=BellKernel(0.5))
            binding =
                name === nothing ?
                ConstitutiveClosure(law, (ε=ε, κ̃=averaged)) :
                ConstitutiveClosure(law, (ε=ε, κ̃=averaged); name=name)
            Term(Variation(ε), output(binding, :σ), ReferenceVolume(); on=region)
        end
        clay, sand = names === nothing ? (nothing, nothing) : names
        return Problem(;
            fields=(Field(:u, VectorField(), Lagrange, 1; represents=Displacement()),),
            equations=(
                Equation(:momentum, :u, region_term(:clay, clay), region_term(:sand, sand)),
            ),
            boundary_conditions=(EssentialBC(:u; on=:left, value=(0.0, 0.0)),),
            kinematics=SmallStrain(),
        )
    end
    @test has_issue(
        verification(two_region_plasticity()),
        "several bindings are called plasticity; give them distinct names",
    )
    named = two_region_plasticity(; names=(:clay, :sand))
    @test isempty(Hamersley.verification_lagged_state(named))

    # The lag converges with its own tolerance, by default the relative one.
    newton = NewtonStrategy(;
        relative_tolerance=1e-8,
        absolute_tolerance=1e-10,
        maximum_iterations=10,
    )
    @test newton.lag_tolerance == 1e-8
    lagged = NewtonStrategy(;
        relative_tolerance=1e-8,
        absolute_tolerance=1e-10,
        maximum_iterations=10,
        lag_tolerance=1e-6,
    )
    @test lagged.lag_tolerance == 1e-6
end


@testset "Implicit-gradient plasticity" begin
    # The nonlocal plastic strain as a field: the return mapping reads it from the current
    # iterate and sources its Helmholtz equation, so no lag is needed.
    u = Field(:u, VectorField(), Lagrange, 2; represents=Displacement())
    κ̃ = Field(:κ̃, ScalarField(), Lagrange, 1; represents=FieldValue(ScalarField()))
    ε = InfinitesimalStrain(:u)
    plasticity = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :gradient_plasticity;
            inputs=(ε=InfinitesimalStrainTensor(), κ̃=FieldValue(ScalarField())),
            outputs=(σ=CauchyStress(), κ=ReferenceVolumeDensity(ScalarField())),
            initial_state=(κ=0.0,),
        ),
        (ε=ε, κ̃=Value(:κ̃)),
    )
    diffusion = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :internal_length;
            inputs=(g=MaterialGradient{ScalarField},),
            outputs=(q=MaterialFlux(),),
            affine=true,
        ),
        (g=ReferenceGradient(:κ̃),),
    )
    problem = Problem(;
        fields=(u, κ̃),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(Variation(ε), output(plasticity, :σ),
                    ReferenceVolume())
            ),
            Equation(
                :nonlocal,
                :κ̃,
                Term(Variation(Value(:κ̃)), Value(:κ̃), ReferenceVolume()),
                Term(Variation(ReferenceGradient(:κ̃)), output(diffusion, :q),
                    ReferenceVolume()),
                Term(Variation(Value(:κ̃)), output(plasticity, :κ), ReferenceVolume()),
            ),
        ),
        boundary_conditions=(EssentialBC(:u; on=:left, value=(0.0, 0.0)),),
        kinematics=SmallStrain(),
        strict_boundaries=true,
    )
    @test passed(verification(problem))
    @test !Hamersley.has_lagged_state(problem)
    @test Hamersley.evaluation_passes(problem) == (Hamersley.AssemblyPass(),)
    @test Hamersley.coupling_matrix(problem) == [true true; true true]
    @test occursin("left: κ̃ ValueTrace() — DefaultedToZero", explain(problem))
end
