#=
YYYY
Tests of the dataflow graph: vertex tags, field dependencies, transforms, and affinity.
=#


@testset "Expressions" begin
    u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
    p = Field(:p, ScalarField(), Lagrange, 1; represents=Pressure())
    fields = (u, p)
    small = SmallStrain()
    finite = FiniteStrain(motion=:u)

    @testset "Quantity tags" begin
        @test Hamersley.quantity(Value(:u), fields) === Displacement()
        @test Hamersley.quantity(Value(:p), fields) === Pressure()
        @test Hamersley.quantity(ReferenceGradient(:p), fields) ===
            MaterialGradient(Pressure())
        @test Hamersley.quantity(DeformationGradient(:u), fields) ===
            DeformationGradientTensor()
        @test Hamersley.quantity(Rate(Value(:p)), fields) === Hamersley.RateOf(Pressure())

        # A second rate is wrapped twice, so that its tag records its order.
        @test Hamersley.quantity(Rate(Value(:p); order=2), fields) ===
            Hamersley.RateOf(Hamersley.RateOf(Pressure()))

        # Along the motion a rate is the next tag of the motion, whichever field is the
        # unknown: ü of a displacement and v̇ of a velocity are both the acceleration.
        v = Field(:v, VectorField(), Lagrange, 1; represents=Velocity())
        @test Hamersley.quantity(Rate(Value(:u)), fields) === Velocity()
        @test Hamersley.quantity(Rate(Value(:u); order=2), fields) === Acceleration()
        @test Hamersley.quantity(Rate(Value(:v)), (v,)) === Acceleration()

        # A gradient keeps the tag of its field, so ∇u and ∇ω (both vectors) differ.
        ω = Field(:ω, VectorField(), Lagrange, 1; represents=MicroRotation())
        motion = (u, v, ω)
        @test Hamersley.quantity(ReferenceGradient(:u), motion) ===
            MaterialGradient(Displacement())
        @test Hamersley.quantity(ReferenceGradient(:ω), motion) ===
            MaterialGradient(MicroRotation())
        @test Hamersley.quantity(Divergence(:u), motion) ===
            MaterialDivergence(Displacement())
        @test Hamersley.quantity(SecondGradient(:u), motion) ===
            MaterialSecondGradient(Displacement())

        # The material operators commute with the rate along the motion: (∇u)˙ = ∇v,
        # Ḟ = ∇v and (Div u)˙ = Div v. Other rates stay wrapped.
        @test Hamersley.quantity(Rate(ReferenceGradient(:u)), motion) ===
            Hamersley.quantity(ReferenceGradient(:v), motion)
        @test Hamersley.quantity(Rate(DeformationGradient(:u)), motion) ===
            MaterialGradient(Velocity())
        @test Hamersley.quantity(Rate(Divergence(:u)), motion) ===
            MaterialDivergence(Velocity())
        @test Hamersley.quantity(Rate(ReferenceGradient(:ω)), motion) ===
            Hamersley.RateOf(MaterialGradient(MicroRotation()))
        @test Hamersley.quantity(Rate(ReferenceGradient(:p)), fields) ===
            Hamersley.RateOf(MaterialGradient(Pressure()))

        # The small strain of a velocity field is the strain rate, the same quantity as the
        # rate of the small strain of the displacement.
        ε_dot = Hamersley.RateOf(InfinitesimalStrainTensor())
        @test Hamersley.quantity(InfinitesimalStrain(:v), motion) === ε_dot
        @test Hamersley.quantity(Rate(InfinitesimalStrain(:u)), motion) === ε_dot

        # The other kinematic vertices, and every kinematic vertex of a field that is not
        # the motion, have no tag (the formulation verification reports them).
        @test Hamersley.quantity(DeformationGradient(:v), motion) === nothing
        @test Hamersley.quantity(VolumeRatio(:v), motion) === nothing
        @test Hamersley.quantity(InfinitesimalStrain(:ω), motion) === nothing
        @test Hamersley.quantity(InfinitesimalStrain(:p), fields) === nothing

        # Undeclared fields give no tag (the formulation verification reports them
        # separately).
        @test Hamersley.quantity(Value(:missing), fields) === nothing
    end

    @testset "Transforms" begin
        pushed = PushForward(ReferenceGradient(:p))
        @test Hamersley.quantity(pushed, fields) === SpatialGradient(Pressure())

        # Under finite strains a transform depends on the motion; under small strains not.
        @test Hamersley.vertex_fields(pushed, finite) == [:p, :u]
        @test Hamersley.vertex_fields(pushed, small) == [:p]
        @test !Hamersley.is_affine(pushed, finite)
        @test Hamersley.is_affine(pushed, small)
    end

    @testset "Kinematic affinity" begin
        @test Hamersley.is_affine(DeformationGradient(:u), finite)
        @test !Hamersley.is_affine(GreenLagrangeStrain(:u), finite)
        @test Hamersley.is_affine(GreenLagrangeStrain(:u), small)
        @test !Hamersley.is_affine(VolumeRatio(:u), finite)
    end

    @testset "Per-output dependencies" begin
        # The flux depends only on the gradient, so it never couples to the value.
        law = PlaceholderConstitutiveLaw(
            :transport;
            inputs=(g=MaterialGradient(Pressure()), J=JacobianDeterminant()),
            outputs=(Q=MaterialFlux(), m=ReferenceVolumeDensity(ScalarField())),
            dependencies=(Q=(:g,), m=(:J,)),
        )
        binding = ConstitutiveClosure(law, (g=ReferenceGradient(:p), J=VolumeRatio(:u)))
        @test Hamersley.vertex_fields(output(binding, :Q), finite) == [:p]
        @test Hamersley.vertex_fields(output(binding, :m), finite) == [:u]
    end

    @testset "Rates" begin
        @test_throws ArgumentError Rate(Value(:p); order=3)
        @test Rate(Value(:p); order=2).order == 2
    end

    @testset "Placeholders" begin
        @test_throws NotYetImplemented Hamersley.evaluate(Value(:u), nothing)
        @test_throws NotYetImplemented Hamersley.derivative(Value(:u), :u, nothing)
    end
end
