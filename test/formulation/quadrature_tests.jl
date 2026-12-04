#=
YYYY
Tests of quadrature per term: the choices a term or natural condition can make, the
translation of a degree into a Ferrite rule, the automatic degree read off the graph, the
verification that data stored at quadrature points lives at one set of points (rule 13),
and the report given by `explain`.
=#


"""
    exact_monomial_integral(shape, powers)

XXXX Return the exact integral of ``\\prod_i ξ_i^{a_i}`` over Ferrite's reference
`shape`: the
unit simplex for triangles and tetrahedra, ``[-1, 1]^d`` for quadrilaterals and
hexahedra.
"""
function exact_monomial_integral(shape, powers)
    if Hamersley.is_simplex_shape(shape)
        d = length(powers)
        return prod(factorial.(powers)) / factorial(sum(powers) + d)
    else
        return prod(a -> iseven(a) ? 2 / (a + 1) : 0.0, powers)
    end
end


"""
    rule_is_exact(shape, degree)

XXXX Return `true` when the Ferrite rule chosen for `degree` on `shape` integrates every
monomial of that degree exactly: of total degree at most `degree` on simplices, of degree
at most `degree` in each direction on hypercubes.
"""
function rule_is_exact(shape, degree)
    order = Hamersley.ferrite_quadrature_order(shape, degree)
    rule = Ferrite.QuadratureRule{shape}(order)
    points, weights = Ferrite.getpoints(rule), Ferrite.getweights(rule)
    d = Hamersley.reference_dimension(shape)
    for powers in Iterators.product(ntuple(_ -> 0:degree, d)...)
        if Hamersley.is_simplex_shape(shape) && sum(powers) > degree
            continue
        end
        numeric = sum(w * prod(ξ .^ powers) for (ξ, w) in zip(points, weights))
        if !isapprox(numeric, exact_monomial_integral(shape, collect(powers)); atol=1e-12)
            return false
        end
    end
    return true
end


"""
    UnknownVertex()

XXXX A vertex of a kind that has no automatic quadrature degree.
"""
struct UnknownVertex <: Hamersley.AbstractVertex end


@testset "Quadrature" begin
    triangle, quadrilateral = Ferrite.RefTriangle, Ferrite.RefQuadrilateral
    tetrahedron, hexahedron = Ferrite.RefTetrahedron, Ferrite.RefHexahedron
    elasticity = small_strain_elasticity()
    stiffness = only(Hamersley.equation_terms(first(elasticity.equations)))

    @testset "Choices" begin
        # Terms and natural conditions integrate automatically unless told otherwise.
        @test Hamersley.term_quadrature(stiffness) === AutomaticQuadrature()
        given = Term(Variation(Value(:u)), Value(:u), ReferenceVolume(); quadrature=2)
        @test Hamersley.term_quadrature(given) === QuadratureDegree(2)
        @test Hamersley.term_quadrature(
            Term(
                Variation(Value(:u)),
                Value(:u),
                ReferenceVolume();
                quadrature=QuadratureDegree(1),
            ),
        ) === QuadratureDegree(1)
        @test_throws ArgumentError QuadratureDegree(-1)
        @test_throws ArgumentError Term(
            Variation(Value(:u)),
            Value(:u),
            ReferenceVolume();
            quadrature=:full,
        )
        @test Hamersley.quadrature_label(AutomaticQuadrature()) == "automatic"
        @test Hamersley.quadrature_label(QuadratureDegree(3)) == "degree 3"

        # A natural condition passes its choice to its boundary term, and keeps it when an
        # inherited condition is restricted to fewer components.
        load = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            value=(1.0, 0.0),
            quadrature=3,
        )
        @test load.quadrature === QuadratureDegree(3)
        @test Hamersley.term_quadrature(Hamersley.condition_term(elasticity, load)) ===
            QuadratureDegree(3)
        restricted = Hamersley.with_components(load, Hamersley.component_selection(1))
        @test restricted.quadrature === QuadratureDegree(3)
    end

    @testset "Translation to Ferrite rules" begin
        # Ferrite's order is the degree on simplices (at least one point) but the number of
        # points per direction on hypercubes.
        @test Hamersley.ferrite_quadrature_order(triangle, 0) == 1
        @test Hamersley.ferrite_quadrature_order(triangle, 2) == 2
        @test Hamersley.ferrite_quadrature_order(quadrilateral, 2) == 2
        @test Hamersley.ferrite_quadrature_order(quadrilateral, 3) == 2
        @test Hamersley.ferrite_quadrature_order(quadrilateral, 4) == 3
        @test length(Ferrite.getweights(Ferrite.QuadratureRule{triangle}(1))) == 1
        @test length(Ferrite.getweights(Ferrite.QuadratureRule{triangle}(2))) == 3

        # Every degree maps to a rule that is exact for it, on every shape.
        for shape in Hamersley.QUADRATURE_SHAPES, degree in 0:5
            @test rule_is_exact(shape, degree)
        end

        # Facets of triangles and quadrilaterals are lines, whose order counts points.
        @test Hamersley.ferrite_quadrature_order(triangle, 2; facet=true) == 2
        @test Hamersley.ferrite_quadrature_order(triangle, 3; facet=true) == 2
        @test Hamersley.ferrite_quadrature_order(tetrahedron, 2; facet=true) == 2
        @test Hamersley.ferrite_quadrature_order(hexahedron, 2; facet=true) == 2
        @test Hamersley.ferrite_quadrature_order(hexahedron, 4; facet=true) == 3
    end

    @testset "Automatic degrees" begin
        # A linear stiffness is constant on a linear simplex, bilinear per direction on a
        # quadrilateral.
        @test Hamersley.automatic_degree(stiffness, elasticity, triangle) == 0
        @test Hamersley.automatic_degree(stiffness, elasticity, quadrilateral) == 2
        @test Hamersley.automatic_degree(stiffness, elasticity, tetrahedron) == 0
        @test Hamersley.automatic_degree(stiffness, elasticity, hexahedron) == 2

        # The mass of linear triangles needs three points and the stiffness one, when the
        # inertia reads no stored data.
        plasticity = inertial_plasticity(; stateful=false)
        stiffness_term, mass_term =
            Hamersley.equation_terms(first(plasticity.equations))
        @test Hamersley.automatic_degree(mass_term, plasticity, triangle) == 2
        @test Hamersley.term_rule(stiffness_term, plasticity, triangle) == (false, 1)
        @test Hamersley.term_rule(mass_term, plasticity, triangle) == (false, 2)
        points(term, shape) =
            length(Ferrite.getweights(Hamersley.quadrature_rule(term, plasticity, shape)))
        @test points(stiffness_term, triangle) == 1
        @test points(mass_term, triangle) == 3
        @test points(stiffness_term, quadrilateral) == 4
        @test points(mass_term, quadrilateral) == 4

        # When the inertia reads the plastic state, the stiffness is raised to the
        # inertia's three points, so that the state lives at one set of points.
        stateful = inertial_plasticity()
        stateful_stiffness, stateful_mass =
            Hamersley.equation_terms(first(stateful.equations))
        @test Hamersley.automatic_degree(stateful_stiffness, stateful, triangle) == 0
        @test Hamersley.term_degree(stateful_stiffness, stateful, triangle) == 2
        rule = Hamersley.quadrature_rule(stateful_stiffness, stateful, triangle)
        @test length(Ferrite.getweights(rule)) == 3
        @test Hamersley.term_degree(stateful_mass, stateful, triangle) == 2
        @test length(Hamersley.sharing_terms(stateful, stateful_stiffness)) == 2
        @test length(Hamersley.sharing_terms(plasticity, stiffness_term)) == 1

        # An explicit degree overrides the automatic one, in either direction.
        reduced = inertial_plasticity(; stiffness_quadrature=2)
        @test Hamersley.term_degree(
            first(Hamersley.equation_terms(first(reduced.equations))),
            reduced,
            triangle,
        ) == 2

        # A natural condition with a constant load integrates the test function alone; a
        # Robin value and a function of position add their own degree.
        constant_load = Hamersley.condition_term(
            elasticity,
            NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.0)),
        )
        @test Hamersley.automatic_degree(constant_load, elasticity, triangle) == 1
        @test Hamersley.term_rule(constant_load, elasticity, triangle) == (true, 1)
        @test Hamersley.quadrature_rule(constant_load, elasticity, triangle) isa
            Ferrite.FacetQuadratureRule{triangle}
        varying_load = Hamersley.condition_term(
            elasticity,
            NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(X, t) -> X),
        )
        @test Hamersley.automatic_degree(varying_load, elasticity, triangle) == 2
        support = Hamersley.condition_term(
            elasticity,
            NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=Robin(-1.0)),
        )
        @test Hamersley.automatic_degree(support, elasticity, triangle) == 2

        # Under finite strains, transforms and current measures add the degree of J.
        thermomechanics = finite_strain_thermomechanics()
        momentum, heat = [
            only(Hamersley.equation_terms(equation)) for
            equation in thermomechanics.equations
        ]
        @test Hamersley.automatic_degree(momentum, thermomechanics, triangle) == 2
        @test Hamersley.automatic_degree(heat, thermomechanics, triangle) == 4
        @test Hamersley.automatic_degree(heat, thermomechanics, tetrahedron) == 6
        follower = Hamersley.condition_term(
            thermomechanics,
            NaturalBC(:u; on=:right, quantity=SpatialPressure(), value=1.0),
        )
        @test Hamersley.measure_degree(
            Hamersley.term_measure(follower),
            thermomechanics,
            triangle,
        ) == 1
        @test Hamersley.measure_degree(
            Hamersley.term_measure(follower),
            thermomechanics,
            tetrahedron,
        ) == 2

        # A vertex of an unknown kind is an error, never a silent degree.
        @test_throws ArgumentError Hamersley.vertex_degree(
            UnknownVertex(),
            elasticity,
            triangle,
        )
    end

    @testset "Point data at one set of points (rule 13)" begin
        # Automatic terms that read the same state share their rule by themselves.
        @test isempty(Hamersley.verification_quadrature(inertial_plasticity()))

        # A deliberately reduced stiffness reading the state that the fully integrated
        # inertia also reads is reported, not overridden.
        messages = Hamersley.verification_quadrature(
            inertial_plasticity(; stiffness_quadrature=0),
        )
        @test length(messages) == 1
        @test occursin(
            "the state of constitutive law plastic is stored at quadrature points",
            only(messages),
        )
        @test occursin("on triangles", only(messages))
        @test occursin(
            "momentum, term 1: degree 0; momentum, term 2: degree 2",
            only(messages),
        )
        @test occursin("quadrature = d), or leave them automatic", only(messages))

        # An explicit degree at least the inertia's is adopted by the automatic inertia.
        raised = inertial_plasticity(; stiffness_quadrature=4)
        @test isempty(Hamersley.verification_quadrature(raised))
        @test Hamersley.term_degree(
            last(Hamersley.equation_terms(first(raised.equations))),
            raised,
            triangle,
        ) == 4

        # Without state, the law is simply evaluated at each rule's points.
        @test isempty(
            Hamersley.verification_quadrature(
                inertial_plasticity(; stateful=false, stiffness_quadrature=0),
            ),
        )

        # A law with state read by one term needs nothing.
        @test isempty(Hamersley.verification_quadrature(elasticity))
    end

    @testset "Report" begin
        text = explain(inertial_plasticity(; stiffness_quadrature=1))
        @test occursin("quadrature:", text)
        @test occursin(
            "momentum, term 1: degree 1 (reduced on quadrilaterals, hexahedra)",
            text,
        )
        @test occursin(
            "momentum, term 2: automatic, degree 2 on triangles, 2 on quadrilaterals, " *
            "2 on tetrahedra, 2 on hexahedra",
            text,
        )
        @test occursin(
            "momentum, natural condition on right: automatic, degree 1 on triangles",
            explain(elasticity),
        )
        @test occursin(
            "momentum, term 1: automatic, degree 2 on triangles, 2 on quadrilaterals, " *
            "2 on tetrahedra, 2 on hexahedra (raised on triangles, tetrahedra to share " *
            "the points of stored data)",
            explain(inertial_plasticity()),
        )
    end
end
