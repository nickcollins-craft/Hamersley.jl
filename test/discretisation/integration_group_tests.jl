#=
YYYY
Tests of subdomains and integration groups: the split of a grid by cell type, the grouping
of terms by where and how they are integrated, and the per-task Ferrite values of a group.
=#


"""
    mixed_grid()

XXXX A grid of one quadrilateral and two triangles over ``[0, 2] × [0, 1]``, with facet sets
`left` and `right` and a cell set `triangles`.
"""
function mixed_grid()
    nodes = [
        Ferrite.Node(Ferrite.Vec{2}((x, y))) for (x, y) in
            ((0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (0.0, 1.0), (1.0, 1.0), (2.0, 1.0))
    ]
    cells = Union{Ferrite.Quadrilateral,Ferrite.Triangle}[
        Ferrite.Quadrilateral((1, 2, 5, 4)),
        Ferrite.Triangle((2, 3, 6)),
        Ferrite.Triangle((2, 6, 5)),
    ]
    grid = Ferrite.Grid(cells, nodes)
    Ferrite.addfacetset!(grid, "left", x -> x[1] ≈ 0.0)
    Ferrite.addfacetset!(grid, "right", x -> x[1] ≈ 2.0)
    Ferrite.addcellset!(grid, "triangles", [2, 3])
    return grid
end


"""
    points_of(group)

XXXX Return the number of quadrature points of `group` per cell (or per facet).
"""
points_of(group) = Hamersley.points_per_entity(group)


@testset "Integration groups" begin
    triangles = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
    ncells = Ferrite.getncells(triangles)

    @testset "Subdomains" begin
        # One cell type is one subdomain; a mixed grid has one per type.
        elasticity = small_strain_elasticity()
        only_triangles = Hamersley.subdomains(triangles, elasticity)
        @test length(only_triangles) == 1
        @test only(only_triangles).cells == collect(1:ncells)
        @test only(only_triangles).fields == [:u]
        @test Hamersley.subdomain_shape(only(only_triangles)) === Ferrite.RefTriangle

        mixed = Hamersley.subdomains(mixed_grid(), elasticity)
        @test [subdomain.cell_type for subdomain in mixed] ==
            [Ferrite.Quadrilateral, Ferrite.Triangle]
        @test [subdomain.cells for subdomain in mixed] == [[1], [2, 3]]

        # A field defined on part of a mixed grid splits each cell type again, by the
        # fields present: here a pressure on the quadrilateral and one triangle.
        mixed_porous = mixed_grid()
        Ferrite.addcellset!(mixed_porous, "porous", [1, 2])
        split = Hamersley.subdomains(mixed_porous, partly_porous_problem())
        described = [
            (subdomain.cell_type, subdomain.fields, subdomain.cells) for subdomain in split
        ]
        @test described ==
            [
                (Ferrite.Quadrilateral, [:u, :p], [1]),
                (Ferrite.Triangle, [:u, :p], [2]),
                (Ferrite.Triangle, [:u], [3]),
            ]
    end

    @testset "Grouping by rule" begin
        # Elasticity: the stiffness on cells at one point, the traction on the facets of
        # `right` at one point per facet.
        elasticity = small_strain_elasticity()
        groups = Hamersley.integration_groups(elasticity, triangles)
        @test length(groups) == 2
        volume, facets = groups
        @test !volume.on_facets && facets.on_facets
        @test points_of(volume) == 1
        @test points_of(facets) == 1
        @test only(volume.terms).label == "momentum, term 1"
        @test only(volume.terms).cells == collect(1:ncells)
        @test only(facets.terms).facets ==
            collect(Ferrite.getfacetset(triangles, "right"))
        @test Hamersley.group_label(volume) == "triangles, 1 points per cell"

        # A stateless inertia keeps its own rule: one point for the stiffness and three
        # for the mass, in two groups over the same cells.
        stateless = Hamersley.integration_groups(
            inertial_plasticity(; stateful=false),
            triangles,
        )
        @test [points_of(group) for group in stateless] == [1, 3]

        # When the inertia reads the plastic state, both terms share one group of three
        # points, so the state lives at one set of points.
        shared = only(Hamersley.integration_groups(inertial_plasticity(), triangles))
        @test points_of(shared) == 3
        @test [member.label for member in shared.terms] ==
            ["momentum, term 1", "momentum, term 2"]
    end

    @testset "Restricted terms and mixed grids" begin
        grid = mixed_grid()
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
        ε = InfinitesimalStrain(:u)
        elasticity = ConstitutiveClosure(
            IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0),
            (ε=ε,),
        )
        stiffness = Term(Variation(ε), output(elasticity, :σ), ReferenceVolume())
        local_stiffness =
            Term(Variation(ε), output(elasticity, :σ), ReferenceVolume(); on=:triangles)
        problem = Problem(;
            fields=(u,),
            equations=(Equation(:momentum, :u, stiffness, local_stiffness),),
            boundary_conditions=(
                NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.0)),
            ),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        groups = Hamersley.integration_groups(problem, grid)

        # The quadrilateral is integrated with 2 × 2 points; the restricted term does not
        # reach it, and the facets of `right` all belong to triangles.
        quadrilateral = only(
            filter(g -> g.subdomain.cell_type === Ferrite.Quadrilateral, groups),
        )
        @test points_of(quadrilateral) == 4
        @test [member.label for member in quadrilateral.terms] == ["momentum, term 1"]

        # On the triangles both stiffnesses share one group of one point, over the cells
        # each covers; the traction has a group on facets.
        triangle_groups = filter(g -> g.subdomain.cell_type === Ferrite.Triangle, groups)
        cells_group = only(filter(g -> !g.on_facets, triangle_groups))
        @test points_of(cells_group) == 1
        @test [member.cells for member in cells_group.terms] == [[2, 3], [2, 3]]
        facet_group = only(filter(g -> g.on_facets, triangle_groups))
        @test all(facet -> first(facet.idx) in (2, 3), only(facet_group.terms).facets)

        # A boundary term must name its facet set.
        unnamed = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(Variation(Value(:u)), Value(:u), ReferenceBoundary()),
                ),
            ),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        @test_throws NotYetImplemented Hamersley.integration_groups(unnamed, grid)
    end

    @testset "Values" begin
        elasticity = small_strain_elasticity()
        volume, facets = Hamersley.integration_groups(elasticity, triangles)

        # Every call builds fresh values, one per field, so that tasks never share them.
        first_values = Hamersley.group_values(volume)
        second_values = Hamersley.group_values(volume)
        @test keys(first_values) == (:u,)
        @test first_values.u isa Ferrite.CellValues
        @test first_values.u !== second_values.u
        @test Ferrite.getnquadpoints(first_values.u) == 1
        @test Hamersley.group_values(facets).u isa Ferrite.FacetValues

        # The interpolation is the field's, vectorised on the subdomain's shape.
        @test volume.interpolations.u == Lagrange{Ferrite.RefTriangle,1}()^2

        # Only fields whose second derivatives are taken compute hessians.
        φ = Field(:φ, ScalarField(), Lagrange, 2; represents=FieldValue(ScalarField()))
        second_gradient = Problem(;
            fields=(φ,),
            equations=(
                Equation(
                    :φ,
                    :φ,
                    Term(
                        Variation(SecondGradient(:φ)),
                        SecondGradient(:φ),
                        ReferenceVolume(),
                    ),
                ),
            ),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        group = only(Hamersley.integration_groups(second_gradient, triangles))
        @test group.hessians == [:φ]
        @test volume.hessians == Symbol[]
        values = Hamersley.group_values(group)
        Ferrite.reinit!(values.φ, Ferrite.getcoordinates(triangles, 1))
        @test Ferrite.shape_hessian(values.φ, 1, 1) isa Ferrite.Tensor{2,2}
    end
end
