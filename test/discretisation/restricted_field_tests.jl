#=
YYYY
Tests of fields defined on part of the body (`Field(…; on = :porous)`): the split of the
grid into subdomains by the fields present, the degrees of freedom of a restricted field,
the assembly of a problem that couples it to a field defined everywhere, and the checks of
the formulation and of the grid that keep every term on the domain of the fields it reads.
=#


@testset "Fields on part of the body" begin
    grid = porous_grid()
    porous = Ferrite.getcellset(grid, "porous")
    problem = partly_porous_problem()

    @testset "Subdomains and degrees of freedom" begin
        # The porous half carries both fields, the inclusions the displacement alone.
        split = Hamersley.subdomains(grid, problem)
        @test [subdomain.fields for subdomain in split] == [[:u, :p], [:u]]
        @test Set(first(split).cells) == porous
        @test Hamersley.field_domain(Hamersley.field_by_name(problem, :p)) === :porous

        # A field without `on` is everywhere, so the split is by cell type alone.
        everywhere = partly_porous_problem(
            pressure_on=nothing,
            storage_on=nothing,
            coupling_on=nothing,
        )
        @test length(Hamersley.subdomains(grid, everywhere)) == 1

        # The pressure has one degree of freedom per node of the porous cells, those on the
        # interface with the inclusions included; the displacement one per component of
        # every node.
        dofhandler = Hamersley.build_dofhandler(problem, grid)
        porous_nodes = Set(
            node for cell in porous for node in Ferrite.getcells(grid, cell).nodes
        )
        @test length(Hamersley.field_dofs(dofhandler, :p)) == length(porous_nodes)
        @test length(Hamersley.field_dofs(dofhandler, :u)) == 2*Ferrite.getnnodes(grid)

        # The sub-handler of the inclusions has no pressure at all.
        in_inclusions = handler -> !(first(handler.cellset) in porous)
        inclusions_only = only(filter(in_inclusions, dofhandler.subdofhandlers))
        @test inclusions_only.field_names == [:u]
    end

    @testset "Assembly" begin
        # The coupled tangent matches finite differences, and every row receives
        # something (no degree of freedom of the pressure is left without a term).
        setup = KernelSetup(problem, grid)
        n = Ferrite.ndofs(setup.dofhandler)
        setup.state.iterate.solution .= [0.01j for j in 1:n]
        @test tangent_is_consistent(setup)
        _, tangent = assemble_dense(setup, Hamersley.TangentOnly())
        @test all(i -> tangent[i, i] != 0.0, 1:n)

        # Every kernel is specialised on its fields, whether it holds the
        # displacement alone (off the porous cells) or both fields (on them), so none
        # allocates.
        @test kernels_are_typed(setup)

        # A flux on a facet set drawn across both halves acts only on the porous facets,
        # which span half of the top edge.
        on_top = partly_porous_problem(;
            boundary_conditions=(
                NaturalBC(:p; on=:top, quantity=ReferenceNormalFlux(), value=3.0),
            ),
        )
        top_setup = KernelSetup(on_top, grid)
        residual, _ = assemble_dense(top_setup, Hamersley.ResidualOnly())
        @test sum(residual[Hamersley.field_dofs(top_setup.dofhandler, :p)]) ≈ 3.0
        @test all(iszero, residual[Hamersley.field_dofs(top_setup.dofhandler, :u)])
    end

    @testset "Formulation verification" begin
        # A sound restricted problem raises nothing about its domains.
        @test isempty(Hamersley.verification_field_domains(problem))

        # A term written everywhere that reads the pressure, on either side, is reported.
        unrestricted_storage = partly_porous_problem(storage_on=nothing)
        @test has_issue(
            Hamersley.verification(unrestricted_storage),
            "equation pressure, term 1 reads field p, which is defined only on the cell " *
                "set porous",
        )
        unrestricted_coupling = partly_porous_problem(coupling_on=nothing)
        @test has_issue(
            Hamersley.verification(unrestricted_coupling),
            "equation momentum, term 2 reads field p",
        )

        # The motion of a finite-strain problem cannot be restricted.
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement(), on=:porous)
        mechanics = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :hyperelastic;
                inputs=(F=DeformationGradientTensor(),),
                outputs=(P=FirstPiolaStress(),),
            ),
            (F=DeformationGradient(:u),),
        )
        restricted_motion = Problem(;
            fields=(u,),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(
                        Variation(DeformationGradient(:u)),
                        output(mechanics, :P),
                        ReferenceVolume();
                        on=:porous,
                    ),
                ),
            ),
            kinematics=FiniteStrain(motion=:u),
            reduction=PlaneStrain(),
        )
        @test has_issue(
            Hamersley.verification(restricted_motion),
            "FiniteStrain motion field u is defined only on the cell set porous",
        )
    end

    @testset "Grid checks" begin
        # The sound problem passes, and the inclusions, which carry no pressure, need no
        # term of the pressure equation.
        @test isempty(Hamersley.grid_issues(grid, problem))

        # A field's domain must be a cell set of the grid.
        missing_domain = partly_porous_problem(
            pressure_on=:missing,
            storage_on=:missing,
            coupling_on=:missing,
        )
        @test "the grid has no cell set named missing" in
            Hamersley.grid_issues(grid, missing_domain)

        # A restricted term that reads the pressure must lie inside its domain.
        @test any(
            contains(
                "momentum, term 2 is integrated over the cell set inclusions and reads " *
                    "field p, which is defined only on the cell set porous, but 4 cell(s)",
            ),
            Hamersley.grid_issues(grid, partly_porous_problem(coupling_on=:inclusions)),
        )

        # Every cell of the pressure's domain must be covered by the pressure equation.
        half_grid = porous_grid()
        Ferrite.addcellset!(half_grid, "half_porous", [1, 2])
        half = partly_porous_problem(storage_on=:half_porous, coupling_on=:half_porous)
        @test any(
            contains("equation pressure has no volume term on 2 cell(s) (5, 6)"),
            Hamersley.grid_issues(half_grid, half),
        )

        # A facet set with no facet on the domain cannot carry a condition on the field.
        on_right = partly_porous_problem(;
            boundary_conditions=(
                NaturalBC(:p; on=:right, quantity=ReferenceNormalFlux(), value=3.0),
            ),
        )
        @test any(
            contains(
                "acts on the facet set right, which has no facet on the cell set porous",
            ),
            Hamersley.grid_issues(grid, on_right),
        )
    end
end
