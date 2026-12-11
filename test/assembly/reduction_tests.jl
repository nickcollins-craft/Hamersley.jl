#=
YYYY
Tests of the dimensional reductions: the vocabulary (the axes of the mesh and of fields,
the measure), the check of a grid against a problem's reduction, the lifting of field
operators into three dimensions, and the kernels of plane-strain, out-of-plane,
axisymmetric and uniaxial-strain problems against hand-written Ferrite assembly and
closed-form integrals.

The element-kernel helpers (`KernelSetup`, `assemble_dense`, `kernels_are_typed`) come from
`shared/test_helpers.jl`.
=#


using Ferrite: ⊡, ⋅, ⊗


"""
    reduced_elasticity(reduction; field = Field(:u, VectorField(), Lagrange, 1;
                       represents = Displacement()),
                       boundary_conditions = (), K = 5/3, G = 1.0)

XXXX Small-strain linear elasticity, ``∫ σ : δε \\, \\mathrm{d}v_0``, under `reduction`,
with the
bulk modulus `K` and the shear modulus `G` (so ``λ = 1`` and ``μ = 1`` by default).
"""
function reduced_elasticity(
    reduction;
    field=Field(:u, VectorField(), Lagrange, 1; represents=Displacement()),
    boundary_conditions=(),
    K=5/3,
    G=1.0,
)
    ε = InfinitesimalStrain(:u)
    elasticity = ConstitutiveClosure(
        IsotropicLinearElasticity(bulk_modulus=K, shear_modulus=G),
        (ε=ε,),
    )
    problem = Problem(;
        fields=(field,),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(Variation(ε), output(elasticity, :σ), ReferenceVolume()),
            ),
        ),
        boundary_conditions=boundary_conditions,
        kinematics=SmallStrain(),
        reduction=reduction,
    )
    return problem
end


"""
    FixedSample(value, gradient)

XXXX A field sample with a given value and gradient, standing in for Ferrite's values when
the
lifts are tested on their own.
"""
struct FixedSample{V,G}
    value::V
    gradient::G
end

Hamersley.sample_value(sample::FixedSample) = sample.value
Hamersley.sample_gradient(sample::FixedSample) = sample.gradient


@testset "Dimensional reductions" begin
    λ, μ = 1.0, 1.0

    @testset "Vocabulary" begin
        # Where the mesh's coordinates sit among the physical axes.
        @test Hamersley.mesh_axes(NoReduction()) == (1, 2, 3)
        @test Hamersley.mesh_axes(PlaneStrain()) == (1, 2)
        @test Hamersley.mesh_axes(Axisymmetric()) == (1, 3)
        @test Hamersley.mesh_axes(UniaxialStrain()) == (1,)
        @test Hamersley.mesh_dimension(Axisymmetric()) == 2

        # A full revolution weights the measure by 2πr; the others by a unit thickness.
        X = Ferrite.Vec{2}((0.5, 3.0))
        @test Hamersley.measure_factor(PlaneStrain(), X) == 1.0
        @test Hamersley.measure_factor(Axisymmetric(), X) ≈ π

        # A vector field lies along the mesh's axes unless it says otherwise.
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
        T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
        ω = Field(:ω, VectorField(), Lagrange, 1; represents=MicroRotation(), axes=(3,))
        @test Hamersley.field_axes(u, PlaneStrain()) == (1, 2)
        @test Hamersley.field_axes(u, Axisymmetric()) == (1, 3)
        @test Hamersley.field_axes(T, PlaneStrain()) == ()
        @test Hamersley.field_axes(ω, PlaneStrain()) == (3,)
        @test Hamersley.component_count(ω, PlaneStrain()) == 1
        @test Hamersley.component_count(T, NoReduction()) == 1

        # Axes are checked when the field is declared.
        displacement_along(axes) =
            Field(:u, VectorField(), Lagrange, 1; represents=Displacement(), axes=axes)
        @test_throws ArgumentError Field(
            :T, ScalarField(), Lagrange, 1; represents=Temperature(), axes=(1,),
        )
        @test_throws ArgumentError displacement_along((1, 4))
        @test_throws ArgumentError displacement_along((2, 1))
        @test_throws ArgumentError displacement_along((1, 1))
        @test_throws ArgumentError displacement_along(())

        # So is the tag: it must be given, and a field value must be of the field's shape.
        @test_throws ArgumentError Field(:u, VectorField(), Lagrange, 1)
        @test_throws ArgumentError Field(
            :T, ScalarField(), Lagrange, 1; represents=Displacement(),
        )
        @test_throws ArgumentError Field(
            :u, VectorField(), Lagrange, 1; represents=Temperature(),
        )
        stress = Field(:σ, TensorField(), Lagrange, 1; represents=CauchyStress())
        @test stress.represents === CauchyStress()

        # The report names the reduction and the axes of each vector field.
        text = explain(reduced_elasticity(PlaneStrain()))
        @test occursin("reduction: PlaneStrain()", text)
        @test occursin("along axes (1, 2)", text)
    end

    @testset "Grid check" begin
        triangles = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
        hexahedra = Ferrite.generate_grid(Ferrite.Hexahedron, (1, 1, 1))

        # A plane grid needs a reduction, and the message lists those that suit it.
        unreduced = reduced_elasticity(NoReduction())
        issues = Hamersley.grid_issues(triangles, unreduced)
        @test any(contains("reduction = PlaneStrain()"), issues)
        @test any(contains("reduction = Axisymmetric()"), issues)
        @test_throws ArgumentError Hamersley.build_dofhandler(unreduced, triangles)
        @test_throws ArgumentError Hamersley.integration_groups(unreduced, triangles)
        @test isempty(Hamersley.grid_issues(triangles, reduced_elasticity(PlaneStrain())))

        # A reduction on a three-dimensional grid is as wrong as none on a plane one.
        @test !isempty(Hamersley.grid_issues(hexahedra, reduced_elasticity(PlaneStrain())))
        @test isempty(Hamersley.grid_issues(hexahedra, reduced_elasticity(NoReduction())))

        # A body of revolution lies at non-negative radii (the generated grid spans
        # [-1, 1]²).
        issues = Hamersley.grid_issues(triangles, reduced_elasticity(Axisymmetric()))
        @test any(contains("negative radius"), issues)

        # Integral averages are not yet weighted over rings.
        nonlocal = nonlocal_plasticity()
        axisymmetric_nonlocal = Problem(;
            fields=nonlocal.fields,
            equations=nonlocal.equations,
            kinematics=SmallStrain(),
            reduction=Axisymmetric(),
        )
        meridian = Ferrite.generate_grid(
            Ferrite.Quadrilateral,
            (2, 2),
            Ferrite.Vec{2}((0.0, 0.0)),
            Ferrite.Vec{2}((1.0, 1.0)),
        )
        issues = Hamersley.grid_issues(meridian, axisymmetric_nonlocal)
        @test any(contains("nonlocal averages are not yet implemented"), issues)
    end

    @testset "Lifting" begin
        # A plane gradient is placed in the top-left block, with zeros elsewhere.
        G = Ferrite.Tensor{2,2}((1.0, 2.0, 3.0, 4.0))
        u = Ferrite.Vec{2}((0.1, 0.2))
        X = Ferrite.Vec{2}((0.5, 0.0))
        plane = Hamersley.FieldLift(PlaneStrain(), (1, 2))
        ∇u = Hamersley.lifted_operator(
            Hamersley.GradientOperator(),
            plane,
            FixedSample(u, G),
            X,
        )
        @test ∇u ≈ Ferrite.Tensor{2,3}((1.0, 2.0, 0.0, 3.0, 4.0, 0.0, 0.0, 0.0, 0.0))
        @test Hamersley.lifted_operator(
            Hamersley.ValueOperator(),
            plane,
            FixedSample(u, G),
            X,
        ) ≈ Ferrite.Vec{3}((0.1, 0.2, 0.0))

        # The deformation gradient has F₃₃ = 1 in plane strain.
        triangle = Ferrite.generate_grid(Ferrite.Triangle, (1, 1))
        values = Ferrite.CellValues(
            Ferrite.QuadratureRule{Ferrite.RefTriangle}(1),
            Lagrange{Ferrite.RefTriangle,1}()^2,
        )
        Ferrite.reinit!(values, Ferrite.getcoordinates(triangle, 1))
        coefficients = [0.01*k for k in 1:6]
        F = Hamersley.operator_value(
            Hamersley.DeformationGradientOperator(),
            plane,
            values,
            1,
            coefficients,
            0,
            X,
        )
        @test F[3, 3] == 1.0
        @test F[1, 3] == F[3, 1] == F[2, 3] == F[3, 2] == 0.0
        @test F[1, 1] ≈ 1.0 + Ferrite.function_gradient(values, 1, coefficients)[1, 1]

        # Axisymmetric: (u_r, u_z) on the axes (1, 3); the columns (∂_r, ∂_z) likewise;
        # and the hoop terms (∇u)_θθ = u_r/r and (∇u)_rθ = -u_θ/r.
        swirl = Hamersley.FieldLift(Axisymmetric(), (1, 2, 3))
        G_swirl = zero(Ferrite.Tensors.MixedTensor2{3,2,Float64,6})
        u_swirl = Ferrite.Vec{3}((0.2, 0.3, 0.0))
        ∇u = Hamersley.lifted_operator(
            Hamersley.GradientOperator(),
            swirl,
            FixedSample(u_swirl, G_swirl),
            X,
        )
        @test ∇u[2, 2] ≈ 0.2/0.5
        @test ∇u[1, 2] ≈ -0.3/0.5
        @test count(!iszero, ∇u) == 2

        # The divergence of a uniform radial expansion u_r = a r counts the hoop strain.
        radial = Hamersley.FieldLift(Axisymmetric(), (1, 3))
        a = 1e-3
        ∇u_expansion = Ferrite.Tensor{2,2}((a, 0.0, 0.0, 0.0))
        expansion = FixedSample(Ferrite.Vec{2}((a*0.5, 0.0)), ∇u_expansion)
        divergence = Hamersley.lifted_operator(
            Hamersley.DivergenceOperator(),
            radial,
            expansion,
            X,
        )
        @test divergence ≈ 2a

        # On the axis the hoop terms take their limits, so nothing is divided by zero.
        on_axis = FixedSample(zero(Ferrite.Vec{2}), ∇u_expansion)
        ε_axis = Hamersley.lifted_operator(
            Hamersley.SymmetricGradientOperator(),
            radial,
            on_axis,
            Ferrite.Vec{2}((0.0, 0.2)),
        )
        @test ε_axis[2, 2] ≈ a
        @test all(isfinite, ε_axis)
    end

    @testset "Plane strain against Ferrite" begin
        grid = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
        problem = reduced_elasticity(
            PlaneStrain();
            boundary_conditions=(
                NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.0)),
            ),
        )
        setup = KernelSetup(problem, grid)
        residual, tangent = assemble_dense(setup, Hamersley.ResidualAndTangent())
        @test kernels_are_typed(setup)

        # The classical plane-strain stiffness, written in two dimensions with λ and μ.
        I = one(Ferrite.SymmetricTensor{2,2})
        C = λ*(I ⊗ I) + 2μ*one(Ferrite.SymmetricTensor{4,2})
        n = Ferrite.ndofs(setup.dofhandler)
        cellvalues = Ferrite.CellValues(
            Ferrite.QuadratureRule{Ferrite.RefTriangle}(1),
            Lagrange{Ferrite.RefTriangle,1}()^2,
        )
        stiffness = zeros(n, n)
        for cell in Ferrite.CellIterator(setup.dofhandler)
            Ferrite.reinit!(cellvalues, cell)
            dofs = Ferrite.celldofs(cell)
            for q in 1:Ferrite.getnquadpoints(cellvalues), i in 1:6, j in 1:6
                δε = Ferrite.shape_symmetric_gradient(cellvalues, q, i)
                Δε = Ferrite.shape_symmetric_gradient(cellvalues, q, j)
                dΩ = Ferrite.getdetJdV(cellvalues, q)
                stiffness[dofs[i], dofs[j]] += (δε ⊡ C ⊡ Δε)*dΩ
            end
        end
        @test tangent ≈ stiffness

        # The traction (1, 0) on `right`, of length 2, loads the first components alone.
        @test sum(residual[1:2:end]) ≈ -2.0
        @test sum(abs, residual[2:2:end]) ≈ 0.0 atol = 1e-14

        # The law sees the lifted strain, so the out-of-plane stress is λ tr ε.
        lift = Hamersley.FieldLift(PlaneStrain(), (1, 2))
        G = Ferrite.Tensor{2,2}((1e-3, 0.0, 0.0, 2e-3))
        ε = Hamersley.lifted_operator(
            Hamersley.SymmetricGradientOperator(),
            lift,
            FixedSample(zero(Ferrite.Vec{2}), G),
            zero(Ferrite.Vec{2}),
        )
        law = IsotropicLinearElasticity(bulk_modulus=λ + 2μ/3, shear_modulus=μ)
        outputs, _, _ = Hamersley.constitutive_update(law, (ε=ε,), nothing, setup.step)
        @test ε[3, 3] == 0.0
        @test outputs.σ[3, 3] ≈ λ*3e-3
    end

    @testset "Out-of-plane displacement" begin
        # With u_3 as well, the out-of-plane part is anti-plane shear, uncoupled from the
        # in-plane part: μ ∫ ∇δu_3 ⋅ ∇u_3.
        grid = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
        field = Field(
            :u,
            VectorField(),
            Lagrange,
            1;
            represents=Displacement(),
            axes=(1, 2, 3),
        )
        problem = reduced_elasticity(
            PlaneStrain();
            field=field,
            boundary_conditions=(
                NaturalBC(
                    :u;
                    on=:right,
                    quantity=ReferenceTraction(),
                    value=(0.0, 0.0, 2.0),
                ),
            ),
        )
        setup = KernelSetup(problem, grid)
        @test Ferrite.ndofs(setup.dofhandler) == 3*Ferrite.getnnodes(grid)
        residual, tangent = assemble_dense(setup, Hamersley.ResidualAndTangent())
        @test kernels_are_typed(setup)

        # The out-of-plane load is the traction times the length of `right`.
        @test sum(residual[3:3:end]) ≈ -4.0
        @test sum(abs, residual[1:3:end]) + sum(abs, residual[2:3:end]) ≈ 0.0 atol = 1e-14

        # The anti-plane block is the Laplacian scaled by μ, and nothing couples it.
        out = 3:3:size(tangent, 1)
        plane = setdiff(1:size(tangent, 1), out)
        @test all(iszero, tangent[out, plane])
        scalar = Ferrite.CellValues(
            Ferrite.QuadratureRule{Ferrite.RefTriangle}(1),
            Lagrange{Ferrite.RefTriangle,1}(),
        )
        laplacian = zeros(Ferrite.getnnodes(grid), Ferrite.getnnodes(grid))
        scalar_handler = Ferrite.DofHandler(grid)
        Ferrite.add!(scalar_handler, :w, Lagrange{Ferrite.RefTriangle,1}())
        Ferrite.close!(scalar_handler)
        for cell in Ferrite.CellIterator(scalar_handler)
            Ferrite.reinit!(scalar, cell)
            dofs = Ferrite.celldofs(cell)
            for q in 1:Ferrite.getnquadpoints(scalar), i in 1:3, j in 1:3
                ∇δw = Ferrite.shape_gradient(scalar, q, i)
                ∇w = Ferrite.shape_gradient(scalar, q, j)
                laplacian[dofs[i], dofs[j]] += μ*(∇δw ⋅ ∇w)*Ferrite.getdetJdV(scalar, q)
            end
        end
        # Both handlers number the nodes of each cell in the same order, so the anti-plane
        # block, read through the cell dofs, is the Laplacian.
        block = zeros(size(laplacian))
        for (vector_cell, scalar_cell) in zip(
            Ferrite.CellIterator(setup.dofhandler),
            Ferrite.CellIterator(scalar_handler),
        )
            vector_dofs = Ferrite.celldofs(vector_cell)[3:3:end]
            scalar_dofs = Ferrite.celldofs(scalar_cell)
            block[scalar_dofs, scalar_dofs] .= tangent[vector_dofs, vector_dofs]
        end
        @test block ≈ laplacian
    end

    @testset "Axisymmetry" begin
        # The meridian section [0, 1] × [0, 1] of a solid cylinder of radius 1, height 1.
        grid = Ferrite.generate_grid(
            Ferrite.Quadrilateral,
            (2, 2),
            Ferrite.Vec{2}((0.0, 0.0)),
            Ferrite.Vec{2}((1.0, 1.0)),
        )
        problem = reduced_elasticity(
            Axisymmetric();
            boundary_conditions=(
                NaturalBC(:u; on=:top, quantity=ReferenceTraction(), value=(0.0, 1.0)),
            ),
        )
        setup = KernelSetup(problem, grid)
        @test kernels_are_typed(setup)

        # A uniform radial expansion u_r = a r has ε_rr = ε_θθ = a, so its internal virtual
        # work against itself is (σ_rr + σ_θθ) a V, with σ_rr = σ_θθ = 2(λ + μ) a and the
        # volume V = π. Linear elements hold u_r = a r exactly.
        a = 1e-3
        u = zeros(Ferrite.ndofs(setup.dofhandler))
        expansion = X -> Ferrite.Vec{2}((a*X[1], 0.0))
        Ferrite.apply_analytical!(u, setup.dofhandler, :u, expansion)
        setup.state.iterate.solution .= u
        residual, tangent = assemble_dense(setup, Hamersley.ResidualAndTangent())
        load = residual - tangent*u
        @test u ⋅ (tangent*u) ≈ 2*(2*(λ + μ)*a)*a*π rtol = 1e-12

        # The axial traction acts all the way round the top, of area π.
        @test sum(load[2:2:end]) ≈ -π rtol = 1e-12
        @test sum(abs, load[1:2:end]) ≈ 0.0 atol = 1e-14

        # The revolution adds a degree to the integrand, and the hoop terms the degree of
        # the value: one point more than in plane strain on linear triangles.
        stiffness = only(Hamersley.weak_form_terms(problem))[2]
        plane = reduced_elasticity(PlaneStrain())
        plane_stiffness = only(Hamersley.weak_form_terms(plane))[2]
        @test Hamersley.automatic_degree(plane_stiffness, plane, Ferrite.RefTriangle) == 0
        @test Hamersley.automatic_degree(stiffness, problem, Ferrite.RefTriangle) == 3
    end

    @testset "Uniaxial strain" begin
        # One element of length 1 along x_1: the oedometric stiffness λ + 2μ.
        grid = Ferrite.generate_grid(Ferrite.Line, (1,))
        line = Ferrite.generate_grid(
            Ferrite.Line,
            (1,),
            Ferrite.Vec{1}((0.0,)),
            Ferrite.Vec{1}((1.0,)),
        )
        problem = reduced_elasticity(
            UniaxialStrain();
            boundary_conditions=(
                NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(3.0,)),
            ),
        )
        setup = KernelSetup(problem, line)
        residual, tangent = assemble_dense(setup, Hamersley.ResidualAndTangent())
        @test kernels_are_typed(setup)
        @test tangent ≈ (λ + 2μ)*[1.0 -1.0; -1.0 1.0]
        @test sum(residual) ≈ -3.0
        @test !isempty(Hamersley.grid_issues(grid, reduced_elasticity(PlaneStrain())))
    end
end
