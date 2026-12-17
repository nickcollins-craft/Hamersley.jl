#=
YYYY
Tests of the element kernels: the residual and tangent they produce, against hand-written
Ferrite assembly and against finite differences of the residual; the sign of the loads of
natural conditions; laws with state; the inertial force, with a density that is constant,
that varies through the body, or that evolves; and the refusal of vertices that cannot yet
be evaluated.
=#


using Ferrite: ⊡, ⋅


"""
    CountingElasticity(law)

XXXX Isotropic linear elasticity that also counts, in its state, how many times it has been
evaluated since the start of the analysis: a law whose new state depends on its state at
``t_n``.
"""
struct CountingElasticity{L} <: Hamersley.AbstractConstitutiveLaw
    elastic::L
end

Hamersley.constitutive_law_inputs(::CountingElasticity) = (ε=InfinitesimalStrainTensor(),)
Hamersley.constitutive_law_outputs(::CountingElasticity) = (σ=CauchyStress(),)
Hamersley.initial_state(::CountingElasticity) = (evaluations=0,)

# The step is left untyped on purpose: a law's own method must not be ambiguous with the
# fallback, whichever way it is written.
function Hamersley.constitutive_update(law::CountingElasticity, inputs, state_n, step)
    outputs, tangents, _ = Hamersley.constitutive_update(law.elastic, inputs, nothing, step)
    return outputs, tangents, (evaluations=state_n.evaluations + 1,)
end


"""
    Scale(c)

XXXX A law that reads another law's output: ``s = c σ``.
"""
struct Scale <: Hamersley.AbstractConstitutiveLaw
    c::Float64
end

Hamersley.constitutive_law_inputs(::Scale) = (σ=CauchyStress(),)
Hamersley.constitutive_law_outputs(::Scale) = (s=CauchyStress(),)
Hamersley.constitutive_update(law::Scale, inputs, state_n, step) =
    ((s=law.c * inputs.σ,), (s=(σ=law.c,),), nothing)


@doc raw"""
    CompactingElasticity(elastic, ρ_nought)

XXXX Isotropic linear elasticity whose density follows its volumetric strain,
``ρ_0 = ρ_\text{ref} (1 - \operatorname{tr} ε)`` (the small-strain form of
``ρ_\text{ref}/J``), given as an output that the inertial force reads in place of a
parameter.
"""
struct CompactingElasticity{L} <: Hamersley.AbstractConstitutiveLaw
    elastic::L
    ρ_nought::Float64
end

Hamersley.constitutive_law_inputs(::CompactingElasticity) = (ε=InfinitesimalStrainTensor(),)
Hamersley.constitutive_law_outputs(::CompactingElasticity) =
    (σ=CauchyStress(), ρ=ReferenceVolumeDensity(ScalarField()))
Hamersley.density_output(::CompactingElasticity) = :ρ

function Hamersley.constitutive_update(law::CompactingElasticity, inputs, state_n, step)
    outputs, tangents, _ = Hamersley.constitutive_update(law.elastic, inputs, nothing, step)
    # The density falls as the volume grows, and its tangent is -ρ_ref I.
    trace_ε = sum(inputs.ε[i, i] for i in 1:3)
    ρ = law.ρ_nought * (1 - trace_ε)
    ∂ρ∂ε = -law.ρ_nought * one(inputs.ε)
    return (σ=outputs.σ, ρ=ρ), (σ=tangents.σ, ρ=(ε=∂ρ∂ε,)), nothing
end


"""
    CountingCompaction(compacting)

XXXX A [`CompactingElasticity`](@ref) that also counts its evaluations in its state: a law
with state whose output the inertial force reads.
"""
struct CountingCompaction{L} <: Hamersley.AbstractConstitutiveLaw
    compacting::L
end

Hamersley.constitutive_law_inputs(::CountingCompaction) = (ε=InfinitesimalStrainTensor(),)
Hamersley.constitutive_law_outputs(law::CountingCompaction) =
    Hamersley.constitutive_law_outputs(law.compacting)
Hamersley.density_output(::CountingCompaction) = :ρ
Hamersley.initial_state(::CountingCompaction) = (evaluations=0,)

function Hamersley.constitutive_update(law::CountingCompaction, inputs, state_n, step)
    outputs, tangents, _ =
        Hamersley.constitutive_update(law.compacting, inputs, nothing, step)
    return outputs, tangents, (evaluations=state_n.evaluations + 1,)
end


"""
    in_plane(C)

XXXX Return the in-plane block of the three-dimensional elasticity tensor `C` (its entries
``C_{ijkl}`` with every index 1 or 2): the plane-strain stiffness that the hand-written
two-dimensional Ferrite assembly below pairs with its shape gradients.
"""
in_plane(C) = Ferrite.SymmetricTensor{4,2}((i, j, k, l) -> C[i, j, k, l])


@testset "Element kernels" begin
    grid = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
    ε = InfinitesimalStrain(:u)
    elastic = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0)
    C = in_plane(Hamersley.elasticity_tensor(elastic))

    @testset "Linear elasticity against Ferrite" begin
        # Small-strain elasticity, with a traction (1, 0) on `right`.
        setup = KernelSetup(small_strain_elasticity(), grid)
        residual, tangent = assemble_dense(setup, Hamersley.ResidualAndTangent())

        # The same stiffness and load, written directly with Ferrite.
        dofhandler = setup.dofhandler
        n = Ferrite.ndofs(dofhandler)
        interpolation = Lagrange{Ferrite.RefTriangle,1}()^2
        cellvalues = Ferrite.CellValues(
            Ferrite.QuadratureRule{Ferrite.RefTriangle}(1),
            interpolation,
        )
        facetvalues = Ferrite.FacetValues(
            Ferrite.FacetQuadratureRule{Ferrite.RefTriangle}(1),
            interpolation,
        )
        stiffness, load = zeros(n, n), zeros(n)
        for cell in Ferrite.CellIterator(dofhandler)
            Ferrite.reinit!(cellvalues, cell)
            dofs = Ferrite.celldofs(cell)
            for q in 1:Ferrite.getnquadpoints(cellvalues)
                dΩ = Ferrite.getdetJdV(cellvalues, q)
                for i in 1:6, j in 1:6
                    δε = Ferrite.shape_symmetric_gradient(cellvalues, q, i)
                    Δε = Ferrite.shape_symmetric_gradient(cellvalues, q, j)
                    stiffness[dofs[i], dofs[j]] += (δε ⊡ C ⊡ Δε) * dΩ
                end
            end
        end
        for facet in Ferrite.FacetIterator(dofhandler, Ferrite.getfacetset(grid, "right"))
            Ferrite.reinit!(facetvalues, facet)
            dofs = Ferrite.celldofs(facet)
            for q in 1:Ferrite.getnquadpoints(facetvalues)
                dΓ = Ferrite.getdetJdV(facetvalues, q)
                for i in 1:6
                    traction = Ferrite.Vec{2}((1.0, 0.0))
                    N_i = Ferrite.shape_value(facetvalues, q, i)
                    load[dofs[i]] += (N_i ⋅ traction) * dΓ
                end
            end
        end
        @test tangent ≈ stiffness
        @test residual ≈ -load
        @test kernels_are_typed(setup)

        # The residual is the internal work less the load: K u - f, at any u.
        u = [sin(3.0k) for k in 1:n]
        setup.state.iterate.solution .= u
        residual_at_u, _ = assemble_dense(setup, Hamersley.ResidualOnly())
        @test residual_at_u ≈ stiffness * u - load

        # The total load is the traction times the length of `right`.
        @test sum(load[1:2:end]) ≈ 2.0 atol = 1e-12
    end

    @testset "Inertia under Newmark" begin
        newmark = Newmark(beta=1/4, gamma=1/2)
        dense = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0, density=3.0)
        material = ConstitutiveClosure(dense, (ε=ε,))
        problem = elastic_problem(;
            test=ε,
            flux=output(material, :σ),
            extra_terms=(
                Term(
                    Variation(Value(:u)),
                    inertia(material, Rate(Value(:u); order=2)),
                    ReferenceVolume(),
                ),
            ),
            time_integration=(u=newmark,),
        )
        @test passed(verification(problem))
        setup = KernelSetup(problem, grid)
        _, tangent = assemble_dense(setup, Hamersley.TangentOnly())

        # The mass, at three points per triangle, and the stiffness at one.
        dofhandler = setup.dofhandler
        n = Ferrite.ndofs(dofhandler)
        interpolation = Lagrange{Ferrite.RefTriangle,1}()^2
        mass_values = Ferrite.CellValues(
            Ferrite.QuadratureRule{Ferrite.RefTriangle}(2),
            interpolation,
        )
        stiffness_values = Ferrite.CellValues(
            Ferrite.QuadratureRule{Ferrite.RefTriangle}(1),
            interpolation,
        )
        mass, stiffness = zeros(n, n), zeros(n, n)
        for cell in Ferrite.CellIterator(dofhandler)
            Ferrite.reinit!(mass_values, cell)
            Ferrite.reinit!(stiffness_values, cell)
            dofs = Ferrite.celldofs(cell)
            for q in 1:Ferrite.getnquadpoints(mass_values), i in 1:6, j in 1:6
                N_i = Ferrite.shape_value(mass_values, q, i)
                N_j = Ferrite.shape_value(mass_values, q, j)
                dΩ = Ferrite.getdetJdV(mass_values, q)
                mass[dofs[i], dofs[j]] += 3.0 * (N_i ⋅ N_j) * dΩ
            end
            for q in 1:Ferrite.getnquadpoints(stiffness_values), i in 1:6, j in 1:6
                δε = Ferrite.shape_symmetric_gradient(stiffness_values, q, i)
                Δε = Ferrite.shape_symmetric_gradient(stiffness_values, q, j)
                stiffness[dofs[i], dofs[j]] +=
                    (δε ⊡ C ⊡ Δε) * Ferrite.getdetJdV(stiffness_values, q)
            end
        end
        a = 1 / (newmark.β * setup.step.Δt^2)
        @test tangent ≈ stiffness + a * mass
        @test kernels_are_typed(setup)

        # With a history that moves, the tangent is still that of the residual.
        for (k, level) in enumerate(only(setup.state.history.fields).levels)
            level .= [0.01 * k * cos(2.0j) for j in eachindex(level)]
        end
        Hamersley.begin_step!(setup.state, setup.step)
        setup.state.iterate.solution .+= [0.001 * sin(j) for j in 1:n]
        @test tangent_is_consistent(setup)

        # A law with no density cannot give an inertial force, and the verification says
        # how to give it one.
        weightless = elastic_problem(;
            test=ε,
            flux=output(ConstitutiveClosure(elastic, (ε=ε,)), :σ),
            extra_terms=(
                Term(
                    Variation(Value(:u)),
                    inertia(
                        ConstitutiveClosure(elastic, (ε=ε,)),
                        Rate(Value(:u); order=2),
                    ),
                    ReferenceVolume(),
                ),
            ),
            time_integration=(u=newmark,),
        )
        @test has_issue(verification(weightless), "density = ")
    end

    @testset "Inertia with a density that varies through the body" begin
        # A density ρ(X) = 1 + X₁², given on the binding, against the same mass written
        # directly with Ferrite at a rule of degree 3 (the shape functions, the
        # acceleration and the density are each of degree 1).
        newmark = Newmark(beta=1/4, gamma=1/2)
        ρ_of(X) = 1.0 + X[1]^2
        dense = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0, density=1.0)
        graded = ConstitutiveClosure(
            dense,
            (ε=ε,);
            parameters=(density=SpatiallyVarying(ρ_of),),
        )
        stiffness_term = Term(Variation(ε), output(graded, :σ), ReferenceVolume())
        mass_term = Term(
            Variation(Value(:u)),
            inertia(graded, Rate(Value(:u); order=2)),
            ReferenceVolume(),
        )
        problem = Problem(;
            fields=(Field(:u, VectorField(), Lagrange, 1; represents=Displacement()),),
            equations=(Equation(:momentum, :u, stiffness_term, mass_term),),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
            time_integration=(u=newmark,),
        )
        @test passed(verification(problem))

        # The density raises the degree of the mass alone: the stiffness keeps one point.
        @test Hamersley.term_degree(mass_term, problem, Ferrite.RefTriangle) == 3
        @test Hamersley.term_degree(stiffness_term, problem, Ferrite.RefTriangle) == 0

        setup = KernelSetup(problem, grid)
        _, tangent = assemble_dense(setup, Hamersley.TangentOnly())
        n = Ferrite.ndofs(setup.dofhandler)
        interpolation = Lagrange{Ferrite.RefTriangle,1}()^2
        mass_values = Ferrite.CellValues(
            Ferrite.QuadratureRule{Ferrite.RefTriangle}(3),
            interpolation,
        )
        stiffness_values = Ferrite.CellValues(
            Ferrite.QuadratureRule{Ferrite.RefTriangle}(1),
            interpolation,
        )
        mass, stiffness = zeros(n, n), zeros(n, n)
        for cell in Ferrite.CellIterator(setup.dofhandler)
            Ferrite.reinit!(mass_values, cell)
            Ferrite.reinit!(stiffness_values, cell)
            dofs = Ferrite.celldofs(cell)
            coordinates = Ferrite.getcoordinates(cell)
            for q in 1:Ferrite.getnquadpoints(mass_values), i in 1:6, j in 1:6
                X = Ferrite.spatial_coordinate(mass_values, q, coordinates)
                N_i = Ferrite.shape_value(mass_values, q, i)
                N_j = Ferrite.shape_value(mass_values, q, j)
                dΩ = Ferrite.getdetJdV(mass_values, q)
                mass[dofs[i], dofs[j]] += ρ_of(X) * (N_i ⋅ N_j) * dΩ
            end
            for q in 1:Ferrite.getnquadpoints(stiffness_values), i in 1:6, j in 1:6
                δε = Ferrite.shape_symmetric_gradient(stiffness_values, q, i)
                Δε = Ferrite.shape_symmetric_gradient(stiffness_values, q, j)
                stiffness[dofs[i], dofs[j]] +=
                    (δε ⊡ C ⊡ Δε) * Ferrite.getdetJdV(stiffness_values, q)
            end
        end
        a = 1 / (newmark.β * setup.step.Δt^2)
        @test tangent ≈ stiffness + a * mass
        @test kernels_are_typed(setup)

        # Without inertia, a varying density costs the stiffness nothing, and the
        # quasi-static problem needs no acceleration.
        quasi_static = elastic_problem(; test=ε, flux=output(graded, :σ))
        @test passed(verification(quasi_static))
        @test Hamersley.term_degree(
            Term(Variation(ε), output(graded, :σ), ReferenceVolume()),
            quasi_static,
            Ferrite.RefTriangle,
        ) == 0
        _, quasi_static_tangent =
            assemble_dense(KernelSetup(quasi_static, grid), Hamersley.TangentOnly())
        @test quasi_static_tangent ≈ stiffness
    end

    @testset "Inertia with a density that evolves" begin
        # A density that follows the volumetric strain is read from the law's output: the
        # inertial force is no longer affine, and its tangent has the term a ⊗ ∂ρ/∂ε.
        newmark = Newmark(beta=1/4, gamma=1/2)
        compacting = ConstitutiveClosure(CompactingElasticity(elastic, 3.0), (ε=ε,))
        force = inertia(compacting, Rate(Value(:u); order=2))
        @test force.density isa Hamersley.ConstitutiveOutput
        @test !Hamersley.is_affine(force, SmallStrain())
        mass_term = Term(Variation(Value(:u)), force, ReferenceVolume())
        problem = elastic_problem(;
            test=ε,
            flux=output(compacting, :σ),
            extra_terms=(mass_term,),
            time_integration=(u=newmark,),
        )
        @test passed(verification(problem))
        @test !Hamersley.is_cached_term(mass_term, problem)

        # With a moving history the acceleration is not zero, so the second term of the
        # tangent is exercised.
        setup = KernelSetup(problem, grid)
        n = length(setup.state.iterate.solution)
        for (k, level) in enumerate(only(setup.state.history.fields).levels)
            level .= [0.01 * k * cos(2.0j) for j in eachindex(level)]
        end
        Hamersley.begin_step!(setup.state, setup.step)
        setup.state.iterate.solution .+= [0.001 * sin(j) for j in 1:n]
        @test tangent_is_consistent(setup)
        @test kernels_are_typed(setup)

        # With state, the stiffness and the inertia read the same law, so they share its
        # points, and the law is evaluated (and writes its state) once per point.
        counting = ConstitutiveClosure(
            CountingCompaction(CompactingElasticity(elastic, 3.0)),
            (ε=ε,),
        )
        stateful = elastic_problem(;
            test=ε,
            flux=output(counting, :σ),
            extra_terms=(
                Term(
                    Variation(Value(:u)),
                    inertia(counting, Rate(Value(:u); order=2)),
                    ReferenceVolume(),
                ),
            ),
            time_integration=(u=newmark,),
        )
        @test passed(verification(stateful))
        @test length(Hamersley.integration_groups(stateful, grid)) == 1
        stateful_setup = KernelSetup(stateful, grid)
        key = only(keys(stateful_setup.state.history.constitutive_law_states))
        assemble_dense(stateful_setup, Hamersley.ResidualOnly())
        @test all(
            s -> s.evaluations == 1,
            Hamersley.iterate_constitutive_law_state(stateful_setup.state, key)
        )
        @test tangent_is_consistent(stateful_setup)
    end

    @testset "Finite strains" begin
        # A neo-Hookean body, deformed arbitrarily: the tangent is that of the residual.
        F = DeformationGradient(:u)
        material = NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0)
        problem = elastic_problem(;
            test=F,
            flux=output(ConstitutiveClosure(material, (F=F,)), :P),
            kinematics=FiniteStrain(motion=:u),
        )
        setup = KernelSetup(problem, grid)
        residual, _ = assemble_dense(setup, Hamersley.ResidualOnly())
        @test maximum(abs, residual) < 1e-12
        n = length(setup.state.iterate.solution)
        setup.state.iterate.solution .= [0.05 * sin(1.7j) for j in 1:n]
        @test tangent_is_consistent(setup)
        @test kernels_are_typed(setup)
    end

    @testset "Load signs" begin
        stiffness = output(ConstitutiveClosure(elastic, (ε=ε,)), :σ)
        right_x_total(problem) = begin
            setup = KernelSetup(problem, grid)
            residual, _ = assemble_dense(setup, Hamersley.ResidualOnly())
            sum(residual[1:2:end])
        end

        # A traction acts on the body, so it enters with a minus sign...
        traction = elastic_problem(;
            test=ε,
            flux=stiffness,
            boundary_conditions=(
                NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.0)),
            ),
        )
        @test right_x_total(traction) ≈ -2.0

        # ... as does a pressure, t = -p n, which pushes the right edge to the left.
        pressure = elastic_problem(;
            test=ε,
            flux=stiffness,
            boundary_conditions=(
                NaturalBC(:u; on=:right, quantity=ReferencePressure(), value=2.0),
            ),
        )
        @test right_x_total(pressure) ≈ 4.0

        # A load on one component leaves the others alone.
        sideways = elastic_problem(;
            test=ε,
            flux=stiffness,
            boundary_conditions=(
                NaturalBC(
                    :u;
                    on=:right,
                    quantity=ReferenceTraction(),
                    value=5.0,
                    components=2,
                ),
            ),
        )
        setup = KernelSetup(sideways, grid)
        residual, _ = assemble_dense(setup, Hamersley.ResidualOnly())
        @test sum(residual[1:2:end]) ≈ 0.0 atol = 1e-12
        @test sum(residual[2:2:end]) ≈ -10.0

        # A normal flux leaves the body, so it enters with a plus sign.
        T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
        conduction = ConstitutiveClosure(
            PlaceholderConstitutiveLaw(
                :conduction;
                inputs=(g=MaterialGradient(Temperature()),),
                outputs=(q=MaterialFlux(),),
            ),
            (g=ReferenceGradient(:T),),
        )
        heat = Problem(;
            fields=(T,),
            equations=(
                Equation(
                    :heat,
                    :T,
                    Term(Variation(Value(:T)), Value(:T), ReferenceVolume()),
                ),
            ),
            boundary_conditions=(
                NaturalBC(:T; on=:right, quantity=ReferenceNormalFlux(), value=3.0),
            ),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        heat_setup = KernelSetup(heat, grid)
        heat_residual, _ = assemble_dense(heat_setup, Hamersley.ResidualOnly())
        @test sum(heat_residual) ≈ 6.0

        # A Robin value has a physical coefficient: a positive one resists, whatever the
        # quantity. On a normal flux, Robin(h; reference = T_∞) loads q_n = h (T - T_∞),
        # which leaves the body when T > T_∞; at T = 0 it is -5 on an edge of length 2, and
        # its tangent is h times the boundary mass, which sums to h times the length.
        convective = Problem(;
            fields=(T,),
            equations=(
                Equation(
                    :heat,
                    :T,
                    Term(Variation(Value(:T)), Value(:T), ReferenceVolume()),
                ),
            ),
            boundary_conditions=(
                NaturalBC(
                    :T;
                    on=:right,
                    quantity=ReferenceNormalFlux(),
                    value=Robin(5.0; reference=1.0),
                ),
            ),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        bare_heat = Problem(;
            fields=(T,),
            equations=heat.equations,
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        mode = Hamersley.ResidualAndTangent()
        convective_residual, convective_tangent =
            assemble_dense(KernelSetup(convective, grid), mode)
        _, bare_heat_tangent = assemble_dense(KernelSetup(bare_heat, grid), mode)
        heat_slope = convective_tangent - bare_heat_tangent
        @test sum(convective_residual) ≈ -10.0
        @test heat_slope ≈ transpose(heat_slope)
        @test sum(heat_slope) ≈ 10.0

        # On a traction, Robin(k; reference = u_∞) loads t = -k (u - u_∞): an elastic
        # support pulling back towards u_∞, whose tangent is again k times the boundary
        # mass (so a uniform unit displacement along x sees k times the length).
        bare = elastic_problem(; test=ε, flux=stiffness)
        held = elastic_problem(;
            test=ε,
            flux=stiffness,
            boundary_conditions=(
                NaturalBC(
                    :u;
                    on=:right,
                    quantity=ReferenceTraction(),
                    value=Robin(4.0; reference=(0.1, 0.0)),
                ),
            ),
        )
        held_residual, held_tangent = assemble_dense(KernelSetup(held, grid), mode)
        _, bare_tangent = assemble_dense(KernelSetup(bare, grid), mode)
        support_slope = held_tangent - bare_tangent
        along_x = [isodd(j) ? 1.0 : 0.0 for j in eachindex(held_residual)]
        @test right_x_total(held) ≈ -0.8
        @test support_slope ≈ transpose(support_slope)
        @test transpose(along_x) * support_slope * along_x ≈ 8.0

        # A Robin support, t = -k (u - u_∞), has the tangent of its residual.
        support = elastic_problem(;
            test=ε,
            flux=stiffness,
            boundary_conditions=(
                NaturalBC(
                    :u;
                    on=:right,
                    quantity=ReferenceTraction(),
                    value=Robin(4.0; reference=(0.1, 0.0)),
                ),
            ),
        )
        support_setup = KernelSetup(support, grid)
        n = length(support_setup.state.iterate.solution)
        support_setup.state.iterate.solution .= [0.01j for j in 1:n]
        @test tangent_is_consistent(support_setup)
        @test kernels_are_typed(support_setup)
        @test kernels_are_typed(KernelSetup(pressure, grid))
        @test kernels_are_typed(KernelSetup(sideways, grid))
        @test kernels_are_typed(heat_setup)
    end

    @testset "Sign conventions" begin
        stiffness = output(ConstitutiveClosure(elastic, (ε=ε,)), :σ)
        conventions = (TensionPositive(), CompressionPositive())
        mode = Hamersley.ResidualAndTangent()
        loaded(condition, convention) = elastic_problem(;
            test=ε,
            flux=stiffness,
            boundary_conditions=(condition,),
            sign_convention=convention,
        )
        residual_of(problem; mesh=grid) =
            first(assemble_dense(KernelSetup(problem, mesh), Hamersley.ResidualOnly()))
        totals(residual) = (sum(residual[1:2:end]), sum(residual[2:2:end]))

        # A normal traction is measured along the outward normal under tension positive,
        # so it pulls the right edge (of length 2) to the right, and along the inward one
        # under compression positive, so it pushes it to the left. Loads act on the body,
        # so they enter the residual with a minus sign.
        normal_pull = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            components=Normal(),
            value=1.0,
        )
        pulled = residual_of(loaded(normal_pull, TensionPositive()))
        pushed = residual_of(loaded(normal_pull, CompressionPositive()))
        @test all(totals(pulled) .≈ (-2.0, 0.0))
        @test all(totals(pushed) .≈ (2.0, 0.0))

        # A pressure is compressive under both conventions, so it is the normal traction
        # of the opposite sign under tension positive, and the same number under
        # compression positive. A traction on the axes is the same under both.
        pressure = NaturalBC(:u; on=:right, quantity=ReferencePressure(), value=2.0)
        normal_of(value) = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            components=Normal(),
            value=value,
        )
        axial = NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.0))
        for convention in conventions
            @test all(totals(residual_of(loaded(pressure, convention))) .≈ (4.0, 0.0))
            @test all(totals(residual_of(loaded(axial, convention))) .≈ (-2.0, 0.0))
        end
        @test residual_of(loaded(pressure, TensionPositive())) ≈
            residual_of(loaded(normal_of(-2.0), TensionPositive()))
        @test residual_of(loaded(pressure, CompressionPositive())) ≈
            residual_of(loaded(normal_of(2.0), CompressionPositive()))

        # On an oblique face the normal traction lies along that face's normal. We turn
        # the square by 30°, so that the right edge has the normal (cos 30°, sin 30°).
        θ = π/6
        turned = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
        Ferrite.transform_coordinates!(
            turned,
            X -> Ferrite.Vec{2}((cos(θ)*X[1] - sin(θ)*X[2], sin(θ)*X[1] + cos(θ)*X[2])),
        )
        oblique = residual_of(loaded(normal_pull, TensionPositive()); mesh=turned)
        @test all(totals(oblique) .≈ (-2.0*cos(θ), -2.0*sin(θ)))

        # A normal flux leaves the body under tension positive and enters it under
        # compression positive. A Robin value converts only its offset: its coefficient
        # is physical, so at T = 0 it loads 5 (0 - 1) + 2 = -3 under the first and
        # 5 (0 - 1) - 2 = -7 under the second, with the same tangent under both.
        T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
        heat_problem(condition, convention) = Problem(;
            fields=(T,),
            equations=(
                Equation(
                    :heat,
                    :T,
                    Term(Variation(Value(:T)), Value(:T), ReferenceVolume()),
                ),
            ),
            boundary_conditions=(condition,),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
            sign_convention=convention,
        )
        flux = NaturalBC(:T; on=:right, quantity=ReferenceNormalFlux(), value=3.0)
        @test sum(residual_of(heat_problem(flux, TensionPositive()))) ≈ 6.0
        @test sum(residual_of(heat_problem(flux, CompressionPositive()))) ≈ -6.0
        convective = NaturalBC(
            :T;
            on=:right,
            quantity=ReferenceNormalFlux(),
            value=Robin(5.0; reference=1.0, offset=2.0),
        )
        tension_heat = assemble_dense(
            KernelSetup(heat_problem(convective, TensionPositive()), grid),
            mode,
        )
        compression_heat = assemble_dense(
            KernelSetup(heat_problem(convective, CompressionPositive()), grid),
            mode,
        )
        @test sum(tension_heat[1]) ≈ -6.0
        @test sum(compression_heat[1]) ≈ -14.0
        @test tension_heat[2] ≈ compression_heat[2]

        # Every load stays concretely typed, whichever convention converts it.
        for convention in conventions
            @test kernels_are_typed(KernelSetup(loaded(normal_pull, convention), grid))
            @test kernels_are_typed(KernelSetup(heat_problem(convective, convention), grid))
        end

        # A normal traction and a traction on every component claim the same component.
        @test has_issue(
            verification(
                elastic_problem(;
                    test=ε,
                    flux=stiffness,
                    boundary_conditions=(normal_pull, axial),
                ),
            ),
            "claimed by both a natural condition [normal component] and a natural " *
            "condition",
        )

        # The kernels refuse what a normal load cannot yet be: a pressure on the normal
        # component (a pressure already lies along the normal, on every component), a
        # load on components of the normal contraction, and a Robin value (a normal
        # spring is a NormalTangential coefficient on every component).
        refusal(condition) =
            try
                KernelSetup(loaded(condition, TensionPositive()), grid)
                nothing
            catch caught
                sprint(showerror, caught)
            end
        normal_pressure = NaturalBC(
            :u;
            on=:right,
            quantity=ReferencePressure(),
            components=Normal(),
            value=1.0,
        )
        normal_part = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            components=Normal(1),
            value=1.0,
        )
        normal_spring = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            components=Normal(),
            value=Robin(4.0),
        )
        @test occursin("a pressure on some components", refusal(normal_pressure))
        @test occursin("components of the normal contraction", refusal(normal_part))
        @test occursin("a Robin value on the normal component", refusal(normal_spring))
    end

    @testset "Shear loads" begin
        stiffness = output(ConstitutiveClosure(elastic, (ε=ε,)), :σ)
        sheared(condition; reduction=PlaneStrain(), convention=TensionPositive()) =
            elastic_problem(;
                test=ε,
                flux=stiffness,
                boundary_conditions=(condition,),
                reduction=reduction,
                sign_convention=convention,
            )
        residual_of(problem, mesh) =
            first(assemble_dense(KernelSetup(problem, mesh), Hamersley.ResidualOnly()))
        totals(residual, count) = ntuple(k -> sum(residual[k:count:end]), count)
        shear(on, value; direction=nothing) = NaturalBC(
            :u;
            on=on,
            quantity=ReferenceTraction(),
            components=Tangential(; direction=direction),
            value=value,
        )

        # On a face inclined in the x-z plane (the right face of a cube of side 2, turned
        # by 30° about y, so that its normal is (cos 30°, 0, -sin 30°)), a shear along
        # d = e_z loads along its projection onto the face, (sin 30°, 0, cos 30°), with
        # the magnitude it was given, over an area of 4. Loads enter with a minus sign,
        # and a shear is the same under both conventions.
        θ = π/6
        cube = Ferrite.generate_grid(Ferrite.Hexahedron, (1, 1, 1))
        Ferrite.transform_coordinates!(
            cube,
            X -> Ferrite.Vec{3}((
                cos(θ)*X[1] + sin(θ)*X[3],
                X[2],
                -sin(θ)*X[1] + cos(θ)*X[3],
            )),
        )
        upwards = shear(:right, 2.0; direction=(0.0, 0.0, 1.0))
        up_slope = (-8.0*sin(θ), 0.0, -8.0*cos(θ))
        for convention in (TensionPositive(), CompressionPositive())
            problem = sheared(upwards; reduction=NoReduction(), convention=convention)
            @test all(totals(residual_of(problem, cube), 3) .≈ up_slope)
        end
        cube_problem = sheared(upwards; reduction=NoReduction())
        @test kernels_are_typed(KernelSetup(cube_problem, cube))
        @test isempty(Hamersley.grid_issues(cube, cube_problem))

        # On a two-dimensional mesh a shear without a direction lies along the in-plane
        # tangent, the normal turned a quarter turn from the first mesh axis towards the
        # second: e_2 on the right edge, -e_1 on the top, -e_2 on the left and e_1 on the
        # bottom of a square of side 2.
        in_plane = Dict(
            :right => (0.0, -2.0),
            :top => (2.0, 0.0),
            :left => (0.0, 2.0),
            :bottom => (-2.0, 0.0),
        )
        for (edge, expected) in in_plane
            @test all(totals(residual_of(sheared(shear(edge, 1.0)), grid), 2) .≈ expected)
        end

        # The in-plane tangent is that of the user's normal, so under compression positive
        # (ν = -e_1 on the right edge) it is -e_2, right-handed about e_3; a shear with a
        # direction is the same under both conventions.
        reversed = sheared(shear(:right, 1.0); convention=CompressionPositive())
        @test all(totals(residual_of(reversed, grid), 2) .≈ (0.0, 2.0))
        directed(convention) = sheared(
            shear(:right, 1.0; direction=(0.0, 1.0, 0.0));
            convention=convention,
        )
        @test residual_of(directed(CompressionPositive()), grid) ≈
            residual_of(directed(TensionPositive()), grid)
        @test kernels_are_typed(KernelSetup(sheared(shear(:right, 1.0)), grid))

        # A direction in the plane gives the same shear, whatever its normal part.
        @test residual_of(sheared(shear(:right, 1.0; direction=(1.0, 1.0, 0.0))), grid) ≈
            residual_of(sheared(shear(:right, 1.0)), grid)

        # In axisymmetry the mesh axes are (r, z), so the tangent of the outer face is e_z
        # and that of the top face -e_r. On the annulus 1 ≤ r ≤ 3, -1 ≤ z ≤ 1, a unit
        # shear over the outer face (r = 3, height 2) totals 2π 3 2 = 12π along z, and
        # over the top face ∫ 2π r dr = 8π along -r; components are laid out as (r, z).
        annulus = Ferrite.generate_grid(
            Ferrite.Triangle,
            (2, 2),
            Ferrite.Vec{2}((1.0, -1.0)),
            Ferrite.Vec{2}((3.0, 1.0)),
        )
        axisymmetric(edge) = sheared(shear(edge, 1.0); reduction=Axisymmetric())
        @test all(totals(residual_of(axisymmetric(:right), annulus), 2) .≈ (0.0, -12.0π))
        @test all(totals(residual_of(axisymmetric(:top), annulus), 2) .≈ (8.0π, 0.0))

        # The grid check reports a direction parallel to the normal of a facet it loads,
        # since its projection onto the face has no direction.
        along_normal = sheared(shear(:right, 1.0; direction=(1.0, 0.0, 0.0)))
        @test any(contains("(nearly) parallel"), Hamersley.grid_issues(grid, along_normal))

        # A normal load and a shear on one face claim different components, but two
        # shears on one face claim the same ones, whatever their directions.
        normal_pull = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            components=Normal(),
            value=1.0,
        )
        verified(conditions...; reduction=PlaneStrain()) = verification(
            elastic_problem(;
                test=ε,
                flux=stiffness,
                boundary_conditions=conditions,
                reduction=reduction,
            ),
        )
        @test passed(verified(normal_pull, shear(:right, 1.0)))
        @test has_issue(
            verified(
                shear(:right, 1.0; direction=(0.0, 1.0, 0.0)),
                shear(:right, 1.0; direction=(1.0, 1.0, 0.0)),
            ),
            "claimed by both",
        )

        # The verification refuses what a tangential selection cannot be: a load without
        # a direction on a three-dimensional face (unless it is zero), a direction off the
        # plane of a two-dimensional mesh, any tangential load where facets have no
        # tangent, a direction on an essential condition, a direction of zero length, and
        # a value that is not a scalar.
        @test has_issue(
            verified(shear(:right, 1.0); reduction=NoReduction()),
            "without a direction",
        )
        @test passed(verified(shear(:right, 0.0); reduction=NoReduction()))
        @test has_issue(
            verified(shear(:right, 1.0; direction=(0.0, 1.0, 1.0))),
            "off the plane",
        )
        @test has_issue(
            verified(shear(:right, 1.0); reduction=UniaxialStrain()),
            "has none of",
        )
        @test has_issue(
            verified(
                EssentialBC(
                    :u;
                    on=:right,
                    components=Tangential(; direction=(0.0, 1.0, 0.0)),
                    value=0.0,
                ),
            ),
            "only a natural condition may have",
        )
        @test has_issue(
            verified(shear(:right, 1.0; direction=(0.0, 0.0, 0.0))),
            "zero length",
        )
        @test has_issue(verified(shear(:right, (1.0, 0.0))), "but needs")
        @test_throws ArgumentError Tangential(; direction=(0.0, 1.0))

        # The kernels refuse what a shear load cannot yet be: a pressure on tangential
        # components, and a Robin value (an isotropic shear spring is a
        # NormalTangential coefficient on every component).
        refusal(condition) =
            try
                KernelSetup(sheared(condition), grid)
                nothing
            catch caught
                sprint(showerror, caught)
            end
        tangential_pressure = NaturalBC(
            :u;
            on=:right,
            quantity=ReferencePressure(),
            components=Tangential(),
            value=1.0,
        )
        @test occursin("a pressure on some components", refusal(tangential_pressure))
        @test occursin(
            "a Robin value on the tangential components",
            refusal(shear(:right, Robin(4.0))),
        )
    end

    @testset "Normal and tangential supports" begin
        stiffness = output(ConstitutiveClosure(elastic, (ε=ε,)), :σ)
        mode = Hamersley.ResidualAndTangent()

        # A Robin value on a vector field has a reference and an offset on its components,
        # which default to zero here.
        support(c_n, c_t; reference=(0.0, 0.0), offset=(0.0, 0.0)) =
            Robin(NormalTangential(c_n, c_t); reference=reference, offset=offset)
        supported(value; convention=TensionPositive(), components=nothing) =
            elastic_problem(;
                test=ε,
                flux=stiffness,
                boundary_conditions=(
                    NaturalBC(
                        :u;
                        on=:right,
                        quantity=ReferenceTraction(),
                        components=components,
                        value=value,
                    ),
                ),
                sign_convention=convention,
            )
        moved(setup) = begin
            n = length(setup.state.iterate.solution)
            setup.state.iterate.solution .= [0.02 * sin(1.3j) for j in 1:n]
            setup
        end

        # On an oblique face (the right edge of the square turned by 30°, with normal
        # n = (cos 30°, sin 30°) and tangent t = (-sin 30°, cos 30°)), a support of
        # NormalTangential(4, 1) adds c_n = 4 along the normal and c_t = 1 across it to the
        # tangent, times the boundary mass, with no coupling between the two: a uniform
        # unit displacement along n sees 4 times the length of 2, and one along t sees 2.
        θ = π/6
        turned = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
        Ferrite.transform_coordinates!(
            turned,
            X -> Ferrite.Vec{2}((cos(θ)*X[1] - sin(θ)*X[2], sin(θ)*X[1] + cos(θ)*X[2])),
        )
        split = support(4.0, 1.0; reference=(0.1, 0.0))
        bare = elastic_problem(; test=ε, flux=stiffness)
        _, bare_tangent = assemble_dense(KernelSetup(bare, turned), mode)
        slopes = map((TensionPositive(), CompressionPositive())) do convention
            setup = KernelSetup(supported(split; convention=convention), turned)
            _, tangent = assemble_dense(setup, mode)
            tangent - bare_tangent
        end
        dof_count = Ferrite.ndofs(KernelSetup(bare, turned).dofhandler)
        uniform(a) = [isodd(j) ? a[1] : a[2] for j in 1:dof_count]
        along_n = uniform((cos(θ), sin(θ)))
        along_t = uniform((-sin(θ), cos(θ)))
        slope = first(slopes)
        @test slope ≈ transpose(slope)
        @test transpose(along_n) * slope * along_n ≈ 8.0
        @test transpose(along_t) * slope * along_t ≈ 2.0
        @test abs(transpose(along_n) * slope * along_t) < 1e-10

        # The split is not changed by the convention: its normal part pairs u · n with a
        # load along n, and its offset is a traction on the axes.
        @test slopes[1] ≈ slopes[2]
        with_offset = support(4.0, 1.0; offset=(0.5, -0.2))
        @test first(assemble_dense(KernelSetup(supported(with_offset), turned), mode)) ≈
            first(
                assemble_dense(
                    KernelSetup(
                        supported(with_offset; convention=CompressionPositive()),
                        turned,
                    ),
                    mode,
                ),
            )

        # Equal coefficients are a plain Robin value, at any iterate, and the tangent of a
        # split support is that of its residual.
        same = moved(KernelSetup(supported(support(3.0, 3.0)), turned))
        isotropic = Robin(3.0; reference=(0.0, 0.0), offset=(0.0, 0.0))
        plain = moved(KernelSetup(supported(isotropic), turned))
        same_residual, same_tangent = assemble_dense(same, mode)
        plain_residual, plain_tangent = assemble_dense(plain, mode)
        @test same_residual ≈ plain_residual
        @test same_tangent ≈ plain_tangent
        split_setup = moved(KernelSetup(supported(split), turned))
        @test tangent_is_consistent(split_setup)
        @test kernels_are_typed(split_setup)

        # A support that resists penetration only, NormalTangential(k, 0), lets the face
        # slide: it adds nothing across the normal.
        sliding = KernelSetup(supported(support(4.0, 0.0)), turned)
        _, sliding_tangent = assemble_dense(sliding, mode)
        @test abs(transpose(along_t) * (sliding_tangent - bare_tangent) * along_t) < 1e-10

        # The verification refuses a split coefficient where it cannot hold: on a scalar
        # trace, or on some components only. Strict mode reports a negative part.
        T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
        split_flux = Problem(;
            fields=(T,),
            equations=(
                Equation(
                    :heat,
                    :T,
                    Term(Variation(Value(:T)), Value(:T), ReferenceVolume()),
                ),
            ),
            boundary_conditions=(
                NaturalBC(
                    :T;
                    on=:right,
                    quantity=ReferenceNormalFlux(),
                    value=Robin(NormalTangential(1.0, 1.0)),
                ),
            ),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        @test has_issue(verification(split_flux), "has a NormalTangential coefficient")
        @test has_issue(
            verification(supported(Robin(NormalTangential(1.0, 1.0)); components=1)),
            "has a NormalTangential coefficient",
        )
        @test passed(verification(supported(split)))
        negative = elastic_problem(;
            test=ε,
            flux=stiffness,
            boundary_conditions=(
                NaturalBC(
                    :u;
                    on=:right,
                    quantity=ReferenceTraction(),
                    value=support(1.0, -1.0),
                ),
            ),
        )
        strict_negative = Problem(;
            fields=negative.fields,
            equations=negative.equations,
            boundary_conditions=Tuple(Hamersley.phase_conditions(negative, 1)),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
            strict_boundaries=true,
        )
        @test passed(verification(negative))
        @test has_issue(verification(strict_negative), "negative Robin coefficient")
    end

    @testset "Frames" begin
        stiffness = output(ConstitutiveClosure(elastic, (ε=ε,)), :σ)
        framed_problem(
            conditions...;
            reduction=PlaneStrain(),
            convention=TensionPositive(),
        ) = elastic_problem(;
                test=ε,
                flux=stiffness,
                boundary_conditions=conditions,
                reduction=reduction,
                sign_convention=convention,
            )
        residual_of(problem, mesh) =
            first(assemble_dense(KernelSetup(problem, mesh), Hamersley.ResidualOnly()))
        totals(residual, count) = ntuple(k -> sum(residual[k:count:end]), count)
        in_frame(on, frame, components, value) = NaturalBC(
            :u;
            on=on,
            quantity=ReferenceTraction(),
            components=FrameComponents(frame, components),
            value=value,
        )
        issues_of(problem, mesh) = Hamersley.grid_issues(mesh, problem)
        cube = Ferrite.generate_grid(Ferrite.Hexahedron, (1, 1, 1))

        # On the right face of the cube [-1, 1]^3 (N = e_1) the automatic frame is (e_1,
        # e_2, e_3), and on the top face (N = e_3) it is (e_3, e_1, e_2). Loads enter with
        # a minus sign over an area of 4. Under compression positive the frame is built on
        # the user's normal ν = -e_1, which keeps t_1 = e_2 and reverses t_2 = ν × t_1, so
        # that it is right-handed about ν: the first and third components flip.
        box(convention) = framed_problem(
            in_frame(:right, AutomaticFrame(), nothing, (1.0, 2.0, 3.0));
            reduction=NoReduction(),
            convention=convention,
        )
        pulled = totals(residual_of(box(TensionPositive()), cube), 3)
        pushed = totals(residual_of(box(CompressionPositive()), cube), 3)
        @test all(pulled .≈ (-4.0, -8.0, -12.0))
        @test all(pushed .≈ (4.0, -8.0, 12.0))
        on_top = framed_problem(
            in_frame(:top, AutomaticFrame(), 3, 1.0);
            reduction=NoReduction(),
        )
        @test all(totals(residual_of(on_top, cube), 3) .≈ (0.0, -4.0, 0.0))
        @test isempty(issues_of(box(TensionPositive()), cube))
        @test kernels_are_typed(KernelSetup(box(TensionPositive()), cube))

        # On the inclined face of the cube turned by 30° about y (N = (cos 30°, 0, -sin
        # 30°)), the automatic frame has t_1 = e_2 and t_2 = (sin 30°, 0, cos 30°), the
        # direction up the slope; a reference axis e_3 gives t_1 up the slope, and so does
        # a prescribed tangent of (sin 30°, 0, cos 30°).
        θ = π/6
        turned = Ferrite.generate_grid(Ferrite.Hexahedron, (1, 1, 1))
        Ferrite.transform_coordinates!(
            turned,
            X -> Ferrite.Vec{3}((
                cos(θ)*X[1] + sin(θ)*X[3],
                X[2],
                -sin(θ)*X[1] + cos(θ)*X[3],
            )),
        )
        up_slope = (-8.0*sin(θ), 0.0, -8.0*cos(θ))
        slope = (sin(θ), 0.0, cos(θ))
        sloped = (
            in_frame(:right, AutomaticFrame(), 3, 2.0),
            in_frame(:right, ReferenceAxisFrame((0.0, 0.0, 1.0)), 2, 2.0),
            in_frame(:right, PrescribedFrame((X, n) -> slope), 2, 2.0),
        )
        for condition in sloped
            problem = framed_problem(condition; reduction=NoReduction())
            @test all(totals(residual_of(problem, turned), 3) .≈ up_slope)
            @test isempty(issues_of(problem, turned))
        end
        prescribed = framed_problem(sloped[3]; reduction=NoReduction())
        @test kernels_are_typed(KernelSetup(prescribed, turned))

        # A cylindrical shell, 1.5 ≤ r ≤ 2.5 over a quarter turn, -1 ≤ z ≤ 1, whose inner
        # wall (the left face) faces the axis e_z like the wall of a tunnel. The
        # cylindrical frame has t_1 the circumferential direction under either convention
        # and t_2 = ν × t_1: under compression positive ν = e_r points into the ground and
        # the frame is (e_r, e_θ, e_z); under tension positive it is (-e_r, e_θ, -e_z).
        # Each of the four flat facets of the wall has an area of 2 × 3 sin(π/16).
        shell = Ferrite.generate_grid(Ferrite.Hexahedron, (1, 4, 1))
        Ferrite.transform_coordinates!(
            shell,
            X -> begin
                r = 2.0 + 0.5*X[1]
                φ = X[2]*π/4
                Ferrite.Vec{3}((r*cos(φ), r*sin(φ), X[3]))
            end,
        )
        tunnel = CylindricalFrame((0.0, 0.0, 1.0), (0.0, 0.0, 0.0))
        facet_area = 6.0*sin(π/16)
        axial(convention) = framed_problem(
            in_frame(:left, tunnel, 3, 1.0);
            reduction=NoReduction(),
            convention=convention,
        )
        downwards = (0.0, 0.0, 4.0*facet_area)
        upwards = (0.0, 0.0, -4.0*facet_area)
        @test all(totals(residual_of(axial(TensionPositive()), shell), 3) .≈ downwards)
        @test all(totals(residual_of(axial(CompressionPositive()), shell), 3) .≈ upwards)
        hoop = framed_problem(in_frame(:left, tunnel, 2, 1.0); reduction=NoReduction())
        around = -2.0*facet_area*(cos(π/16) + cos(3π/16))
        hoop_totals = totals(residual_of(hoop, shell), 3)
        @test abs(hoop_totals[1]) < 1e-10 && abs(hoop_totals[3]) < 1e-10
        @test hoop_totals[2] ≈ around
        @test isempty(issues_of(axial(CompressionPositive()), shell))
        @test kernels_are_typed(KernelSetup(axial(CompressionPositive()), shell))

        # The grid check reports a frame that gives no reliable tangent: an automatic frame
        # on a curved set, a cylindrical frame on a radial plane (the front face of the
        # shell), a reference axis parallel to a normal, a prescribed tangent that is not
        # three numbers, of unit length and normal to the facet, and, on a
        # two-dimensional mesh, a tangent off the plane. A condition on the normal
        # component alone needs no tangent.
        reported(condition, mesh; reduction=NoReduction()) =
            issues_of(framed_problem(condition; reduction=reduction), mesh)
        curved = reported(in_frame(:left, AutomaticFrame(), 2, 1.0), shell)
        @test any(contains("the normals of this set differ"), curved)
        @test isempty(reported(in_frame(:left, AutomaticFrame(), 1, 1.0), shell))
        radial = reported(in_frame(:front, tunnel, 2, 1.0), shell)
        @test any(contains("radial plane"), radial)
        along_x = ReferenceAxisFrame((1.0, 0.0, 0.0))
        parallel = reported(in_frame(:right, along_x, 2, 1.0), cube)
        @test any(contains("(nearly) parallel to the normal"), parallel)
        for (tangent, message) in (
            ((0.0, 2.0, 0.0), "not of unit length"),
            ((1.0, 0.0, 0.0), "not normal to the facet"),
            ((0.0, 1.0), "returns 2 number(s)"),
        )
            given = PrescribedFrame((X, n) -> tangent)
            bad = reported(in_frame(:right, given, 2, 1.0), cube)
            @test any(contains(message), bad)
        end
        off_plane = reported(
            in_frame(:right, ReferenceAxisFrame((0.0, 0.0, 1.0)), 2, 1.0),
            grid;
            reduction=PlaneStrain(),
        )
        @test any(contains("off the plane of the mesh"), off_plane)

        # On a two-dimensional mesh the automatic frame is (ν, t_1) with t_1 the in-plane
        # tangent of ν, and a field of two components has two frame components: on the
        # right edge of the square, (e_1, e_2) over a length of 2 under tension positive,
        # and (-e_1, -e_2) under compression positive, both right-handed about e_3. In
        # axisymmetry the outer face of the annulus 1 ≤ r ≤ 3 has t_1 = e_z, over an area
        # of 2π 3 2 = 12π.
        flat(convention) = framed_problem(
            in_frame(:right, AutomaticFrame(), nothing, (1.0, 2.0));
            convention=convention,
        )
        @test all(totals(residual_of(flat(TensionPositive()), grid), 2) .≈ (-2.0, -4.0))
        @test all(totals(residual_of(flat(CompressionPositive()), grid), 2) .≈ (2.0, 4.0))
        annulus = Ferrite.generate_grid(
            Ferrite.Triangle,
            (2, 2),
            Ferrite.Vec{2}((1.0, -1.0)),
            Ferrite.Vec{2}((3.0, 1.0)),
        )
        outer = framed_problem(
            in_frame(:right, AutomaticFrame(), 2, 1.0);
            reduction=Axisymmetric(),
        )
        @test all(totals(residual_of(outer, annulus), 2) .≈ (0.0, -12.0π))

        # In a uniform simple shear, σ = τ (e_1 ⊗ e_2 + e_2 ⊗ e_1), under tension positive,
        # the traction on opposite faces is opposite, while the automatic frames of
        # opposite faces share t_1 and have opposite t_2 = N × t_1: the t_1 component of
        # the traction changes sign between opposite faces, and the t_2 component keeps it.
        τ = 1.5
        σ = Ferrite.Tensor{2,3}((0.0, τ, 0.0, τ, 0.0, 0.0, 0.0, 0.0, 0.0))
        frame_components(n) = begin
            t_1 = Hamersley.cyclic_tangent(n)
            t = Ferrite.dot(σ, n)
            t_2 = Ferrite.:×(n, t_1)
            (Ferrite.dot(t, n), Ferrite.dot(t, t_1), Ferrite.dot(t, t_2))
        end
        e(k) = Ferrite.Vec{3}(j -> j == k ? 1.0 : 0.0)
        @test all(frame_components(e(1)) .≈ (0.0, τ, 0.0))
        @test all(frame_components(-e(1)) .≈ (0.0, -τ, 0.0))
        @test all(frame_components(e(2)) .≈ (0.0, 0.0, τ))
        @test all(frame_components(-e(2)) .≈ (0.0, 0.0, τ))

        # Frame components overlap a normal or tangential selection, or another frame's,
        # as their components do; what is left when a later condition takes some over
        # stays in the frame.
        verified(conditions...) = verification(framed_problem(conditions...))
        sliding = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            components=Tangential(),
            value=1.0,
        )
        @test passed(verified(in_frame(:right, AutomaticFrame(), 1, 1.0), sliding))
        normal_pull = NaturalBC(
            :u;
            on=:right,
            quantity=ReferenceTraction(),
            components=Normal(),
            value=1.0,
        )
        @test has_issue(
            verified(in_frame(:right, AutomaticFrame(), (1, 2), (1.0, 1.0)), normal_pull),
            "claimed by both",
        )
        other = ReferenceAxisFrame((0.0, 1.0, 0.0))
        @test has_issue(
            verified(
                in_frame(:right, AutomaticFrame(), 2, 1.0),
                in_frame(:right, other, 2, 1.0),
            ),
            "claimed by both",
        )
        @test passed(
            verified(
                in_frame(:right, AutomaticFrame(), 1, 1.0),
                in_frame(:right, other, 2, 1.0),
            ),
        )
        f = AutomaticFrame()
        remove = Hamersley.remove_components
        @test remove(FrameComponents(f), Normal()) ==
            FrameComponents(f, Hamersley.AllComponentsExcept((1,)))
        @test remove(FrameComponents(f, (1, 2)), FrameComponents(f, 1)) ==
            FrameComponents(f, 2)
        @test remove(FrameComponents(f, (1, 2)), Tangential()) == FrameComponents(f, 1)
        @test remove(FrameComponents(f, (1, 2)), FrameComponents(other, 1)) ==
            FrameComponents(f, (1, 2))
        @test remove(Normal(), FrameComponents(f, (1, 3))) === nothing
        @test remove(Tangential(), FrameComponents(f)) === nothing
        @test remove(Tangential(), FrameComponents(f, 2)) == Tangential()
        @test Hamersley.selection_label(FrameComponents(f, (2, 3))) ==
            " [components 2, 3 in AutomaticFrame()]"
        @test Hamersley.selection_label(FrameComponents(f)) ==
            " [every component in AutomaticFrame()]"

        # The verification refuses frame components where they cannot be used: beyond the
        # field's components, in an essential condition, on a pressure, numbered above
        # three, and in a frame whose axis has no length; a frame within a frame, and an
        # axis that is not three numbers, are refused at once.
        @test has_issue(
            verified(in_frame(:right, AutomaticFrame(), 3, 1.0)),
            "selects frame component(s) 3, but field u has 2 component(s)",
        )
        @test has_issue(
            verified(
                EssentialBC(:u; on=:right, components=FrameComponents(f, 2), value=0.0),
            ),
            "in which essential conditions",
        )
        @test has_issue(
            verified(
                NaturalBC(
                    :u;
                    on=:right,
                    quantity=ReferencePressure(),
                    components=FrameComponents(f, 1),
                    value=1.0,
                ),
            ),
            "only the value of a vector field loaded by a traction",
        )
        @test has_issue(
            verified(in_frame(:right, AutomaticFrame(), 4, 1.0)),
            "numbered above three",
        )
        @test has_issue(
            verified(in_frame(:right, ReferenceAxisFrame((0.0, 0.0, 0.0)), 2, 1.0)),
            "frame axis of zero length",
        )
        @test_throws ArgumentError FrameComponents(f, Normal())
        @test_throws ArgumentError ReferenceAxisFrame((1.0, 0.0))
        @test_throws ArgumentError CylindricalFrame((0.0, 0.0, 1.0), (0.0, 0.0))

        # The kernels refuse a Robin value on frame components: a coefficient diagonal in a
        # frame is not yet built.
        refusal =
            try
                KernelSetup(
                    framed_problem(
                        in_frame(
                            :right,
                            f,
                            nothing,
                            Robin(1.0; reference=(0.0, 0.0), offset=(0.0, 0.0)),
                        ),
                    ),
                    grid,
                )
                ""
            catch caught
                sprint(showerror, caught)
            end
        @test occursin("a Robin value on frame components", refusal)
    end

    @testset "Laws with state" begin
        counting = ConstitutiveClosure(CountingElasticity(elastic), (ε=ε,))
        problem = elastic_problem(; test=ε, flux=output(counting, :σ))
        setup = KernelSetup(problem, grid)
        key = only(keys(setup.state.history.constitutive_law_states))

        # Each evaluation starts from t_n and writes only the iterate.
        assemble_dense(setup, Hamersley.ResidualOnly())
        assemble_dense(setup, Hamersley.ResidualOnly())
        @test all(
            s -> s.evaluations == 1,
            Hamersley.iterate_constitutive_law_state(setup.state, key)
        )
        @test all(
            s -> s.evaluations == 0,
            Hamersley.history_constitutive_law_state(setup.state, key)
        )
        @test kernels_are_typed(setup)

        # Once committed, the next step starts from there.
        Hamersley.commit!(setup.state, setup.step)
        next = TimeStep(t_n=0.1, dt=0.1)
        Hamersley.begin_step!(setup.state, next)
        next_setup =
            KernelSetup(problem, setup.dofhandler, setup.state, setup.kernels, next)
        assemble_dense(next_setup, Hamersley.ResidualOnly())
        @test all(
            s -> s.evaluations == 2,
            Hamersley.iterate_constitutive_law_state(setup.state, key)
        )
    end

    @testset "Laws reading laws, and classes of cells" begin
        # A law that reads another law's output: the stress scaled by 2.5.
        stress = output(ConstitutiveClosure(elastic, (ε=ε,)), :σ)
        scaled = output(ConstitutiveClosure(Scale(2.5), (σ=stress,)), :s)
        _, plain = assemble_dense(
            KernelSetup(elastic_problem(; test=ε, flux=stress), grid),
            Hamersley.TangentOnly(),
        )
        chained_setup = KernelSetup(elastic_problem(; test=ε, flux=scaled), grid)
        _, chained = assemble_dense(chained_setup, Hamersley.TangentOnly())
        @test chained ≈ 2.5 * plain
        @test length(only(chained_setup.kernels).laws) == 2
        @test kernels_are_typed(chained_setup)

        # A term restricted to a cell set splits its group into two classes of cells,
        # and the whole is the sum of its parts.
        restricted_grid = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
        Ferrite.addcellset!(restricted_grid, "left", x -> x[1] <= 0.0)
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
        everywhere = Term(Variation(ε), stress, ReferenceVolume())
        on_left = Term(Variation(ε), scaled, ReferenceVolume(); on=:left)
        problem_of(terms...) = Problem(;
            fields=(u,),
            equations=(Equation(:momentum, :u, terms...),),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        both = KernelSetup(problem_of(everywhere, on_left), restricted_grid)
        @test length(both.kernels) == 2
        @test sort([length(kernel.terms) for kernel in both.kernels]) == [1, 2]
        _, whole = assemble_dense(both, Hamersley.TangentOnly())
        _, first_part = assemble_dense(
            KernelSetup(problem_of(everywhere), restricted_grid),
            Hamersley.TangentOnly(),
        )
        _, second_part = assemble_dense(
            KernelSetup(problem_of(on_left), restricted_grid),
            Hamersley.TangentOnly(),
        )
        @test whole ≈ first_part + second_part
        @test kernels_are_typed(both)
    end

    @testset "Several fields" begin
        # A displacement with an elastic term, and a scalar with only a storage term. Every
        # kernel holds both fields, so gathering their coefficients must neither allocate
        # nor mix them up.
        stress = output(ConstitutiveClosure(elastic, (ε=ε,)), :σ)
        u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
        p = Field(:p, ScalarField(), Lagrange, 1; represents=Pressure())
        storage_problem(flux; time_integration=(;)) = Problem(;
            fields=(u, p),
            equations=(
                Equation(:momentum, :u, Term(Variation(ε), stress, ReferenceVolume())),
                Equation(:storage, :p, Term(Variation(Value(:p)), flux, ReferenceVolume())),
            ),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
            time_integration=time_integration,
        )
        setup = KernelSetup(storage_problem(Value(:p)), grid)
        @test kernels_are_typed(setup)

        # The problem is linear and carries no loads, so its residual is its tangent times
        # the iterate, whatever the coefficients of either field.
        n = length(setup.state.iterate.solution)
        setup.state.iterate.solution .= [sin(3.0k) for k in 1:n]
        residual, tangent = assemble_dense(setup, Hamersley.ResidualAndTangent())
        @test residual ≈ tangent * setup.state.iterate.solution

        # Storing the rate of the scalar makes its kernel read the field's history too.
        rate_setup = KernelSetup(
            storage_problem(Rate(Value(:p)); time_integration=(p=BackwardEuler(),)),
            grid,
        )
        @test any(kernel -> kernel.reads_history, rate_setup.kernels)
        @test tangent_is_consistent(rate_setup)
        @test kernels_are_typed(rate_setup)
    end

    @testset "Parameters that vary through the body" begin
        # The library laws declare the parameters that may vary, and a copy with some of
        # them replaced keeps the law's type (an integer is converted to the type held).
        neo_hookean = NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0)
        @test Hamersley.constitutive_law_parameters(neo_hookean) ==
            (shear_modulus=1.0, first_lame_parameter=2.0)
        stiffer = Hamersley.with_parameters(neo_hookean, (shear_modulus=3,))
        @test stiffer isa typeof(neo_hookean)
        @test (stiffer.μ, stiffer.λ) == (3.0, 2.0)
        dense = NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0, density=3.0)
        @test Hamersley.constitutive_law_parameters(dense) ==
            (shear_modulus=1.0, first_lame_parameter=2.0, density=3.0)

        # A shear modulus G(X) = 1 + X₁², integrated at three points per triangle, against
        # the same stiffness written directly with Ferrite, with C evaluated at each point.
        G_of(X) = 1.0 + X[1]^2
        graded = ConstitutiveClosure(
            elastic,
            (ε=ε,);
            parameters=(shear_modulus=SpatiallyVarying(G_of),),
        )
        graded_problem = Problem(;
            fields=(Field(:u, VectorField(), Lagrange, 1; represents=Displacement()),),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(
                        Variation(ε),
                        output(graded, :σ),
                        ReferenceVolume();
                        quadrature=2,
                    ),
                ),
            ),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        @test passed(verification(graded_problem))
        setup = KernelSetup(graded_problem, grid)
        _, tangent = assemble_dense(setup, Hamersley.TangentOnly())
        n = Ferrite.ndofs(setup.dofhandler)
        cellvalues = Ferrite.CellValues(
            Ferrite.QuadratureRule{Ferrite.RefTriangle}(2),
            Lagrange{Ferrite.RefTriangle,1}()^2,
        )
        stiffness = zeros(n, n)
        for cell in Ferrite.CellIterator(setup.dofhandler)
            Ferrite.reinit!(cellvalues, cell)
            dofs = Ferrite.celldofs(cell)
            for q in 1:Ferrite.getnquadpoints(cellvalues)
                X = Ferrite.spatial_coordinate(cellvalues, q, Ferrite.getcoordinates(cell))
                local_law =
                    IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=G_of(X))
                C_X = in_plane(Hamersley.elasticity_tensor(local_law))
                dΩ = Ferrite.getdetJdV(cellvalues, q)
                for i in 1:6, j in 1:6
                    δε = Ferrite.shape_symmetric_gradient(cellvalues, q, i)
                    Δε = Ferrite.shape_symmetric_gradient(cellvalues, q, j)
                    stiffness[dofs[i], dofs[j]] += (δε ⊡ C_X ⊡ Δε) * dΩ
                end
            end
        end
        @test tangent ≈ stiffness
        @test kernels_are_typed(setup)

        # Automatically, a parameter given as a function of position adds one to the
        # degree: the strain of linear triangles is constant, so the stiffness becomes
        # degree 1.
        automatic(binding) = Term(Variation(ε), output(binding, :σ), ReferenceVolume())
        uniform = ConstitutiveClosure(elastic, (ε=ε,))
        degree_of(binding) = Hamersley.term_degree(
            automatic(binding),
            elastic_problem(; test=ε, flux=output(binding, :σ)),
            Ferrite.RefTriangle,
        )
        @test degree_of(uniform) == 0
        @test degree_of(graded) == 1

        # A modulus that jumps across x = 0 is the same as two materials on two cell sets.
        split_grid = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
        Ferrite.addcellset!(split_grid, "left", x -> x[1] <= 0.0)
        Ferrite.addcellset!(split_grid, "right", x -> x[1] >= 0.0)
        stiff = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=3.0)
        jump = ConstitutiveClosure(
            elastic,
            (ε=ε,);
            parameters=(shear_modulus=SpatiallyVarying(X -> X[1] < 0.0 ? 1.0 : 3.0),),
        )
        two_materials = Problem(;
            fields=(Field(:u, VectorField(), Lagrange, 1; represents=Displacement()),),
            equations=(
                Equation(
                    :momentum,
                    :u,
                    Term(Variation(ε), output(uniform, :σ), ReferenceVolume(); on=:left),
                    Term(
                        Variation(ε),
                        output(ConstitutiveClosure(stiff, (ε=ε,)), :σ),
                        ReferenceVolume();
                        on=:right,
                    ),
                ),
            ),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        jump_problem = elastic_problem(; test=ε, flux=output(jump, :σ))
        jump_setup = KernelSetup(jump_problem, split_grid)
        regions_setup = KernelSetup(two_materials, split_grid)
        n = length(jump_setup.state.iterate.solution)
        for each_setup in (jump_setup, regions_setup)
            each_setup.state.iterate.solution .= [0.01 * sin(1.3j) for j in 1:n]
        end
        mode = Hamersley.ResidualAndTangent()
        @test all(assemble_dense(jump_setup, mode) .≈ assemble_dense(regions_setup, mode))

        # A neo-Hookean body with a graded shear modulus: the tangent is still that of the
        # residual, since a parameter does not depend on the unknowns.
        F = DeformationGradient(:u)
        graded_rubber = ConstitutiveClosure(
            neo_hookean,
            (F=F,);
            parameters=(shear_modulus=SpatiallyVarying(X -> 1.0 + 0.5 * X[1]),),
        )
        rubber_setup = KernelSetup(
            elastic_problem(;
                test=F,
                flux=output(graded_rubber, :P),
                kinematics=FiniteStrain(motion=:u),
            ),
            grid,
        )
        n = length(rubber_setup.state.iterate.solution)
        rubber_setup.state.iterate.solution .= [0.05 * sin(1.7j) for j in 1:n]
        @test tangent_is_consistent(rubber_setup)
        @test kernels_are_typed(rubber_setup)

        # A parameter of (X, t) is evaluated at the end of the step: from t_n = 0 over
        # Δt = 0.1, g = 1 + t is 1.1.
        ageing = ConstitutiveClosure(
            elastic,
            (ε=ε,);
            parameters=(shear_modulus=Prescribed((X, t) -> 1.0 + t),),
        )
        aged = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.1)
        _, ageing_tangent = assemble_dense(
            KernelSetup(elastic_problem(; test=ε, flux=output(ageing, :σ)), grid),
            Hamersley.TangentOnly(),
        )
        _, aged_tangent = assemble_dense(
            KernelSetup(
                elastic_problem(;
                    test=ε,
                    flux=output(ConstitutiveClosure(aged, (ε=ε,)), :σ),
                ),
                grid,
            ),
            Hamersley.TangentOnly(),
        )
        @test ageing_tangent ≈ aged_tangent

        # A parameter the law does not let vary, or one that depends on the unknowns, is
        # reported by the verification and refused when the kernel is built.
        misnamed = ConstitutiveClosure(
            elastic,
            (ε=ε,);
            parameters=(youngs_modulus=SpatiallyVarying(X -> 1.0),),
        )
        misnamed_problem = elastic_problem(; test=ε, flux=output(misnamed, :σ))
        report = verification(misnamed_problem)
        @test !passed(report)
        @test any(
            contains(
                "has no parameter youngs_modulus that may vary, please choose from: " *
                    "bulk_modulus, shear_modulus",
            ),
            Hamersley.issue_messages(report),
        )
        dofhandler = Hamersley.build_dofhandler(misnamed_problem, grid)
        state = Hamersley.StepState(misnamed_problem, grid; dofhandler=dofhandler)
        @test_throws ArgumentError Hamersley.group_kernels(
            misnamed_problem,
            state,
            dofhandler,
        )
        following = ConstitutiveClosure(
            elastic,
            (ε=ε,);
            parameters=(
                shear_modulus=Prescribed((X, x, t) -> 1.0; current_position=true),
            ),
        )
        @test any(
            contains("depends on the current position"),
            Hamersley.binding_issues(following, ()),
        )

        # The report names the parameters that vary.
        @test Hamersley.binding_label(graded) ==
            "IsotropicLinearElasticity (varying shear_modulus)"
    end

    @testset "Materials in regions, and their initial state" begin
        regions_grid = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
        Ferrite.addcellset!(regions_grid, "left", x -> x[1] <= 0.0)
        Ferrite.addcellset!(regions_grid, "right", x -> x[1] >= 0.0)
        Ferrite.addcellset!(regions_grid, "lower", x -> x[2] <= 0.0)
        left_cells = length(Ferrite.getcellset(regions_grid, "left"))
        momentum(terms...) = Problem(;
            fields=(Field(:u, VectorField(), Lagrange, 1; represents=Displacement()),),
            equations=(Equation(:momentum, :u, terms...),),
            kinematics=SmallStrain(),
            reduction=PlaneStrain(),
        )
        on(binding, region) =
            Term(Variation(ε), output(binding, :σ), ReferenceVolume(); on=region)

        # A law with state on the left and a stateless one on the right share a group,
        # but the state is stored only at the left's points (one per triangle), and every
        # stored state is the one its own point updates.
        counting = ConstitutiveClosure(CountingElasticity(elastic), (ε=ε,); name=:soil)
        plain = ConstitutiveClosure(elastic, (ε=ε,); name=:rock)
        two_regions = momentum(on(counting, :left), on(plain, :right))
        setup = KernelSetup(two_regions, regions_grid)
        @test length(setup.state.groups) == 1
        key = only(keys(setup.state.history.constitutive_law_states))
        @test length(Hamersley.history_constitutive_law_state(setup.state, key)) ==
            left_cells
        assemble_dense(setup, Hamersley.ResidualOnly())
        @test all(
            s -> s.evaluations == 1,
            Hamersley.iterate_constitutive_law_state(setup.state, key)
        )
        @test kernels_are_typed(setup)

        # An initial state that varies with depth is evaluated at each point, converted to
        # the type of the law's own (an integer count here), and evolves from there.
        layered = ConstitutiveClosure(
            CountingElasticity(elastic),
            (ε=ε,);
            initial_state=(evaluations=SpatiallyVarying(X -> X[2] < 0.0 ? 10.0 : 20.0),),
        )
        layered_setup = KernelSetup(
            elastic_problem(; test=ε, flux=output(layered, :σ)),
            regions_grid,
        )
        layered_key = only(keys(layered_setup.state.history.constitutive_law_states))
        initial = Hamersley.history_constitutive_law_state(layered_setup.state, layered_key)
        positions = Hamersley.point_positions(
            only(layered_setup.state.groups),
            layered_setup.state.state_points[layered_key],
            regions_grid,
        )
        @test eltype(initial) == typeof((evaluations=0,))
        @test [s.evaluations for s in initial] == [X[2] < 0.0 ? 10 : 20 for X in positions]
        @test sort(unique([s.evaluations for s in initial])) == [10, 20]
        assemble_dense(layered_setup, Hamersley.ResidualOnly())
        evolved = Hamersley.iterate_constitutive_law_state(layered_setup.state, layered_key)
        @test [s.evaluations for s in evolved] == [s.evaluations + 1 for s in initial]

        # Initial values for a variable the law does not have, or for a law without state,
        # are reported; the label names what varies.
        misnamed = ConstitutiveClosure(
            CountingElasticity(elastic),
            (ε=ε,);
            initial_state=(porosity=SpatiallyVarying(X -> 0.3),),
        )
        @test any(
            contains("has no state variable porosity, please choose from: evaluations"),
            Hamersley.binding_issues(misnamed, ()),
        )
        stateless = ConstitutiveClosure(elastic, (ε=ε,); initial_state=(evaluations=1,))
        @test any(
            contains("has no internal state"),
            Hamersley.binding_issues(stateless, ()),
        )
        @test Hamersley.binding_label(layered) ==
            "CountingElasticity (varying initial evaluations)"
        @test Hamersley.binding_label(counting) == "soil: CountingElasticity"

        # Both gaps and overlapping material assignments are errors.
        @test isempty(Hamersley.grid_issues(regions_grid, two_regions))
        gap = momentum(on(plain, :left))
        @test any(
            contains("equation momentum has no volume term on 4 cell(s)"),
            Hamersley.grid_issues(regions_grid, gap),
        )
        @test_throws ArgumentError Hamersley.validate_grid(regions_grid, gap)
        overlapping = momentum(on(counting, :left), on(plain, :right), on(plain, :lower))
        @test isempty(Hamersley.region_overlaps(regions_grid, two_regions))
        overlaps = Hamersley.region_overlaps(regions_grid, overlapping)
        @test length(overlaps) == 2
        @test any(contains("shared by left and lower"), overlaps)
        @test Hamersley.grid_issues(regions_grid, overlapping) == overlaps
        @test_throws ArgumentError Hamersley.validate_grid(regions_grid, overlapping)

        for region in (:left, nothing)
            duplicate = momentum(on(counting, nothing), on(plain, region))
            shared = isnothing(region) ? Ferrite.getncells(regions_grid) : left_cells
            issue = only(Hamersley.grid_issues(regions_grid, duplicate))
            @test contains(issue, "$shared cell(s) shared by the whole grid")
            @test_throws ArgumentError Hamersley.validate_grid(regions_grid, duplicate)
        end
    end

    @testset "What cannot yet be evaluated" begin
        # A test side whose variation depends on the solution.
        E = GreenLagrangeStrain(:u)
        material = PlaceholderConstitutiveLaw(
            :saint_venant;
            inputs=(E=GreenLagrangeStrainTensor(),),
            outputs=(S=SecondPiolaStress(),),
        )
        nonlinear_test = elastic_problem(;
            test=E,
            flux=output(ConstitutiveClosure(material, (E=E,)), :S),
            kinematics=FiniteStrain(motion=:u),
        )
        dofhandler = Hamersley.build_dofhandler(nonlinear_test, grid)
        state = Hamersley.StepState(nonlinear_test, grid; dofhandler=dofhandler)
        error = try
            Hamersley.group_kernels(nonlinear_test, state, dofhandler)
            nothing
        catch caught
            caught
        end
        @test error isa NotYetImplemented
        @test occursin("a test side GreenLagrangeStrain(:u)", sprint(showerror, error))
        @test occursin("a GreenLagrangeStrain vertex", sprint(showerror, error))
        @test occursin("momentum, term 1", sprint(showerror, error))
    end
end
