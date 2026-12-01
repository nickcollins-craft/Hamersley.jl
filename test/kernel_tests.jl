#=
Tests of the element kernels: the residual and tangent they produce, against hand-written
Ferrite assembly and against finite differences of the residual; the sign of the loads of
natural conditions; laws with state; and the refusal of vertices that cannot yet be
evaluated.
=#


using Ferrite: ⊡, ⋅


"""
    CountingElasticity(law)

Isotropic linear elasticity that also counts, in its state, how many times it has been
evaluated since the start of the analysis: a law whose new state depends on its state at
``t_n``.
"""
struct CountingElasticity{L} <: Hamersley.AbstractLaw
    elastic::L
end

Hamersley.law_inputs(::CountingElasticity) = (ε=InfinitesimalStrainTensor(),)
Hamersley.law_outputs(::CountingElasticity) = (σ=CauchyStress(),)
Hamersley.initial_state(::CountingElasticity) = (evaluations=0,)

# The step is left untyped on purpose: a law's own method must not be ambiguous with the
# fallback, whichever way it is written.
function Hamersley.constitutive_update(law::CountingElasticity, inputs, state_n, step)
    outputs, tangents, _ = Hamersley.constitutive_update(law.elastic, inputs, nothing, step)
    return outputs, tangents, (evaluations=state_n.evaluations + 1,)
end


"""
    Scale(c)

A law that reads another law's output: ``s = c σ``.
"""
struct Scale <: Hamersley.AbstractLaw
    c::Float64
end

Hamersley.law_inputs(::Scale) = (σ=CauchyStress(),)
Hamersley.law_outputs(::Scale) = (s=CauchyStress(),)
Hamersley.constitutive_update(law::Scale, inputs, state_n, step) =
    ((s=law.c * inputs.σ,), (s=(σ=law.c,),), nothing)


"""
    KernelSetup(problem, grid; step = TimeStep(t_n = 0.0, dt = 0.1))

A problem on a grid with its degree-of-freedom handler, state and kernels, at the start of
`step`.
"""
struct KernelSetup
    problem::Problem
    dofhandler::Ferrite.DofHandler
    state::Hamersley.StepState
    kernels::Vector
    step::TimeStep
end

function KernelSetup(problem, grid; step=TimeStep(t_n=0.0, dt=0.1))
    dofhandler = Hamersley.build_dofhandler(problem, grid)
    state = Hamersley.StepState(problem, grid; dofhandler=dofhandler)
    kernels = Hamersley.group_kernels(problem, state, dofhandler)
    Hamersley.begin_step!(state, step)
    return KernelSetup(problem, dofhandler, state, kernels, step)
end


"""
    assemble_dense(setup, mode)

Return the global residual and tangent (dense) of `setup` in its current iterate, assembled
serially from the element kernels.
"""
function assemble_dense(setup::KernelSetup, mode)
    n = Ferrite.ndofs(setup.dofhandler)
    residual, tangent = zeros(n), zeros(n, n)
    for kernel in setup.kernels
        scratch = Hamersley.create_scratch(kernel)
        for entity in kernel.entities
            state, step = setup.state, setup.step
            Hamersley.element_kernel!(scratch, mode, kernel, entity, state, step)
            residual[scratch.dofs] .+= scratch.residual
            tangent[scratch.dofs, scratch.dofs] .+= scratch.tangent
        end
    end
    return residual, tangent
end


"""
    kernels_are_typed(setup)

Return `true` when every kernel of `setup` is inferred, and allocates nothing, on each
cell (or facet) of its class: the evaluation is specialised on the lowered graph.
"""
function kernels_are_typed(setup::KernelSetup)
    mode = Hamersley.ResidualAndTangent()
    for kernel in setup.kernels
        scratch = Hamersley.create_scratch(kernel)
        entity = first(kernel.entities)
        state, step = setup.state, setup.step
        Hamersley.element_kernel!(scratch, mode, kernel, entity, state, step)
        inferred = try
            @inferred Hamersley.element_kernel!(scratch, mode, kernel, entity, state, step)
            true
        catch
            false
        end
        bytes = @allocated Hamersley.element_kernel!(
            scratch,
            mode,
            kernel,
            entity,
            state,
            step,
        )
        if !inferred || bytes != 0
            @info "kernel not typed" kernel.labels inferred bytes
            return false
        end
    end
    return true
end


"""
    finite_difference_tangent(setup; h = 1e-6)

Return the tangent of `setup` at its current iterate by central differences of the
residual.
"""
function finite_difference_tangent(setup::KernelSetup; h=1e-6)
    solution = setup.state.iterate.solution
    n = length(solution)
    tangent = zeros(n, n)
    for k in 1:n
        original = solution[k]
        solution[k] = original + h
        plus, _ = assemble_dense(setup, Hamersley.ResidualOnly())
        solution[k] = original - h
        minus, _ = assemble_dense(setup, Hamersley.ResidualOnly())
        solution[k] = original
        tangent[:, k] = (plus - minus) / (2h)
    end
    return tangent
end


"""
    tangent_is_consistent(setup)

Return `true` when the assembled tangent of `setup` agrees with central differences of its
residual.
"""
function tangent_is_consistent(setup::KernelSetup)
    _, tangent = assemble_dense(setup, Hamersley.ResidualAndTangent())
    difference = finite_difference_tangent(setup)
    return isapprox(tangent, difference; atol=1e-6 * max(1.0, maximum(abs, tangent)))
end


"""
    elastic_problem(; flux, test, extra_terms = (), boundary_conditions = (),
                    kinematics = SmallStrain(), time_integration = (;))

A single-field displacement problem on linear elements whose momentum equation pairs
`test` with `flux`, plus `extra_terms`.
"""
function elastic_problem(;
    flux,
    test,
    extra_terms=(),
    boundary_conditions=(),
    kinematics=SmallStrain(),
    time_integration=(;),
    order=1,
)
    u = Field(:u, VectorField(), Lagrange, order)
    return Problem(;
        fields=(u,),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(Variation(test), flux, ReferenceVolume()),
                extra_terms...,
            ),
        ),
        boundary_conditions=boundary_conditions,
        kinematics=kinematics,
        time_integration=time_integration,
    )
end


@testset "Element kernels" begin
    grid = Ferrite.generate_grid(Ferrite.Triangle, (2, 2))
    ε = InfinitesimalStrain(:u)
    elastic = IsotropicLinearElasticity(first_lame_parameter=1.0, shear_modulus=1.0)
    C = Hamersley.elasticity_tensor(elastic, zero(Ferrite.SymmetricTensor{2,2}))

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
        newmark = Newmark(beta = 1/4, gamma = 1/2)
        inertia = Constitutive(LinearInertia(density=3.0), (a=Rate(Value(:u); order=2),))
        problem = elastic_problem(;
            test=ε,
            flux=output(Constitutive(elastic, (ε=ε,)), :σ),
            extra_terms=(
                Term(Variation(Value(:u)), output(inertia, :f), ReferenceVolume()),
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
    end

    @testset "Finite strains" begin
        # A neo-Hookean body, deformed arbitrarily: the tangent is that of the residual.
        F = DeformationGradient(:u)
        material = NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0)
        problem = elastic_problem(;
            test=F,
            flux=output(Constitutive(material, (F=F,)), :P),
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
        stiffness = output(Constitutive(elastic, (ε=ε,)), :σ)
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
        conduction = Constitutive(
            PlaceholderLaw(
                :conduction;
                inputs=(g=MaterialGradient(ScalarField()),),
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
        )
        heat_setup = KernelSetup(heat, grid)
        heat_residual, _ = assemble_dense(heat_setup, Hamersley.ResidualOnly())
        @test sum(heat_residual) ≈ 6.0

        # A Robin support, t = -k (u - u_∞), has the tangent of its residual.
        support = elastic_problem(;
            test=ε,
            flux=stiffness,
            boundary_conditions=(
                NaturalBC(
                    :u;
                    on=:right,
                    quantity=ReferenceTraction(),
                    value=Robin(-4.0; reference=(0.1, 0.0)),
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

    @testset "Laws with state" begin
        counting = Constitutive(CountingElasticity(elastic), (ε=ε,))
        problem = elastic_problem(; test=ε, flux=output(counting, :σ))
        setup = KernelSetup(problem, grid)
        key = only(keys(setup.state.history.law_states))

        # Each evaluation starts from t_n and writes only the iterate.
        assemble_dense(setup, Hamersley.ResidualOnly())
        assemble_dense(setup, Hamersley.ResidualOnly())
        @test all(s -> s.evaluations == 1, Hamersley.iterate_law_state(setup.state, key))
        @test all(s -> s.evaluations == 0, Hamersley.history_law_state(setup.state, key))
        @test kernels_are_typed(setup)

        # Once committed, the next step starts from there.
        Hamersley.commit!(setup.state, setup.step)
        next = TimeStep(t_n=0.1, dt=0.1)
        Hamersley.begin_step!(setup.state, next)
        next_setup =
            KernelSetup(problem, setup.dofhandler, setup.state, setup.kernels, next)
        assemble_dense(next_setup, Hamersley.ResidualOnly())
        @test all(s -> s.evaluations == 2, Hamersley.iterate_law_state(setup.state, key))
    end

    @testset "Laws reading laws, and classes of cells" begin
        # A law that reads another law's output: the stress scaled by 2.5.
        stress = output(Constitutive(elastic, (ε=ε,)), :σ)
        scaled = output(Constitutive(Scale(2.5), (σ=stress,)), :s)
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
        u = Field(:u, VectorField(), Lagrange, 1)
        everywhere = Term(Variation(ε), stress, ReferenceVolume())
        on_left = Term(Variation(ε), scaled, ReferenceVolume(); on=:left)
        problem_of(terms...) = Problem(;
            fields=(u,),
            equations=(Equation(:momentum, :u, terms...),),
            kinematics=SmallStrain(),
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

    @testset "What cannot yet be evaluated" begin
        # A test side whose variation depends on the solution.
        E = GreenLagrangeStrain(:u)
        material = PlaceholderLaw(
            :saint_venant;
            inputs=(E=GreenLagrangeStrainTensor(),),
            outputs=(S=SecondPiolaStress(),),
        )
        nonlinear_test = elastic_problem(;
            test=E,
            flux=output(Constitutive(material, (E=E,)), :S),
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
