#=
Tests of global assembly: the residual and tangent it scatters against the element kernels
assembled by hand, the cached pieces of the tangent against a tangent assembled in full at
every call, the block selection on a coupled problem, and the sparsity pattern.

The element-kernel helpers (`KernelSetup`, `assemble_dense`, the test laws) come from
`kernel_tests.jl`, which is included first.
=#


using SparseArrays: SparseArrays, SparseMatrixCSC, nnz, nonzeros


"""
    RelaxingElasticity(elastic)

Linear elasticity scaled by ``1/(1 + Δt)``: an affine law whose slope depends on the step
length, as a Maxwell model's does. It keeps the default `tangent_depends_on_step = true`.
"""
struct RelaxingElasticity{L} <: Hamersley.AbstractLaw
    elastic::L
end

Hamersley.law_inputs(::RelaxingElasticity) = (ε=InfinitesimalStrainTensor(),)
Hamersley.law_outputs(::RelaxingElasticity) = (σ=CauchyStress(),)
Hamersley.is_affine(::RelaxingElasticity) = true

function Hamersley.constitutive_update(law::RelaxingElasticity, inputs, state_n, step)
    outputs, tangents, _ = Hamersley.constitutive_update(law.elastic, inputs, nothing, step)
    c = 1 / (1 + step.Δt)
    return (σ=c * outputs.σ,), (σ=(ε=c * tangents.σ.ε,),), nothing
end


"""
    AffineCounting(elastic)

Linear elasticity that counts its evaluations in its state, and declares itself affine (its
slope does not depend on that state): a cached term whose law has state.
"""
struct AffineCounting{L} <: Hamersley.AbstractLaw
    elastic::L
end

Hamersley.law_inputs(::AffineCounting) = (ε=InfinitesimalStrainTensor(),)
Hamersley.law_outputs(::AffineCounting) = (σ=CauchyStress(),)
Hamersley.initial_state(::AffineCounting) = (evaluations=0,)
Hamersley.is_affine(::AffineCounting) = true
Hamersley.tangent_depends_on_step(::AffineCounting) = false

function Hamersley.constitutive_update(law::AffineCounting, inputs, state_n, step)
    outputs, tangents, _ = Hamersley.constitutive_update(law.elastic, inputs, nothing, step)
    return outputs, tangents, (evaluations=state_n.evaluations + 1,)
end


"""
    ThermalStress(elastic, β)

Small-strain thermoelasticity, ``σ = C : ε - β T I``: a law of two fields, so that the
momentum equation depends on the temperature. It is left nonlinear by default.
"""
struct ThermalStress{L} <: Hamersley.AbstractLaw
    elastic::L
    β::Float64
end

Hamersley.law_inputs(::ThermalStress) = (ε=InfinitesimalStrainTensor(), T=Temperature())
Hamersley.law_outputs(::ThermalStress) = (σ=CauchyStress(),)

function Hamersley.constitutive_update(law::ThermalStress, inputs, state_n, step)
    elastic, tangents, _ = Hamersley.constitutive_update(law.elastic, inputs, nothing, step)
    I = one(inputs.ε)
    σ = elastic.σ - law.β * inputs.T * I
    return (σ=σ,), (σ=(ε=tangents.σ.ε, T=-law.β * I),), nothing
end


"""
    Conduction(k)

Fourier conduction, ``q = -k ∇T``, written so that the heat equation pairs ``∇δT`` with
``k ∇T``. Declared affine.
"""
struct Conduction <: Hamersley.AbstractLaw
    k::Float64
end

Hamersley.law_inputs(::Conduction) = (g=MaterialGradient(ScalarField()),)
Hamersley.law_outputs(::Conduction) = (q=MaterialFlux(),)
Hamersley.is_affine(::Conduction) = true
Hamersley.tangent_depends_on_step(::Conduction) = false
Hamersley.constitutive_update(law::Conduction, inputs, state_n, step) =
    ((q=law.k * inputs.g,), (q=(g=law.k,),), nothing)


"""
    HeatCapacity(c)

The heat stored per unit reference volume, ``c \\dot T``. Declared affine.
"""
struct HeatCapacity <: Hamersley.AbstractLaw
    c::Float64
end

Hamersley.law_inputs(::HeatCapacity) = (Ṫ=RateOf(Temperature()),)
Hamersley.law_outputs(::HeatCapacity) = (h=ReferenceVolumeDensity(ScalarField()),)
Hamersley.is_affine(::HeatCapacity) = true
Hamersley.tangent_depends_on_step(::HeatCapacity) = false
Hamersley.constitutive_update(law::HeatCapacity, inputs, state_n, step) =
    ((h=law.c * inputs.Ṫ,), (h=(Ṫ=law.c,),), nothing)


"""
    global_arrays(setup, mode; kwargs...)

Return the global residual and tangent of `setup` assembled by a [`GlobalAssembly`](@ref)
built with `kwargs`, with the assembly.
"""
function global_arrays(setup::KernelSetup, mode; kwargs...)
    assembly = Hamersley.GlobalAssembly(
        setup.problem,
        setup.state,
        setup.dofhandler;
        kwargs...,
    )
    residual = Hamersley.allocate_residual(assembly)
    tangent = Hamersley.allocate_tangent(assembly)
    Hamersley.assemble!(residual, tangent, mode, assembly, setup.state, setup.step)
    return residual, tangent, assembly
end


"""
    thermoelastic_problem(elastic; traction_on = :right)

Thermoelasticity on linear elements: a momentum equation whose stress depends on the
temperature, and a heat equation with conduction and a heat capacity under backward Euler,
which does not depend on the displacement, and a traction on the facet set `traction_on`.
"""
function thermoelastic_problem(elastic; traction_on::Symbol=:right)
    u = Field(:u, VectorField(), Lagrange, 1)
    T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
    ε = InfinitesimalStrain(:u)
    stress = Constitutive(ThermalStress(elastic, 0.7), (ε=ε, T=Value(:T)))
    conduction = Constitutive(Conduction(2.0), (g=ReferenceGradient(:T),))
    capacity = Constitutive(HeatCapacity(5.0), (Ṫ=Rate(Value(:T); order=1),))
    return Problem(;
        fields=(u, T),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(Variation(ε), output(stress, :σ), ReferenceVolume()),
            ),
            Equation(
                :heat,
                :T,
                Term(
                    Variation(ReferenceGradient(:T)),
                    output(conduction, :q),
                    ReferenceVolume(),
                ),
                Term(Variation(Value(:T)), output(capacity, :h), ReferenceVolume()),
            ),
        ),
        boundary_conditions=(
            NaturalBC(:u; on=traction_on, quantity=ReferenceTraction(), value=(1.0, 0.0)),
        ),
        kinematics=SmallStrain(),
        time_integration=(T=BackwardEuler(),),
    )
end


@testset "Global assembly" begin
    grid = Ferrite.generate_grid(Ferrite.Triangle, (3, 3))
    ε = InfinitesimalStrain(:u)
    elastic = IsotropicLinearElasticity(first_lame_parameter=1.0, shear_modulus=1.0)
    stress = output(Constitutive(elastic, (ε=ε,)), :σ)
    newmark = Newmark(beta = 1/4, gamma = 1/2)
    inertia = Constitutive(LinearInertia(density=3.0), (a=Rate(Value(:u); order=2),))
    mass_term = Term(Variation(Value(:u)), output(inertia, :f), ReferenceVolume())
    modes = (
        Hamersley.ResidualOnly(),
        Hamersley.TangentOnly(),
        Hamersley.ResidualAndTangent(),
    )

    @testset "Scattering the element kernels" begin
        # Elasticity with inertia and a traction, at a moving iterate and history.
        problem = elastic_problem(;
            test=ε,
            flux=stress,
            extra_terms=(mass_term,),
            boundary_conditions=(
                NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.5)),
            ),
            time_integration=(u=newmark,),
        )
        setup = KernelSetup(problem, grid)
        n = length(setup.state.iterate.solution)
        for (k, level) in enumerate(only(setup.state.history.fields).levels)
            level .= [0.01 * k * cos(2.0j) for j in eachindex(level)]
        end
        Hamersley.begin_step!(setup.state, setup.step)
        setup.state.iterate.solution .+= [0.001 * sin(j) for j in 1:n]
        dense_residual, dense_tangent =
            assemble_dense(setup, Hamersley.ResidualAndTangent())

        # Whatever is cached, and whichever mode, the arrays are those of the kernels.
        for cache in (false, true), mode in modes
            residual, tangent, _ = global_arrays(setup, mode; cache_affine_terms=cache)
            if Hamersley.needs_residual(mode)
                @test residual ≈ dense_residual
            end
            if Hamersley.needs_tangent(mode)
                @test tangent isa SparseMatrixCSC
                @test Matrix(tangent) ≈ dense_tangent
            end
        end

        # Every term of this problem is affine: the stiffness is the piece of order 0, the
        # mass the piece of order 2, and no element loop is left for the tangent alone.
        _, _, assembly = global_arrays(setup, Hamersley.TangentOnly())
        @test length(assembly.cached) == 3
        @test sort([(piece.field, piece.order) for piece in assembly.pieces]) ==
            [(:u, 0), (:u, 2)]
        @test all(run -> isempty(run.kernel.tangent_terms), assembly.runs)
        @test !any(piece -> piece.depends_on_step, assembly.pieces)
    end

    @testset "Cached pieces against the full tangent" begin
        problem = elastic_problem(;
            test=ε,
            flux=stress,
            extra_terms=(mass_term,),
            time_integration=(u=newmark,),
        )
        setup = KernelSetup(problem, grid)
        assembly = Hamersley.GlobalAssembly(problem, setup.state, setup.dofhandler)
        tangent = Hamersley.allocate_tangent(assembly)
        mode = Hamersley.TangentOnly()

        # The mass is scaled by 1/(β Δt²) at every step length, without being rebuilt.
        for Δt in (0.1, 0.05, 0.2)
            step = TimeStep(t_n=0.0, dt=Δt)
            Hamersley.assemble!(nothing, tangent, mode, assembly, setup.state, step)
            step_setup = KernelSetup(
                problem,
                setup.dofhandler,
                setup.state,
                setup.kernels,
                step,
            )
            _, reference = assemble_dense(step_setup, mode)
            @test Matrix(tangent) ≈ reference
        end
        @test all(piece -> piece.step_length == 0.1, assembly.pieces)

        # A law whose slope depends on the step has its piece rebuilt when it changes.
        relaxing = output(Constitutive(RelaxingElasticity(elastic), (ε=ε,)), :σ)
        relaxing_problem = elastic_problem(; test=ε, flux=relaxing)
        relaxing_setup = KernelSetup(relaxing_problem, grid)
        relaxing_assembly = Hamersley.GlobalAssembly(
            relaxing_problem,
            relaxing_setup.state,
            relaxing_setup.dofhandler,
        )
        piece = only(relaxing_assembly.pieces)
        @test piece.depends_on_step
        relaxing_tangent = Hamersley.allocate_tangent(relaxing_assembly)
        for Δt in (0.1, 0.3)
            step = TimeStep(t_n=0.0, dt=Δt)
            Hamersley.assemble!(
                nothing,
                relaxing_tangent,
                mode,
                relaxing_assembly,
                relaxing_setup.state,
                step,
            )
            @test piece.step_length == Δt
            step_setup = KernelSetup(
                relaxing_problem,
                relaxing_setup.dofhandler,
                relaxing_setup.state,
                relaxing_setup.kernels,
                step,
            )
            _, reference = assemble_dense(step_setup, mode)
            @test Matrix(relaxing_tangent) ≈ reference
        end

        # A nonlinear stiffness stays in the variable part; the mass is still cached, and
        # the sum is the tangent of the residual.
        F = DeformationGradient(:u)
        material = NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0)
        finite = elastic_problem(;
            test=F,
            flux=output(Constitutive(material, (F=F,)), :P),
            extra_terms=(mass_term,),
            kinematics=FiniteStrain(motion=:u),
            time_integration=(u=newmark,),
        )
        finite_setup = KernelSetup(finite, grid)
        n = length(finite_setup.state.iterate.solution)
        finite_setup.state.iterate.solution .= [0.02 * sin(1.3j) for j in 1:n]
        _, cached_tangent, finite_assembly =
            global_arrays(finite_setup, Hamersley.ResidualAndTangent())
        _, full_tangent, _ = global_arrays(
            finite_setup,
            Hamersley.ResidualAndTangent();
            cache_affine_terms=false,
        )
        @test length(finite_assembly.cached) == 1
        @test [(piece.field, piece.order) for piece in finite_assembly.pieces] == [(:u, 2)]
        @test Matrix(cached_tangent) ≈ Matrix(full_tangent)
        @test Matrix(cached_tangent) ≈ finite_difference_tangent(finite_setup) atol = 1e-6
    end

    @testset "Building a piece leaves the state alone" begin
        counting = output(Constitutive(AffineCounting(elastic), (ε=ε,)), :σ)
        problem = elastic_problem(; test=ε, flux=counting)
        setup = KernelSetup(problem, grid)
        key = only(keys(setup.state.history.law_states))
        assembly = Hamersley.GlobalAssembly(problem, setup.state, setup.dofhandler)
        residual = Hamersley.allocate_residual(assembly)
        tangent = Hamersley.allocate_tangent(assembly)

        state, step = setup.state, setup.step
        tangent_only, residual_only = Hamersley.TangentOnly(), Hamersley.ResidualOnly()
        Hamersley.assemble!(nothing, tangent, tangent_only, assembly, state, step)
        @test only(assembly.pieces).built
        @test all(s -> s.evaluations == 0, Hamersley.iterate_law_state(state, key))
        Hamersley.assemble!(residual, nothing, residual_only, assembly, state, step)
        @test all(s -> s.evaluations == 1, Hamersley.iterate_law_state(state, key))
    end

    @testset "Block selection on a coupled problem" begin
        problem = thermoelastic_problem(elastic)
        @test passed(verification(problem))
        setup = KernelSetup(problem, grid)
        n = length(setup.state.iterate.solution)
        setup.state.iterate.solution .= [0.01 * cos(0.7j) for j in 1:n]
        u_dofs = Hamersley.field_dofs(setup.dofhandler, :u)
        T_dofs = Hamersley.field_dofs(setup.dofhandler, :T)
        dense_residual, dense_tangent =
            assemble_dense(setup, Hamersley.ResidualAndTangent())
        @test tangent_is_consistent(setup)

        # The full tangent: the stress depends on the temperature, the heat equation does
        # not depend on the displacement, so that block is not even in the pattern.
        mode = Hamersley.ResidualAndTangent()
        residual, full, assembly = global_arrays(setup, mode)
        @test residual ≈ dense_residual
        @test Matrix(full) ≈ dense_tangent
        @test maximum(abs, full[u_dofs, T_dofs]) > 0
        @test nnz(full[T_dofs, u_dofs]) == 0
        @test sort([(piece.field, piece.order) for piece in assembly.pieces]) ==
            [(:T, 0), (:T, 1)]

        # The block-diagonal tangent keeps each equation's own field, and the residual.
        block_residual, diagonal, _ =
            global_arrays(setup, mode; block_selection=BlockDiagonalTangent())
        expected = copy(dense_tangent)
        expected[u_dofs, T_dofs] .= 0.0
        expected[T_dofs, u_dofs] .= 0.0
        @test block_residual ≈ dense_residual
        @test Matrix(diagonal) ≈ expected
        @test nnz(diagonal[u_dofs, T_dofs]) == 0
        @test nnz(diagonal) < nnz(full)
    end

    @testset "Colours and tasks" begin
        # A traction on the right and top sides: the corner cell owns two of its facets.
        corner_grid = Ferrite.generate_grid(Ferrite.Triangle, (4, 4))
        sides = union(
            Ferrite.getfacetset(corner_grid, "right"),
            Ferrite.getfacetset(corner_grid, "top"),
        )
        Ferrite.addfacetset!(corner_grid, "right_top", sides)
        problem = thermoelastic_problem(elastic; traction_on=:right_top)
        setup = KernelSetup(problem, corner_grid)
        n = length(setup.state.iterate.solution)
        setup.state.iterate.solution .= [0.01 * cos(0.7j) for j in 1:n]
        dense_residual, dense_tangent =
            assemble_dense(setup, Hamersley.ResidualAndTangent())

        # Whatever the number of tasks, the arrays are the same to the last bit.
        mode = Hamersley.ResidualAndTangent()
        serial_residual, serial_tangent, serial =
            global_arrays(setup, mode; tasks=1)
        @test serial_residual ≈ dense_residual
        @test Matrix(serial_tangent) ≈ dense_tangent
        for tasks in (2, 5)
            residual, tangent, assembly = global_arrays(setup, mode; tasks=tasks)
            @test assembly.tasks == tasks
            @test residual == serial_residual
            @test nonzeros(tangent) == nonzeros(serial_tangent)
        end

        # No two units of a colour share a degree of freedom, in the ordinary kernels and
        # in those of the cached pieces, and every entity is in exactly one unit.
        runs = vcat(serial.runs, [run for piece in serial.pieces for run in piece.runs])
        dofhandler = setup.dofhandler
        separated = all(runs) do run
            all(run.colours) do colour
                seen = Set{Int}()
                all(colour) do unit
                    cell = Hamersley.entity_cell(first(unit))
                    dofs = Ferrite.celldofs(dofhandler, cell)
                    isdisjoint(seen, dofs) && (union!(seen, dofs); true)
                end
            end
        end
        @test separated
        @test all(runs) do run
            entities =
                [entity for colour in run.colours for unit in colour for entity in unit]
            sort(entities; by=string) == sort(run.kernel.entities; by=string)
        end

        # A cell's facets in a class are one unit, assembled by one task.
        facet_runs = filter(run -> run.kernel.group.on_facets, serial.runs)
        @test !isempty(facet_runs)
        @test any(
            run -> any(colour -> any(unit -> length(unit) == 2, colour), run.colours),
            facet_runs,
        )

        @test Hamersley.task_chunks(10, 3) == [1:3, 4:6, 7:10]
        @test Hamersley.task_chunks(2, 5) == [1:1, 2:2]
        @test_throws ArgumentError global_arrays(setup, mode; tasks=0)
    end

    @testset "Arrays that do not fit" begin
        setup = KernelSetup(elastic_problem(; test=ε, flux=stress), grid)
        assembly = Hamersley.GlobalAssembly(setup.problem, setup.state, setup.dofhandler)
        state, step = setup.state, setup.step
        mode = Hamersley.ResidualAndTangent()
        n = Ferrite.ndofs(setup.dofhandler)
        tangent = Hamersley.allocate_tangent(assembly)
        @test_throws ArgumentError Hamersley.assemble!(
            zeros(n + 1),
            tangent,
            mode,
            assembly,
            state,
            step,
        )
        @test_throws ArgumentError Hamersley.assemble!(
            zeros(n),
            SparseArrays.spzeros(n, n),
            mode,
            assembly,
            state,
            step,
        )
    end
end
