#=
YYYY
Tests of global assembly: the residual and tangent it scatters against the element kernels
assembled by hand, the cached pieces of the tangent against a tangent assembled in full at
every call (and which pieces the mass and the stiffness are cached in), the block selection
on a coupled problem, and the sparsity pattern.

The element-kernel helpers (`KernelSetup`, `assemble_dense`) come from
`shared/test_helpers.jl`, and `elastic_problem` from `shared/test_problems.jl`.
=#


using SparseArrays: SparseArrays, SparseMatrixCSC, nnz, nonzeros


"""
    RelaxingElasticity(elastic)

XXXX Linear elasticity scaled by ``1/(1 + Δt)``: an affine law whose slope depends on
the step
length, as a Maxwell model's does. It keeps the default `tangent_depends_on_step = true`.
"""
struct RelaxingElasticity{L} <: Hamersley.AbstractConstitutiveLaw
    elastic::L
end

Hamersley.constitutive_law_inputs(::RelaxingElasticity) = (ε=InfinitesimalStrainTensor(),)
Hamersley.constitutive_law_outputs(::RelaxingElasticity) = (σ=CauchyStress(),)
Hamersley.is_affine(::RelaxingElasticity) = true

# Its density, which no output reads, is the elastic law's.
Hamersley.density(law::RelaxingElasticity) = Hamersley.density(law.elastic)

function Hamersley.constitutive_update(law::RelaxingElasticity, inputs, state_n, step)
    outputs, tangents, _ = Hamersley.constitutive_update(law.elastic, inputs, nothing, step)
    c = 1 / (1 + step.Δt)
    return (σ=c * outputs.σ,), (σ=(ε=c * tangents.σ.ε,),), nothing
end


"""
    AffineCounting(elastic)

XXXX Linear elasticity that counts its evaluations in its state, and declares itself
affine (its
slope does not depend on that state): a cached term whose law has state.
"""
struct AffineCounting{L} <: Hamersley.AbstractConstitutiveLaw
    elastic::L
end

Hamersley.constitutive_law_inputs(::AffineCounting) = (ε=InfinitesimalStrainTensor(),)
Hamersley.constitutive_law_outputs(::AffineCounting) = (σ=CauchyStress(),)
Hamersley.initial_state(::AffineCounting) = (evaluations=0,)
Hamersley.is_affine(::AffineCounting) = true
Hamersley.tangent_depends_on_step(::AffineCounting) = false

function Hamersley.constitutive_update(law::AffineCounting, inputs, state_n, step)
    outputs, tangents, _ = Hamersley.constitutive_update(law.elastic, inputs, nothing, step)
    return outputs, tangents, (evaluations=state_n.evaluations + 1,)
end


"""
    ThermalStress(elastic, β)

XXXX Small-strain thermoelasticity, ``σ = C : ε - β T I``: a law of two fields, so that the
momentum equation depends on the temperature. It is left nonlinear by default.
"""
struct ThermalStress{L} <: Hamersley.AbstractConstitutiveLaw
    elastic::L
    β::Float64
end

Hamersley.constitutive_law_inputs(::ThermalStress) =
    (ε=InfinitesimalStrainTensor(), T=Temperature())
Hamersley.constitutive_law_outputs(::ThermalStress) = (σ=CauchyStress(),)

function Hamersley.constitutive_update(law::ThermalStress, inputs, state_n, step)
    elastic, tangents, _ = Hamersley.constitutive_update(law.elastic, inputs, nothing, step)
    I = one(inputs.ε)
    σ = elastic.σ - law.β * inputs.T * I
    return (σ=σ,), (σ=(ε=tangents.σ.ε, T=(-law.β * I)),), nothing
end


"""
    Conduction(k)

XXXX Fourier conduction, ``q = -k ∇T``, written so that the heat equation pairs ``∇δT`` with
``k ∇T``. Declared affine.
"""
struct Conduction <: Hamersley.AbstractConstitutiveLaw
    k::Float64
end

Hamersley.constitutive_law_inputs(::Conduction) = (g=MaterialGradient(Temperature()),)
Hamersley.constitutive_law_outputs(::Conduction) = (q=MaterialFlux(),)
Hamersley.is_affine(::Conduction) = true
Hamersley.tangent_depends_on_step(::Conduction) = false
Hamersley.constitutive_update(law::Conduction, inputs, state_n, step) =
    ((q=law.k * inputs.g,), (q=(g=law.k,),), nothing)


"""
    HeatCapacity(c)

XXXX The heat stored per unit reference volume, ``c \\dot T``. Declared affine.
"""
struct HeatCapacity <: Hamersley.AbstractConstitutiveLaw
    c::Float64
end

Hamersley.constitutive_law_inputs(::HeatCapacity) = (Ṫ=RateOf(Temperature()),)
Hamersley.constitutive_law_outputs(::HeatCapacity) =
    (h=ReferenceVolumeDensity(ScalarField()),)
Hamersley.is_affine(::HeatCapacity) = true
Hamersley.tangent_depends_on_step(::HeatCapacity) = false
Hamersley.constitutive_update(law::HeatCapacity, inputs, state_n, step) =
    ((h=law.c * inputs.Ṫ,), (h=(Ṫ=law.c,),), nothing)


"""
    global_arrays(setup, mode; kwargs...)

XXXX Return the global residual and tangent of `setup` assembled by a
[`GlobalAssembly`](@ref)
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

XXXX Thermoelasticity on linear elements: a momentum equation whose stress depends on the
temperature, and a heat equation with conduction and a heat capacity under backward Euler,
which does not depend on the displacement, and a traction on the facet set `traction_on`.
"""
function thermoelastic_problem(elastic; traction_on::Symbol=:right)
    u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
    T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
    ε = InfinitesimalStrain(:u)
    stress = ConstitutiveClosure(ThermalStress(elastic, 0.7), (ε=ε, T=Value(:T)))
    conduction = ConstitutiveClosure(Conduction(2.0), (g=ReferenceGradient(:T),))
    capacity = ConstitutiveClosure(HeatCapacity(5.0), (Ṫ=Rate(Value(:T); order=1),))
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
        reduction=PlaneStrain(),
        time_integration=(T=BackwardEuler(),),
    )
end


@testset "Global assembly" begin
    grid = Ferrite.generate_grid(Ferrite.Triangle, (3, 3))
    ε = InfinitesimalStrain(:u)
    elastic = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0)
    dense = IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0, density=3.0)
    material = ConstitutiveClosure(dense, (ε=ε,))
    stress = output(material, :σ)
    newmark = Newmark(beta=1/4, gamma=1/2)
    acceleration = Rate(Value(:u); order=2)
    mass_term =
        Term(Variation(Value(:u)), inertia(material, acceleration), ReferenceVolume())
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
        relaxing = output(ConstitutiveClosure(RelaxingElasticity(elastic), (ε=ε,)), :σ)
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
        rubber = ConstitutiveClosure(
            NeoHookean(shear_modulus=1.0, first_lame_parameter=2.0, density=3.0),
            (F=F,),
        )
        finite = elastic_problem(;
            test=F,
            flux=output(rubber, :P),
            extra_terms=(
                Term(
                    Variation(Value(:u)),
                    inertia(rubber, acceleration),
                    ReferenceVolume(),
                ),
            ),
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

    @testset "Parameters that vary in space, or in time" begin
        # A modulus that varies in space alone keeps the stiffness cached; one that may
        # change in time puts it in the variable part. Either way the arrays are those of
        # the element kernels.
        spatial = ConstitutiveClosure(
            elastic,
            (ε=ε,);
            parameters=(shear_modulus=SpatiallyVarying(X -> 1.0 + 0.5 * X[1]),),
        )
        ageing = ConstitutiveClosure(
            elastic,
            (ε=ε,);
            parameters=(shear_modulus=Prescribed((X, t) -> 1.0 + t * X[2]^2),),
        )
        for (binding, cached_count) in ((spatial, 1), (ageing, 0))
            problem = elastic_problem(; test=ε, flux=output(binding, :σ))
            setup = KernelSetup(problem, grid)
            n = length(setup.state.iterate.solution)
            setup.state.iterate.solution .= [0.001 * sin(j) for j in 1:n]
            mode = Hamersley.ResidualAndTangent()
            dense_residual, dense_tangent = assemble_dense(setup, mode)
            residual, tangent, assembly = global_arrays(setup, mode)
            @test length(assembly.cached) == cached_count
            @test residual ≈ dense_residual
            @test Matrix(tangent) ≈ dense_tangent
        end
    end

    @testset "Caching the mass" begin
        # A law whose slope depends on the step leaves the mass alone: only its own piece
        # is rebuilt when the step length changes.
        relaxing = ConstitutiveClosure(RelaxingElasticity(dense), (ε=ε,))
        relaxing_problem = elastic_problem(;
            test=ε,
            flux=output(relaxing, :σ),
            extra_terms=(
                Term(
                    Variation(Value(:u)),
                    inertia(relaxing, acceleration),
                    ReferenceVolume(),
                ),
            ),
            time_integration=(u=newmark,),
        )
        setup = KernelSetup(relaxing_problem, grid)
        assembly = Hamersley.GlobalAssembly(relaxing_problem, setup.state, setup.dofhandler)
        depends = Dict((piece.field, piece.order) => piece.depends_on_step for
            piece in assembly.pieces)
        @test depends == Dict((:u, 0) => true, (:u, 2) => false)

        # A density that changes in time puts the mass in the variable part and leaves the
        # stiffness cached; a modulus that changes in time does the converse. Either way the
        # arrays are those of the element kernels.
        changing_density = ConstitutiveClosure(
            dense,
            (ε=ε,);
            parameters=(density=Prescribed((X, t) -> 3.0 + t * X[1]^2),),
        )
        changing_modulus = ConstitutiveClosure(
            dense,
            (ε=ε,);
            parameters=(shear_modulus=Prescribed((X, t) -> 1.0 + t * X[2]^2),),
        )
        for (binding, cached_order) in ((changing_density, 0), (changing_modulus, 2))
            problem = elastic_problem(;
                test=ε,
                flux=output(binding, :σ),
                extra_terms=(
                    Term(
                        Variation(Value(:u)),
                        inertia(binding, acceleration),
                        ReferenceVolume(),
                    ),
                ),
                time_integration=(u=newmark,),
            )
            setup = KernelSetup(problem, grid)
            n = length(setup.state.iterate.solution)
            setup.state.iterate.solution .= [0.001 * sin(j) for j in 1:n]
            mode = Hamersley.ResidualAndTangent()
            dense_residual, dense_tangent = assemble_dense(setup, mode)
            residual, tangent, assembly = global_arrays(setup, mode)
            @test length(assembly.cached) == 1
            @test [(piece.field, piece.order) for piece in assembly.pieces] ==
                [(:u, cached_order)]
            @test residual ≈ dense_residual
            @test Matrix(tangent) ≈ dense_tangent
        end
    end

    @testset "Building a piece leaves the state alone" begin
        counting = output(ConstitutiveClosure(AffineCounting(elastic), (ε=ε,)), :σ)
        problem = elastic_problem(; test=ε, flux=counting)
        setup = KernelSetup(problem, grid)
        key = only(keys(setup.state.history.constitutive_law_states))
        assembly = Hamersley.GlobalAssembly(problem, setup.state, setup.dofhandler)
        residual = Hamersley.allocate_residual(assembly)
        tangent = Hamersley.allocate_tangent(assembly)

        state, step = setup.state, setup.step
        tangent_only, residual_only = Hamersley.TangentOnly(), Hamersley.ResidualOnly()
        Hamersley.assemble!(nothing, tangent, tangent_only, assembly, state, step)
        @test only(assembly.pieces).built
        @test all(
            s -> s.evaluations == 0,
            Hamersley.iterate_constitutive_law_state(state, key)
        )
        Hamersley.assemble!(residual, nothing, residual_only, assembly, state, step)
        @test all(
            s -> s.evaluations == 1,
            Hamersley.iterate_constitutive_law_state(state, key)
        )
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

    @testset "Phases of a schedule" begin
        # A traction on the right edge; then its y component taken over by an essential
        # condition, which leaves the x component loaded; then the right edge released,
        # and a Robin support put on the top edge.
        pull = NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.5))
        hold_y = EssentialBC(:u; on=:right, value=0.0, components=2)
        support = NaturalBC(
            :u;
            on=:top,
            quantity=ReferenceTraction(),
            value=Robin(-4.0; reference=(0.1, 0.0)),
        )
        schedule = Schedule(
            Phase(:pull; conditions=(pull,), until=AtTime(1.0)),
            Phase(:hold; conditions=(hold_y,), until=AtTime(2.0)),
            Phase(:support; conditions=(Release(:u; on=:right), support)),
        )
        problem = elastic_problem(; test=ε, flux=stress, schedule=schedule)
        phase_names = (:pull, :hold, :support)
        mode = Hamersley.ResidualAndTangent()

        # At rest, the residual is the loads alone. The right edge has length 2, and the
        # loads act on the body, so they enter with a minus sign. In the hold phase the x
        # traction acts once (the restricted condition replaces the original, rather than
        # adding to it), and in the support phase only the Robin load on the top acts.
        setup = KernelSetup(problem, grid)
        load_totals = Dict(
            name => begin
                residual, _, _ = global_arrays(setup, Hamersley.ResidualOnly(); phase=name)
                (sum(residual[1:2:end]), sum(residual[2:2:end]))
            end for name in phase_names
        )
        @test all(load_totals[:pull] .≈ (-2.0, -1.0))
        @test load_totals[:hold][1] ≈ -2.0
        @test load_totals[:hold][2] ≈ 0.0 atol = 1e-12
        @test all(load_totals[:support] .≈ (-0.8, 0.0))

        # At a moving iterate, the assembly of each phase is that of a problem with the
        # phase's conditions alone, whether or not the affine terms are cached.
        n = length(setup.state.iterate.solution)
        setup.state.iterate.solution .= [0.01 * sin(j) for j in 1:n]
        for (index, name) in enumerate(phase_names)
            conditions = Tuple(Hamersley.phase_conditions(problem, name))
            alone_problem =
                elastic_problem(; test=ε, flux=stress, boundary_conditions=conditions)
            alone = KernelSetup(alone_problem, grid)
            alone.state.iterate.solution .= setup.state.iterate.solution
            expected_residual, expected_tangent = assemble_dense(alone, mode)
            for cache in (false, true)
                residual, tangent, assembly =
                    global_arrays(setup, mode; phase=name, cache_affine_terms=cache)
                @test assembly.phase == index
                @test residual ≈ expected_residual
                @test Matrix(tangent) ≈ expected_tangent
            end
        end

        # A Robin support narrowed to its y component is one written on y alone: its value
        # is read on the components it was written for, and applied on those it keeps.
        narrowing = Schedule(
            Phase(:both; conditions=(support,), until=AtTime(1.0)),
            Phase(:y_only; conditions=(EssentialBC(:u; on=:top, value=0.0, components=1),)),
        )
        narrowed = elastic_problem(; test=ε, flux=stress, schedule=narrowing)
        written_on_y = NaturalBC(
            :u;
            on=:top,
            quantity=ReferenceTraction(),
            value=Robin(-4.0; reference=0.0),
            components=2,
        )
        narrowed_setup = KernelSetup(narrowed, grid)
        narrowed_setup.state.iterate.solution .= setup.state.iterate.solution
        written_setup = KernelSetup(
            elastic_problem(; test=ε, flux=stress, boundary_conditions=(written_on_y,)),
            grid,
        )
        written_setup.state.iterate.solution .= setup.state.iterate.solution
        expected_residual, expected_tangent = assemble_dense(written_setup, mode)
        residual, tangent, _ = global_arrays(narrowed_setup, mode; phase=:y_only)
        @test residual ≈ expected_residual
        @test Matrix(tangent) ≈ expected_tangent

        # Each phase caches the tangent of its own terms, and the labels of the boundary
        # terms name the phases they act in.
        cached_labels(name) = begin
            _, _, assembly = global_arrays(setup, Hamersley.TangentOnly(); phase=name)
            sort(assembly.cached)
        end
        @test cached_labels(:pull) == [
            "momentum, natural condition on right in phase pull",
            "momentum, term 1",
        ]
        @test cached_labels(:hold) == [
            "momentum, natural condition on right in phase hold",
            "momentum, term 1",
        ]
        @test cached_labels(:support) == [
            "momentum, natural condition on top in phase support",
            "momentum, term 1",
        ]

        # The kernels built without naming a phase are those of the first.
        @test sum(kernel -> length(kernel.terms), setup.kernels) ==
            sum(run -> length(run.kernel.terms), global_arrays(setup, mode)[3].runs)

        # A phase that the schedule does not have is refused, with the phases listed.
        error = try
            global_arrays(setup, mode; phase=4)
            nothing
        catch caught
            caught
        end
        @test error isa ArgumentError
        @test occursin("1 (pull), 2 (hold), 3 (support)", sprint(showerror, error))
        @test_throws ArgumentError global_arrays(setup, mode; phase=:missing)
    end
end
