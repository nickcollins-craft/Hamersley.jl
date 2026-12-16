#=
YYYY
Assembly modes and the element kernel contract.

Every element kernel can be asked for the residual only, the tangent only, or both. The
residual-only mode is what makes linear problems cheap after the first step: their
tangent is assembled and factorised once, and every later step assembles only the
right-hand side.

An element kernel follows three rules so that elements other than Lagrange can be
admitted later without rewriting it:

1. It evaluates fields through Ferrite's cell values (`shape_value`, `shape_gradient`,
   `function_value`, …), never by treating degrees of freedom as nodal values, and never
   assumes that the number of basis functions equals nodes times components.
2. It reinitialises cell values with the cell itself (a `CellCache`), not only with its
   coordinates, because ``H(\mathrm{div})`` and ``H(\mathrm{curl})`` elements need the
   cell's orientation.
3. It loops over the integration domains its terms name (cells, boundary facets, and
   later interior facets) rather than hard-coding cells and boundaries.

Assembly is not always one pass over the cells. A nonlocal average makes the value at a
quadrature point depend on the values at every point within the kernel's interaction
radius, so a problem with averages is assembled in three passes (see
[`evaluation_passes`](@ref)):

1. evaluate the input of every average at every quadrature point (updating the state of
   any law beneath an average), and store it; a lagged state variable ([`StateOf`](@ref))
   is read from the state that its law stored at the previous iteration (or from the
   converged state of the last step, at the first iteration);
2. average the stored values with the neighbour lists built at compile time
   ([`average!`](@ref)), and store the averages;
3. assemble cell by cell, as for a local problem, with the laws that read an average given
   its stored value.

A kernel therefore never assumes that everything it needs is computed from its own cell:
averaged inputs arrive from the averaging pass. The verification rules out what three
passes cannot do (nested averages). A law whose own state is averaged (nonlocal plasticity)
does not break the passes: its state is read from the previous iteration, so the coupling
between neighbouring points is iterated together with the global Newton iteration, and a
step converges only when the averaged state has stopped changing as well
([`has_lagged_state`](@ref)).
With an exact nonlocal tangent ([`NonlocalTangent`](@ref)) the third pass also assembles the
blocks between interacting cells ([`interacting_cells`](@ref)); with [`LocalTangent`](@ref)
it drops them.
=#


"""
    AbstractAssemblyMode

Supertype of the assembly modes.
"""
abstract type AbstractAssemblyMode end


"""
    ResidualOnly()

XXXX Assemble the residual, but not the tangent.
"""
struct ResidualOnly <: AbstractAssemblyMode end


"""
    TangentOnly()

XXXX Assemble the tangent, but not the residual.
"""
struct TangentOnly <: AbstractAssemblyMode end


"""
    ResidualAndTangent()

XXXX Assemble both the residual and the tangent.
"""
struct ResidualAndTangent <: AbstractAssemblyMode end


"""
    AbstractBlockSelection

Supertype of choices of which tangent blocks a strategy assembles and uses. What the graph
can differentiate is kept separate from which blocks a solver actually uses.
"""
abstract type AbstractBlockSelection end


"""
    FullTangent()

XXXX Use every block of the tangent: full Newton.
"""
struct FullTangent <: AbstractBlockSelection end


"""
    BlockDiagonalTangent()

XXXX Use only the diagonal blocks (each equation differentiated with respect to its own test
field), as a staggered multiphysics scheme does.
"""
struct BlockDiagonalTangent <: AbstractBlockSelection end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Assembly passes ----------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractAssemblyPass

Supertype of the passes over the quadrature points that assembly makes.
"""
abstract type AbstractAssemblyPass end


"""
    AverageInputsPass()

XXXX Evaluate and store the input of every nonlocal average at every quadrature point.
"""
struct AverageInputsPass <: AbstractAssemblyPass end


"""
    AveragingPass()

XXXX Average the stored inputs over each point's neighbourhood, and store the averages.
"""
struct AveragingPass <: AbstractAssemblyPass end


"""
    AssemblyPass()

XXXX Assemble the residual and tangent cell by cell, reading any stored averages.
"""
struct AssemblyPass <: AbstractAssemblyPass end


"""
    evaluation_passes(problem)

XXXX Return the passes that assembling `problem` takes, in order: a single
[`AssemblyPass`](@ref) for a local problem, and [`AverageInputsPass`](@ref),
[`AveragingPass`](@ref) and [`AssemblyPass`](@ref) for one with nonlocal averages.
"""
function evaluation_passes(problem::Problem)
    if isempty(nonlocal_averages(problem))
        return (AssemblyPass(),)
    else
        return (AverageInputsPass(), AveragingPass(), AssemblyPass())
    end
end


"""
    needs_residual(mode)

XXXX Return `true` when the assembly mode `mode` asks for the residual.
"""
needs_residual(::ResidualOnly) = true
needs_residual(::TangentOnly) = false
needs_residual(::ResidualAndTangent) = true


"""
    needs_tangent(mode)

XXXX Return `true` when the assembly mode `mode` asks for the tangent.
"""
needs_tangent(::ResidualOnly) = false
needs_tangent(::TangentOnly) = true
needs_tangent(::ResidualAndTangent) = true


# ---------------------------------------------------------------------------------------- #
# ---------------------------------- Kernels and scratch --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    ClassKernel

XXXX The kernel of one class of cells (or facets) of an integration group: those on which
the same terms are active. It holds what does not change while assembling, concretely typed:
the terms and the laws they read, lowered into typed nodes (see `evaluation.jl`), each
field's local degrees of freedom, the fields' histories, where the group's points are
stored, how each field's quantities are lifted into three dimensions, and the cells or
facets of the class. It holds nothing that assembly writes to,
except through the law states it points to, one slot per point; so any number of tasks may
use it at once, each with its own [`ClassScratch`](@ref), on different cells.

A kernel has a role, given by what it integrates. An ordinary kernel integrates the
residual of every active term and the tangent of those not cached, along every field, and
writes the laws' new state. The kernel of a cached piece of the tangent (see
[`CachedPiece`](@ref)) integrates no residual, and the tangent of the cached terms along
one field and one order of derivative alone, and writes no state.

# Fields
- `terms::T`: the terms whose residual it integrates, as a tuple of
  [`CompiledTerm`](@ref)s.
- `tangent_terms::Tt`: the terms whose tangent it integrates.
- `laws::L`: the laws they read, in the order they are evaluated, as a tuple of
  [`LawNode`](@ref)s.
- `ranges::R`: each field's local degrees of freedom on a cell of the subdomain, for the
  fields defined on the subdomain alone.
- `columns::Cs`: the [`Direction`](@ref)s of the tangent's columns: a `Val` of each field,
  or the one [`OrderOf`](@ref) of a cached piece.
- `blocks::B`: which blocks of the tangent are kept ([`FullTangent`](@ref) or
  [`BlockDiagonalTangent`](@ref)).
- `stores::W`: `Val(true)` when the laws write their new state into the iterate.
- `histories::H`: each field's [`FieldLevels`](@ref), for the fields of the subdomain.
- `lifts::F`: each field's [`FieldLift`](@ref), under the problem's dimensional
  reduction, for the fields of the subdomain.
- `reduction::Rd`: the problem's [`AbstractDimensionalReduction`](@ref), which scales the
  measure of every point (see [`measure_factor`](@ref)) and lifts the normals of facets.
- `reads_history::Bool`: whether some term reads a rate or a previous value.
- `points::P`: where the group's points are stored ([`GroupPoints`](@ref)).
- `entities::Vector{E}`: the cells (or facets) of the class.
- `group::G`: the integration group.
- `group_index::Int`: its position among the groups of the [`StepState`](@ref).
- `labels::Vector{String}`: the labels of the class's terms, for messages.
- `dofhandler::D`: the degree-of-freedom handler.
"""
struct ClassKernel{
    T<:Tuple,
    Tt<:Tuple,
    L<:Tuple,
    R<:NamedTuple,
    Cs<:Tuple,
    B<:AbstractBlockSelection,
    W<:Val,
    H<:NamedTuple,
    F<:NamedTuple,
    Rd<:AbstractDimensionalReduction,
    P,
    E,
    G,
    D,
}
    terms::T
    tangent_terms::Tt
    laws::L
    ranges::R
    columns::Cs
    blocks::B
    stores::W
    histories::H
    lifts::F
    reduction::Rd
    reads_history::Bool
    points::P
    entities::Vector{E}
    group::G
    group_index::Int
    labels::Vector{String}
    dofhandler::D
end


"""
    KernelRole

What the kernels built by [`group_kernels`](@ref) integrate, in one phase of the schedule.

# Fields
- `phase::Int`: the position of the phase; a term not active in it is not integrated.
- `residual::Function`: whether a term (a [`GroupTerm`](@ref)) active in the phase has its
  residual integrated.
- `tangent::Function`: whether it has its tangent integrated.
- `columns::Union{Nothing,OrderOf}`: the one direction of a cached piece, or `nothing` for
  a `Val` of every field.
- `blocks::AbstractBlockSelection`: which blocks of the tangent are kept.
- `stores::Bool`: whether the laws write their new state.
"""
struct KernelRole
    phase::Int
    residual::Function
    tangent::Function
    columns::Union{Nothing,OrderOf}
    blocks::AbstractBlockSelection
    stores::Bool
end


"""
    ordinary_role(blocks = FullTangent(); phase = 1, cached = member -> false)

XXXX The role of an ordinary kernel in the phase at position `phase`: the residual of
every term
active in it, the tangent of every such term that is not `cached`, and the laws' new state
written.
"""
ordinary_role(
    blocks::AbstractBlockSelection=FullTangent();
    phase::Int=1,
    cached::Function=member -> false,
) = KernelRole(phase, member -> true, member -> !cached(member), nothing, blocks, true)


"""
    piece_role(direction, blocks; phase = 1, cached)

XXXX The role of the kernel of a cached piece in the phase at position `phase`: no
residual, the
tangent of the `cached` terms active in it along `direction` alone, and no state written.
"""
piece_role(
    direction::OrderOf,
    blocks::AbstractBlockSelection;
    phase::Int=1,
    cached::Function,
) = KernelRole(phase, member -> false, cached, direction, blocks, false)


"""
    integrates(role, member)

XXXX Return `true` when a kernel in `role` integrates anything of the term of `member` (a
[`GroupTerm`](@ref)): the term is active in the role's phase, and the role asks for its
residual or its tangent.
"""
integrates(role::KernelRole, member::GroupTerm) =
    is_active(member, role.phase) && (role.residual(member) || role.tangent(member))


"""
    group_kernels(problem, state, dofhandler, role = ordinary_role())

XXXX Return the kernels of every integration group of `state`, in `role`: one per class
of the
group's cells (or facets) on which the role integrates the same terms, which is usually the
whole group. Only the terms active in the role's phase are integrated (the groups hold the
terms of every phase), so a load that a later phase applies, restricts or releases is
integrated only where it acts. A class on which the role integrates nothing has no kernel.
A term that reads a vertex the evaluation does not yet know is refused here, with every
such vertex named, rather than part-way through an assembly.
"""
function group_kernels(
    problem::Problem,
    state::StepState,
    dofhandler::Ferrite.DofHandler,
    role::KernelRole=ordinary_role(),
)
    kernels = ClassKernel[]
    for (group_index, group) in enumerate(state.groups)
        # Only the terms this role integrates need to be evaluable.
        integrated = member -> integrates(role, member)
        for member in filter(integrated, group.terms)
            issues = evaluation_issues(problem, member)
            if !isempty(issues)
                not_yet_implemented(
                    "the evaluation of $(join(issues, ", ")) (in $(member.label))",
                )
            end
        end
        classes = entity_classes(group, state.points[group_index], integrated)
        for (active, entities) in classes
            if isempty(active)
                continue
            end
            kernel = class_kernel(
                problem,
                state,
                group_index,
                dofhandler,
                active,
                entities,
                role,
            )
            push!(kernels, kernel)
        end
    end
    return kernels
end

"""
    entity_classes(group, points, integrated = member -> true)

XXXX Return the classes of the cells (or facets) stored for `group`, as `(active, entities)`
pairs: the positions of the terms that are `integrated` and cover them, and the entities
themselves, in order. Entities that no integrated term covers form a class with no terms.
"""
function entity_classes(
    group::IntegrationGroup,
    points::GroupPoints{E},
    integrated::Function=member -> true,
) where {E}
    # A term that is not integrated covers nothing, so that it does not split the classes.
    covers = [
        if !integrated(member)
            Set{E}()
        elseif group.on_facets
            Set(member.facets)
        else
            Set(member.cells)
        end for member in group.terms
    ]
    classes = Tuple{Vector{Int},Vector{E}}[]
    for entity in points.entities
        active = [index for (index, covered) in enumerate(covers) if entity in covered]
        position = findfirst(class -> first(class) == active, classes)
        if position === nothing
            push!(classes, (active, E[entity]))
        else
            push!(last(classes[position]), entity)
        end
    end
    return classes
end


"""
    class_kernel(problem, state, group_index, dofhandler, active, entities, role)

XXXX Lower the terms `active` of the group `group_index` that `role` integrates into
the kernel
of the class `entities`.
"""
function class_kernel(
    problem::Problem,
    state::StepState,
    group_index::Int,
    dofhandler::Ferrite.DofHandler,
    active::Vector{Int},
    entities::Vector,
    role::KernelRole,
)
    group = state.groups[group_index]
    members = filter(member -> integrates(role, member), group.terms[active])

    # Each term's sides are lowered, the laws they read collected in order.
    lowering = Lowering(problem, state, group_index)
    compiled = [
        CompiledTerm{member.test_field}(
            lower(term_test(member.term).vertex, lowering),
            lower(term_flux(member.term), lowering),
            term_sign(member.term),
        ) for member in members
    ]
    terms =
        Tuple(term for (term, member) in zip(compiled, members) if role.residual(member))
    tangent_terms =
        Tuple(term for (term, member) in zip(compiled, members) if role.tangent(member))

    # The subdomain's sub-handler addresses each field's local degrees of freedom.
    first_cell = first(group.subdomain.cells)
    subhandler = only(
        filter(handler -> first_cell in handler.cellset, dofhandler.subdofhandlers),
    )

    # The kernel holds only the fields defined on the subdomain, which are those its
    # group has interpolations for (a field defined on part of the body has no degrees of
    # freedom on the other cells, and no term that reads it is integrated there).
    names = keys(group.interpolations)
    ranges = NamedTuple{names}(Tuple(Ferrite.dof_range(subhandler, name) for name in names))
    histories = NamedTuple{names}(Tuple(field_entry(state, name) for name in names))
    reads_history = any(
        member -> any(
            vertex -> vertex isa Union{Rate,Previous},
            collect_vertices(term_flux(member.term)),
        ),
        members,
    )
    columns = role.columns === nothing ? map(Val, names) : (role.columns,)
    return ClassKernel(
        terms,
        tangent_terms,
        Tuple(lowering.nodes),
        ranges,
        columns,
        role.blocks,
        Val(role.stores),
        histories,
        NamedTuple{names}(field_lifts(problem)),
        dimensional_reduction(problem),
        reads_history,
        state.points[group_index],
        entities,
        group,
        group_index,
        String[member.label for member in members],
        dofhandler,
    )
end


"""
    ClassScratch

Everything one task writes while it assembles a class: its own Ferrite values (mutated by
every `reinit!`), the degrees of freedom and coordinates of the current cell, each field's
coefficients on it (and in each level of its history), and the local residual and
tangent. A task builds its scratch once with [`create_scratch`](@ref) and keeps it.

# Fields
- `values::V`: the group's values, one per field (see [`group_values`](@ref)).
- `dofs::Vector{Int}`: the global degrees of freedom of the current cell.
- `coordinates::Vector{X}`: the coordinates of its nodes.
- `coefficients::C`: each field's coefficients on the cell, in the iterate.
- `history::H`: each field's coefficients on the cell in each level of its history.
- `residual::Vector{Float64}`: the local residual.
- `tangent::Matrix{Float64}`: the local tangent.
"""
struct ClassScratch{V<:NamedTuple,X,C<:NamedTuple,H<:NamedTuple}
    values::V
    dofs::Vector{Int}
    coordinates::Vector{X}
    coefficients::C
    history::H
    residual::Vector{Float64}
    tangent::Matrix{Float64}
end


"""
    create_scratch(kernel)

XXXX Return a new [`ClassScratch`](@ref) for `kernel`.
"""
function create_scratch(kernel::ClassKernel)
    grid = Ferrite.get_grid(kernel.dofhandler)
    cell = first(kernel.group.subdomain.cells)
    count = Ferrite.ndofs_per_cell(kernel.dofhandler, cell)
    names = keys(kernel.ranges)
    coefficients = map(range -> zeros(length(range)), kernel.ranges)
    history = NamedTuple{names}(
        Tuple(
            Tuple(zeros(length(kernel.ranges[name])) for _ in kernel.histories[name].levels)
            for name in names
        ),
    )
    return ClassScratch(
        group_values(kernel.group),
        zeros(Int, count),
        similar(Ferrite.getcoordinates(grid, cell)),
        coefficients,
        history,
        zeros(count),
        zeros(count, count),
    )
end


"""
    element_kernel!(scratch, mode, kernel, entity, state, step)

XXXX Integrate every term of `kernel` on the cell (or facet) `entity`, in the current
iterate of
`state` at the end of `step`, into `scratch.residual` and/or `scratch.tangent` (whichever
`mode` asks for), indexed by the cell's degrees of freedom `scratch.dofs`. The laws that
store state write their new state into the iterate.

Each term ``∫ δ(\\text{test}) : \\text{flux}`` enters with sign ``+1``, except the load of a
natural condition, which enters with the sign of its quantity (see [`residual_sign`](@ref)):
the residual is the internal virtual work less the loads that act on the body, plus the
fluxes that leave it.
"""
function element_kernel!(
    scratch::ClassScratch,
    mode::AbstractAssemblyMode,
    kernel::ClassKernel,
    entity,
    state::StepState,
    step::TimeStep,
)
    cell = entity_cell(entity)
    grid = Ferrite.get_grid(kernel.dofhandler)
    Ferrite.celldofs!(scratch.dofs, kernel.dofhandler, cell)
    Ferrite.getcoordinates!(scratch.coordinates, grid, cell)
    reinit_values!(scratch, Ferrite.getcells(grid, cell), entity)
    fill!(scratch.residual, 0.0)
    fill!(scratch.tangent, 0.0)
    gather!(scratch, kernel, state)

    # Every field's values share the group's quadrature rule, so we take the first as the
    # reference for the points and their weights. We assert its type (the group builds only
    # `CellValues` or `FacetValues`, see `group_values`) because the scratch is not
    # concretely typed when analysed on its own, and inference would otherwise narrow
    # `reference` to every type with a `getnquadpoints` method, which JET then reports.
    reference = first(scratch.values)::Union{Ferrite.CellValues,Ferrite.FacetValues}
    for point in 1:Ferrite.getnquadpoints(reference)
        X = Ferrite.spatial_coordinate(reference, point, scratch.coordinates)
        context = PointContext(
            scratch.values,
            point,
            scratch.coefficients,
            scratch.history,
            kernel.lifts,
            kernel.laws,
            (),
            step,
            entity,
            X,
            lift_normal(kernel.reduction, point_normal(reference, point, entity)),
        )
        context = evaluate_laws(kernel.laws, context, kernel.stores)

        # The mesh's measure, scaled to the physical volume (or area) it stands for: by
        # 2πr for a body of revolution, and by a unit thickness or section otherwise.
        dΩ = Ferrite.getdetJdV(reference, point)*measure_factor(kernel.reduction, X)
        integrate_terms!(scratch, mode, context, dΩ, kernel)
    end
    return scratch
end


point_normal(values, point, ::Int) = nothing
point_normal(values, point, ::Ferrite.FacetIndex) = Ferrite.getnormal(values, point)


"""
    reinit_values!(scratch, cell, entity)

XXXX Reinitialise every field's values on `cell` (and on the facet, for a facet `entity`).
Values are reinitialised with the cell itself, not only its coordinates, because some
families need its orientation.
"""
function reinit_values!(scratch::ClassScratch, cell, ::Int)
    foreach(
        field_values -> Ferrite.reinit!(field_values, cell, scratch.coordinates),
        values(scratch.values),
    )
    return scratch
end

function reinit_values!(scratch::ClassScratch, cell, facet::Ferrite.FacetIndex)
    local_facet = last(facet.idx)
    coordinates = scratch.coordinates
    foreach(
        field_values -> Ferrite.reinit!(field_values, cell, coordinates, local_facet),
        values(scratch.values),
    )
    return scratch
end


"""
    gather!(scratch, kernel, state)

XXXX Copy each field's coefficients on the current cell from the iterate into the
scratch, and, when the kernel reads them, the coefficients of each level of its history.

The fields are visited by mapping over the kernel's and the scratch's named tuples
together (they share the order of `kernel.ranges`), never by indexing them with a field's
name. A name drawn from `keys` at run time is not a constant once there are two or more
fields, and indexing a named tuple with it boxes the tuple on every cell.
"""
function gather!(scratch::ClassScratch, kernel::ClassKernel, state::StepState)
    solution = state.iterate.solution
    dofs = scratch.dofs

    # Each field's range, coefficients, history entry and history buffers arrive together,
    # so that every access inside is resolved when the kernel is compiled.
    map(
        kernel.ranges,
        scratch.coefficients,
        kernel.histories,
        scratch.history,
    ) do range, coefficients, entry, history
        # The coefficients in the iterate, read through the cell's degrees of freedom.
        for (k, local_dof) in enumerate(range)
            coefficients[k] = solution[dofs[local_dof]]
        end

        # The history stores each level over the field's own (sorted) degrees of freedom,
        # so we find each of the cell's degrees of freedom among them.
        if kernel.reads_history
            for (k, local_dof) in enumerate(range)
                position = searchsortedfirst(entry.dofs, dofs[local_dof])
                for (level, buffer) in zip(entry.levels, history)
                    buffer[k] = level[position]
                end
            end
        end
        return nothing
    end
    return scratch
end


"""
    integrate_terms!(scratch, mode, context, dΩ, kernel)

XXXX Add the contribution of the kernel's terms at the point of `context`, with weight
`dΩ`: the
residual of its `terms` and the tangent of its `tangent_terms`, whichever `mode` asks for.
"""
function integrate_terms!(scratch, mode, context, dΩ, kernel::ClassKernel)
    if needs_residual(mode)
        residual_terms!(scratch, kernel.terms, context, dΩ, kernel)
    end
    if needs_tangent(mode)
        tangent_terms!(scratch, kernel.tangent_terms, context, dΩ, kernel)
    end
    return scratch
end

residual_terms!(scratch, ::Tuple{}, context, dΩ, kernel) = scratch

function residual_terms!(scratch, terms::Tuple, context, dΩ, kernel)
    residual_term!(scratch, first(terms), context, dΩ, kernel)
    return residual_terms!(scratch, Base.tail(terms), context, dΩ, kernel)
end

function residual_term!(
    scratch::ClassScratch,
    term::CompiledTerm{F},
    context::PointContext,
    dΩ::Real,
    kernel::ClassKernel,
) where {F}
    rows = kernel.ranges[F]
    flux = node_value(term.flux, context)
    for j in eachindex(rows)
        δ = node_variation(term.test, context, Val(F), j)
        scratch.residual[rows[j]] += term.sign * pair(δ, flux) * dΩ
    end
    return scratch
end

tangent_terms!(scratch, ::Tuple{}, context, dΩ, kernel) = scratch

function tangent_terms!(scratch, terms::Tuple, context, dΩ, kernel)
    tangent_blocks!(scratch, first(terms), context, dΩ, kernel, kernel.columns)
    return tangent_terms!(scratch, Base.tail(terms), context, dΩ, kernel)
end


"""
    tangent_blocks!(scratch, term, context, dΩ, kernel, columns)

XXXX Add the blocks of the tangent of `term` along each direction of `columns`: the
term's test
field's rows, the direction's field's columns. A block whose flux does not vary along the
direction is `Zero` by type, and a block the kernel's block selection drops is known from
the types as well; both are skipped when the kernel is compiled.
"""
tangent_blocks!(scratch, term::CompiledTerm, context, dΩ, kernel, ::Tuple{}) = scratch

function tangent_blocks!(scratch, term::CompiledTerm, context, dΩ, kernel, columns::Tuple)
    if keeps_block(kernel.blocks, term, first(columns))
        tangent_block!(scratch, term, context, dΩ, kernel, first(columns))
    end
    return tangent_blocks!(scratch, term, context, dΩ, kernel, Base.tail(columns))
end

function tangent_block!(
    scratch::ClassScratch,
    term::CompiledTerm{F},
    context::PointContext,
    dΩ::Real,
    kernel::ClassKernel,
    direction::Direction,
) where {F}
    if node_variation(term.flux, context, direction, 1) isa Zero
        return scratch
    end
    rows, columns = kernel.ranges[F], kernel.ranges[column_field(direction)]
    for i in eachindex(columns)
        dflux = node_variation(term.flux, context, direction, i)
        for j in eachindex(rows)
            δ = node_variation(term.test, context, Val(F), j)
            scratch.tangent[rows[j], columns[i]] += term.sign * pair(δ, dflux) * dΩ
        end
    end
    return scratch
end


"""
    keeps_block(blocks, term, direction)

XXXX Return `true` when the block selection `blocks` keeps the block of the tangent of
`term`
along `direction`: every block for [`FullTangent`](@ref), and only those of the term's own
test field for [`BlockDiagonalTangent`](@ref).
"""
keeps_block(::FullTangent, ::CompiledTerm, ::Direction) = true
keeps_block(::BlockDiagonalTangent, ::CompiledTerm{F}, direction::Direction) where {F} =
    column_field(direction) === F


"""
    term_sign(term)

XXXX Return the sign with which `term` enters the residual: that of its load's quantity
for the
boundary term of a natural condition (see [`residual_sign`](@ref)), and ``+1`` otherwise.
"""
term_sign(term::Term) = term_flux(term) isa BoundaryLoad ?
    residual_sign(term_flux(term).quantity) : 1
