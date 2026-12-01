#=
Global assembly.

Global assembly runs the class kernels of every integration group over their cells and
facets, and scatters what they produce into the global residual and tangent. It is serial
for now; the kernels are already shared and immutable, and everything they write is in a
scratch, so the threaded assembly of the design adds colouring and a scratch per task
without changing them.

Two things decide what the tangent holds.

**Which blocks.** A block selection ([`FullTangent`](@ref) or
[`BlockDiagonalTangent`](@ref)) is part of the kernels' types, so a dropped block is never
computed. The sparsity pattern has the blocks that the graph says can be non-zero
([`coupling_matrix`](@ref)) among those the selection keeps.

**Which pieces are cached.** The tangent of a term that is affine in the iterate, with a
slope that depends on the parameters and the step length alone, is the same at every
iteration. It is split by the field and the order of the derivative it varies along,

```math
K_\text{cached} = \sum_{G, k} a_k^G(Δt) \, K_{G,k},
```

and each ``K_{G,k}`` is assembled once with its integrator's factor ``a_k^G`` left out (a
[`CachedPiece`](@ref)), then scaled and added at every assembly: the mass matrix under
Newmark is ``K_{u,2}``, with ``a_2 = 1/(β Δt^2)``, and is not rebuilt when the step length
changes. A piece is rebuilt only when it may have changed: when a law it holds declares
that its slope depends on the step ([`tangent_depends_on_step`](@ref)) and the step length
has changed. Caching is an exact reuse and never an approximation: a term that is not
affine (a density that follows the solution, say) is in the variable part and is rebuilt
at every iteration, with no frozen or explicit mass.

The residual of every term, cached or not, is integrated cell by cell, so the laws are
evaluated (and write their state) at every assembly that asks for the residual.
=#


"""
    is_cached_term(term, problem)

Return `true` when the tangent of `term` is cached: the term is affine (see
[`is_affine`](@ref)), so that its tangent depends on the parameters and the step length
alone, and the factors of its rates come out of it.
"""
is_cached_term(term::Term, problem::Problem) =
    is_affine(term, kinematic_assumption(problem))


"""
    term_laws(term)

Return the laws that the flux of `term` reads, directly or through other laws.
"""
function term_laws(term::Term)
    laws = AbstractLaw[]
    for vertex in collect_vertices(term_flux(term))
        if vertex isa ConstitutiveOutput
            push_unique!(laws, constitutive_law(vertex))
        end
    end
    return laws
end


"""
    varied_orders(vertex)

Return the `(field, order)` pairs along which `vertex` varies: order 0 for a field operator
read directly, the order of a rate for a rate of one, and nothing beneath a previous value.
"""
function varied_orders(vertex)
    found = Tuple{Symbol,Int}[]
    varied_orders!(found, vertex)
    return found
end

function varied_orders!(found::Vector{Tuple{Symbol,Int}}, vertex)
    if vertex isa Rate{<:FieldLevelOperator}
        push_unique!(found, (operand_field(vertex.vertex), vertex.order))
    elseif vertex isa Previous
        return found
    elseif vertex isa FieldLevelOperator
        push_unique!(found, (operand_field(vertex), 0))
    else
        for subvertex in subvertices(vertex)
            varied_orders!(found, subvertex)
        end
    end
    return found
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------- Cached pieces ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    CachedPiece

One cached piece ``K_{G,k}`` of the tangent: the variation of the cached terms along the
field `G` through its derivatives of order `k`, with the integrator's factor left out,
assembled into a matrix with the sparsity pattern of the whole tangent.

# Fields
- `field::Symbol`: the field ``G`` (the columns).
- `order::Int`: the order ``k`` of the derivative.
- `integrator::I`: the field's integrator, which gives the factor ``a_k`` (`nothing` for
  ``k = 0``, whose factor is one).
- `depends_on_step::Bool`: whether a law of the piece has a slope that depends on the step
  length.
- `matrix::SparseMatrixCSC{Float64,Int}`: the piece.
- `runs::Vector{ClassRun}`: the kernels that assemble it, with their scratch and colours.
- `built::Bool`: whether the matrix holds the piece.
- `step_length::Float64`: the step length it was built with.
"""
mutable struct CachedPiece{I}
    field::Symbol
    order::Int
    integrator::I
    depends_on_step::Bool
    matrix::SparseMatrixCSC{Float64,Int}
    runs::Vector{ClassRun}
    built::Bool
    step_length::Float64
end


"""
    piece_factor(piece, step)

Return the factor ``a_k`` that scales `piece` in the tangent over `step`: one for the value,
and the integrator's [`rate_factor`](@ref) for a rate.
"""
piece_factor(piece::CachedPiece{Nothing}, ::TimeStep) = 1.0
piece_factor(piece::CachedPiece, step::TimeStep) =
    Float64(rate_factor(piece.integrator, piece.order, step.Δt))


"""
    is_stale(piece, step)

Return `true` when `piece` must be (re)built before it is used over `step`: it has never
been built, or its slope depends on the step length and that has changed.
"""
is_stale(piece::CachedPiece, step::TimeStep) =
    !piece.built || (piece.depends_on_step && piece.step_length != step.Δt)


"""
    refresh!(piece, state, step)

Build `piece` if it is stale over `step`, in the current iterate of `state` (which, the
cached terms being affine, does not change it).
"""
function refresh!(piece::CachedPiece, state::StepState, step::TimeStep)
    if !is_stale(piece, step)
        return piece
    end
    fill!(nonzeros(piece.matrix), 0.0)
    for run in piece.runs
        run_class!(nothing, piece.matrix, TangentOnly(), run, state, step)
    end
    piece.built = true
    piece.step_length = step.Δt
    return piece
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Global assembly ----------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    GlobalAssembly(problem, state, dofhandler; block_selection = FullTangent(),
                   cache_affine_terms = true, tasks = Threads.nthreads())

Everything the global assembly of `problem` keeps from one assembly to the next: the class
kernels of the variable part of the tangent (and of every residual), the cached pieces of
the tangent, the scratch of each kernel, and the sparsity pattern of the tangent. Allocate
the global arrays with [`allocate_residual`](@ref) and [`allocate_tangent`](@ref), and fill
them with [`assemble!`](@ref).

With `cache_affine_terms = false`, every term's tangent is assembled at every assembly: the
same tangent, at a higher cost, which is what the tests compare the cached pieces with.

Each kernel runs colour by colour, with up to `tasks` tasks within a colour, each with its
own scratch (see [`ClassRun`](@ref)). The result does not depend on `tasks`: every entry of
the global arrays receives its contributions in the order of the colouring.

# Fields
- `runs::Vector{ClassRun}`: the ordinary kernels, with their scratch and colours.
- `pieces::Vector{CachedPiece}`: the cached pieces of the tangent.
- `prototype::SparseMatrixCSC{Float64,Int}`: an empty tangent with the sparsity pattern.
- `blocks::B`: the block selection.
- `cached::Vector{String}`: the labels of the terms whose tangent is cached.
- `dofhandler::D`: the degree-of-freedom handler.
- `tasks::Int`: the number of tasks within a colour.
"""
struct GlobalAssembly{B<:AbstractBlockSelection,D<:Ferrite.DofHandler}
    runs::Vector{ClassRun}
    pieces::Vector{CachedPiece}
    prototype::SparseMatrixCSC{Float64,Int}
    blocks::B
    cached::Vector{String}
    dofhandler::D
    tasks::Int
end


function GlobalAssembly(
    problem::Problem,
    state::StepState,
    dofhandler::Ferrite.DofHandler;
    block_selection::AbstractBlockSelection=FullTangent(),
    cache_affine_terms::Bool=true,
    tasks::Integer=Threads.nthreads(),
)
    # The terms whose tangent is cached, and the pieces they vary along.
    # A piece depends on the step length when one of the terms that vary along it does.
    cached = String[]
    orders = Tuple{Symbol,Int}[]
    depends_on_step = Dict{Tuple{Symbol,Int},Bool}()
    if cache_affine_terms
        for (label, _, term) in tested_terms(problem)
            if !is_cached_term(term, problem)
                continue
            end
            push!(cached, label)
            on_step = any(tangent_depends_on_step, term_laws(term))
            for pair in varied_orders(term_flux(term))
                push_unique!(orders, pair)
                depends_on_step[pair] = get(depends_on_step, pair, false) || on_step
            end
        end
    end
    is_cached = member -> member.label in cached

    prototype = allocate_pattern(problem, dofhandler, block_selection)
    role = ordinary_role(block_selection; cached=is_cached)
    kernels = group_kernels(problem, state, dofhandler, role)

    pieces = CachedPiece[]
    for (field, order) in orders
        role = piece_role(OrderOf{field,order}(), block_selection; cached=is_cached)
        piece_kernels = group_kernels(problem, state, dofhandler, role)
        integrator = order == 0 ? nothing : field_integrator(problem, field)
        piece = CachedPiece(
            field,
            order,
            integrator,
            depends_on_step[(field, order)],
            copy(prototype),
            ClassRun[ClassRun(kernel, tasks) for kernel in piece_kernels],
            false,
            NaN,
        )
        push!(pieces, piece)
    end

    return GlobalAssembly(
        ClassRun[ClassRun(kernel, tasks) for kernel in kernels],
        pieces,
        prototype,
        block_selection,
        cached,
        dofhandler,
        Int(tasks),
    )
end


"""
    allocate_pattern(problem, dofhandler, blocks)

Return an empty tangent whose sparsity pattern holds the blocks that the graph of `problem`
couples ([`coupling_matrix`](@ref)) and that the block selection `blocks` keeps.
"""
function allocate_pattern(
    problem::Problem,
    dofhandler::Ferrite.DofHandler,
    blocks::AbstractBlockSelection,
)
    # The coupling is in the problem's order of fields; the handler's may differ.
    names = field_names(problem)
    coupling = coupling_matrix(problem)
    order = [findfirst(==(name), names) for name in dofhandler.field_names]
    coupling = coupling[order, order]
    if blocks isa BlockDiagonalTangent
        coupling = coupling .& Matrix{Bool}(LinearAlgebra.I, size(coupling))
    end
    return Ferrite.allocate_matrix(SparseMatrixCSC{Float64,Int}, dofhandler; coupling)
end


"""
    allocate_residual(assembly)

Return a zero global residual for `assembly`.
"""
allocate_residual(assembly::GlobalAssembly) = zeros(Ferrite.ndofs(assembly.dofhandler))


"""
    allocate_tangent(assembly)

Return a zero global tangent with the sparsity pattern of `assembly`. [`assemble!`](@ref)
accepts only a tangent with this pattern, since the cached pieces are added to it entry by
entry.
"""
allocate_tangent(assembly::GlobalAssembly) = copy(assembly.prototype)


"""
    assemble!(residual, tangent, mode, assembly, state, step)

Assemble the global `residual` and/or `tangent` (whichever `mode` asks for; the other may be
`nothing`) of `assembly`, in the current iterate of `state` at the end of `step`. The arrays
are overwritten. The tangent is the sum of the cached pieces, each scaled by its factor
over `step` (and rebuilt first if it is stale), and of the variable part, assembled cell by
cell. Assembling the residual writes the laws' new state into the iterate.
"""
function assemble!(
    residual,
    tangent,
    mode::AbstractAssemblyMode,
    assembly::GlobalAssembly,
    state::StepState,
    step::TimeStep,
)
    check_global_arrays(residual, tangent, mode, assembly)
    if needs_residual(mode)
        fill!(residual, 0.0)
    end
    if needs_tangent(mode)
        values = nonzeros(tangent)
        fill!(values, 0.0)
        for piece in assembly.pieces
            refresh!(piece, state, step)
            add_scaled!(values, piece_factor(piece, step), nonzeros(piece.matrix))
        end
    end
    for run in assembly.runs
        if !needs_residual(mode) && isempty(run.kernel.tangent_terms)
            continue
        end
        run_class!(residual, tangent, mode, run, state, step)
    end
    return residual, tangent
end


function add_scaled!(values::Vector{Float64}, factor::Float64, piece::Vector{Float64})
    values .+= factor .* piece
    return values
end


"""
    check_global_arrays(residual, tangent, mode, assembly)

Throw an `ArgumentError` unless the arrays that `mode` asks for fit `assembly`: a residual
of the right length, and a tangent with its sparsity pattern.
"""
function check_global_arrays(residual, tangent, mode::AbstractAssemblyMode, assembly)
    n = Ferrite.ndofs(assembly.dofhandler)
    if needs_residual(mode) && !(residual isa AbstractVector && length(residual) == n)
        throw(ArgumentError("the residual must be a vector of length $n"))
    end
    if needs_tangent(mode)
        prototype = assembly.prototype
        fits =
            tangent isa SparseMatrixCSC &&
            size(tangent) == size(prototype) &&
            tangent.colptr == prototype.colptr &&
            tangent.rowval == prototype.rowval
        if !fits
            throw(
                ArgumentError(
                    "the tangent must have the sparsity pattern of the assembly, " *
                    "please allocate it with allocate_tangent(assembly)",
                ),
            )
        end
    end
    return nothing
end
