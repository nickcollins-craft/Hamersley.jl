#=
YYYY
Colouring and tasks.

A class kernel is run colour by colour. Its cells are coloured with Ferrite's
`create_coloring`, which gives two cells that share a node different colours; two cells
that share a degree of freedom share a node (of a vertex, an edge or a facet), so within a
colour no two cells write to the same row of the residual or the same entry of the tangent.
A kernel on facets colours the cells that own its facets, and a cell's facets in the class
are one unit of work, assembled together by one task.

Within a colour, the units are split into contiguous chunks, one per task, and each task
has its own scratch (its Ferrite values, local arrays and a Ferrite assembler). Colours are
assembled one after another, and classes one after another, so every entry of the global
arrays receives its contributions in an order fixed by the colouring: the result does not
depend on the number of tasks, or on how they are scheduled, to the last bit.

Everything else that assembly writes is already per point: a law writes its new state into
the slots of its own cell's points, so tasks on different cells never write the same slot.
The kernels, the laws (which hold parameters only) and the `StepState`'s iterate and history
are only read.

Not yet here, because what needs them does not exist yet: the reduction of the rows of
global unknowns (platens, ties), the barriers between the passes of nonlocal averages, and
the flag of a failed local solve.
=#


"""
    ClassRun

A class kernel with what running it needs: one scratch per task, and its cells (or facets)
grouped into units by cell and coloured.

# Fields
- `kernel::K`: the [`ClassKernel`](@ref).
- `scratches::Vector{S}`: one [`ClassScratch`](@ref) per task.
- `colours::Vector{Vector{Vector{E}}}`: for each colour, its units, each the entities of
  the class on one cell (the cell itself, or its facets in the class).
"""
struct ClassRun{K<:ClassKernel,S<:ClassScratch,E}
    kernel::K
    scratches::Vector{S}
    colours::Vector{Vector{Vector{E}}}
end


"""
    ClassRun(kernel, tasks)

XXXX Return the run of `kernel` with `tasks` scratches, its entities coloured.
"""
function ClassRun(kernel::ClassKernel, tasks::Integer)
    if tasks < 1
        throw(ArgumentError("the number of tasks must be positive, got $tasks"))
    end
    scratches = [create_scratch(kernel) for _ in 1:tasks]
    return ClassRun(kernel, scratches, coloured_units(kernel))
end


"""
    coloured_units(kernel)

XXXX Return the entities of `kernel` grouped into units, one per cell (in the order the
cells
first appear), and the units coloured so that no two units of a colour share a node.
"""
function coloured_units(kernel::ClassKernel)
    E = eltype(kernel.entities)
    units = Dict{Int,Vector{E}}()
    cells = Int[]
    for entity in kernel.entities
        cell = entity_cell(entity)
        if !haskey(units, cell)
            units[cell] = E[]
            push!(cells, cell)
        end
        push!(units[cell], entity)
    end
    grid = Ferrite.get_grid(kernel.dofhandler)
    colouring = Ferrite.create_coloring(grid, cells)
    return [Vector{E}[units[cell] for cell in colour] for colour in colouring]
end


"""
    task_count(run)

XXXX Return the number of tasks `run` has a scratch for.
"""
task_count(run::ClassRun) = length(run.scratches)


"""
    run_class!(residual, tangent, mode, run, state, step)

XXXX Run the kernel of `run` on all its entities, colour by colour, with up to one task per
scratch within a colour, and add what it produces to the global `residual` and/or `tangent`
(whichever `mode` asks for).
"""
function run_class!(
    residual,
    tangent,
    mode::AbstractAssemblyMode,
    run::ClassRun,
    state::StepState,
    step::TimeStep,
)
    for colour in run.colours
        chunks = task_chunks(length(colour), task_count(run))
        if length(chunks) == 1
            run_units!(residual, tangent, mode, run, 1, colour, only(chunks), state, step)
        else
            run_tasks(length(chunks)) do task
                chunk = chunks[task]
                run_units!(residual, tangent, mode, run, task, colour, chunk, state, step)
            end
        end
    end
    return nothing
end


"""
    task_chunks(count, tasks)

XXXX Split `1:count` into at most `tasks` contiguous chunks of nearly equal length.
"""
function task_chunks(count::Integer, tasks::Integer)
    used = max(1, min(count, tasks))
    bounds = [div(k * count, used) for k in 0:used]
    return [(bounds[k] + 1):bounds[k + 1] for k in 1:used]
end


"""
    run_tasks(f, count)

XXXX Call `f(task)` for `task` in `1:count`, each in a task of its own, and wait for
them all.
An exception in one of them is rethrown as it was, rather than wrapped.
"""
function run_tasks(f, count::Integer)
    try
        @sync for task in 1:count
            Threads.@spawn f(task)
        end
    catch caught
        if caught isa CompositeException && !isempty(caught.exceptions)
            first_failure = first(caught.exceptions)
            if first_failure isa TaskFailedException
                throw(first_failure.task.exception)
            end
        end
        rethrow()
    end
    return nothing
end


"""
    run_units!(residual, tangent, mode, run, task, colour, chunk, state, step)

XXXX Run the kernel of `run` on the units `colour[chunk]`, with the scratch of `task`,
and add
what it produces to the global arrays.
"""
function run_units!(
    residual,
    tangent,
    mode::AbstractAssemblyMode,
    run::ClassRun,
    task::Int,
    colour,
    chunk::UnitRange{Int},
    state::StepState,
    step::TimeStep,
)
    scratch = run.scratches[task]
    target = global_target(residual, tangent, mode)
    for unit in view(colour, chunk), entity in unit
        element_kernel!(scratch, mode, run.kernel, entity, state, step)
        scatter!(target, mode, scratch, residual)
    end
    return nothing
end


"""
    global_target(residual, tangent, mode)

XXXX Return what a task scatters into: the residual itself for [`ResidualOnly`](@ref), and a
Ferrite assembler of its own into the tangent (and residual) otherwise. An assembler holds
the buffers it sorts degrees of freedom in, so each task starts its own.
"""
global_target(residual, tangent, ::ResidualOnly) = residual
global_target(residual, tangent, ::TangentOnly) =
    Ferrite.start_assemble(tangent; fillzero=false)
global_target(residual, tangent, ::ResidualAndTangent) =
    Ferrite.start_assemble(tangent, residual; fillzero=false)


"""
    scatter!(target, mode, scratch, residual)

XXXX Add the local arrays of `scratch` to the global ones through `target`.
"""
scatter!(target::AbstractVector, ::ResidualOnly, scratch::ClassScratch, residual) =
    Ferrite.assemble!(target, scratch.dofs, scratch.residual)
scatter!(target, ::TangentOnly, scratch::ClassScratch, residual) =
    Ferrite.assemble!(target, scratch.dofs, scratch.tangent)
scatter!(target, ::ResidualAndTangent, scratch::ClassScratch, residual) =
    Ferrite.assemble!(target, scratch.dofs, scratch.tangent, scratch.residual)
