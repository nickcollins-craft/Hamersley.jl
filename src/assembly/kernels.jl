#=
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

Assemble the residual, but not the tangent.
"""
struct ResidualOnly <: AbstractAssemblyMode end


"""
    TangentOnly()

Assemble the tangent, but not the residual.
"""
struct TangentOnly <: AbstractAssemblyMode end


"""
    ResidualAndTangent()

Assemble both the residual and the tangent.
"""
struct ResidualAndTangent <: AbstractAssemblyMode end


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

Evaluate and store the input of every nonlocal average at every quadrature point.
"""
struct AverageInputsPass <: AbstractAssemblyPass end


"""
    AveragingPass()

Average the stored inputs over each point's neighbourhood, and store the averages.
"""
struct AveragingPass <: AbstractAssemblyPass end


"""
    AssemblyPass()

Assemble the residual and tangent cell by cell, reading any stored averages.
"""
struct AssemblyPass <: AbstractAssemblyPass end


"""
    evaluation_passes(problem)

Return the passes that assembling `problem` takes, in order: a single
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

Return `true` when the assembly mode `mode` asks for the residual.
"""
needs_residual(::ResidualOnly) = true
needs_residual(::TangentOnly) = false
needs_residual(::ResidualAndTangent) = true


"""
    needs_tangent(mode)

Return `true` when the assembly mode `mode` asks for the tangent.
"""
needs_tangent(::ResidualOnly) = false
needs_tangent(::TangentOnly) = true
needs_tangent(::ResidualAndTangent) = true


"""
    element_kernel!(local_residual, local_tangent, mode, kernel, cell, local_solution,
                    state)

Evaluate the element contributions of `kernel` on `cell` in the given `mode`, overwriting
`local_residual` and/or `local_tangent` (whichever `mode` asks for) and updating the
internal state of the cell's quadrature points in `state`.
"""
function element_kernel!(
    local_residual,
    local_tangent,
    mode::AbstractAssemblyMode,
    kernel,
    cell,
    local_solution,
    state,
)
    not_yet_implemented("element kernels")
    return nothing
end
