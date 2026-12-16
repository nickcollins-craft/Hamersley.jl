#=
YYYY
Compilation.

The formulation layer is deliberately not type-stable: it is small, it is built once, and
it is easier to read and to check as a loose graph. The hot loop of assembly must be
type-stable. Compilation is the single step between the two: it verifies the problem,
checks it against the grid, resolves every interpolation per subdomain, and lowers the
graph into concretely typed element kernels, one per class of cells of each integration
group (the terms integrated with the same quadrature that are active together): each
term's sides become typed nodes that carry their field, operator and law position as type
parameters, structural zeros are a singleton removed by dispatch, and laws are evaluated
once per point in dependency order into a typed tuple. No code is generated; Julia's
specialisation on those types does the work (see "Kernel generation" on the quadrature and
assembly design page). Kernels hold nothing mutable, so that
several tasks can call one at once; the Ferrite cell values, local arrays and assemblers
they write to are per-task scratch (see the quadrature and assembly design page).

This replaces the earlier "Ferrite backend" abstraction. Hamersley is built on Ferrite,
so Ferrite's types are used directly below this point.
=#


"""
    CompiledProblem

A problem compiled against a grid: degree-of-freedom handler, constraint handler,
concrete element kernels, sparsity pattern and storage for internal state. The fields of
this type will be fixed when compilation is written.
"""
struct CompiledProblem end


"""
    compile(problem, grid)

Compile the general formulation contained in `problem` over the discretisation contained in `grid`.

We first verify the formulation of the problem in its generality (i.e. does it make sense?), and raise an error if there are any issues, then check that the grid provides all of the sets required by the problem.
"""
function compile(problem::Problem, grid::Ferrite.AbstractGrid)
    # Check that the formulation makes sense and is consistent, outside of any particular discretisation. An error is thrown if there are any issues.
    verification(problem; throw_on_error=true)

    # Check that the grid is suitable for the requirements of the problem, and throw an error if not
    validate_grid(grid, problem)

    not_yet_implemented("compilation of a problem into element kernels")
    return CompiledProblem()
end
