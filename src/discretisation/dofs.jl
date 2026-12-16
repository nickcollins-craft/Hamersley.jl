#=
YYYY
Degrees of freedom.

The degree-of-freedom handler is built per subdomain (one Ferrite `SubDofHandler` per pair
of a concrete cell type and the fields present on the cells, see `integration_groups.jl`)
from the start, even when there is only one subdomain. That is what allows mixed element
shapes in one mesh, and fields that only exist in part of the body (a pore pressure in the
porous cells and not in the impermeable inclusions, say). Each sub-handler carries only
the fields of its own cells; a field is continuous within its domain, so Ferrite gives the
nodes on the edge of the domain the field's degrees of freedom, shared with the cells of
the domain alone.
=#


"""
    build_dofhandler(problem, grid)

XXXX Build and close the Ferrite `DofHandler` for `problem` on `grid`, with one
`SubDofHandler` per subdomain (see [`subdomains`](@ref)) carrying the fields defined on its
cells, added in the order `problem` declares them, each with its interpolation resolved on
the subdomain's reference shape. The grid must suit the problem's dimensional reduction
(see [`check_grid_dimension`](@ref)), and provide the cell set of every field defined on
part of the body.
"""
function build_dofhandler(problem::Problem, grid::Ferrite.AbstractGrid)
    # The number of components of each vector field follows from the reduction, which must
    # suit the grid.
    check_grid_dimension(grid, problem)
    reduction = dimensional_reduction(problem)

    dofhandler = Ferrite.DofHandler(grid)
    for subdomain in subdomains(grid, problem)
        # Cells that carry no field at all have no degrees of freedom to hand out.
        if isempty(subdomain.fields)
            continue
        end
        shape = subdomain_shape(subdomain)
        subhandler = Ferrite.SubDofHandler(dofhandler, Set(subdomain.cells))

        # Only the fields defined on the subdomain's cells are added to its sub-handler.
        for name in subdomain.fields
            field = field_by_name(problem, name)
            interpolation = resolve_interpolation(field, shape, reduction)
            Ferrite.add!(subhandler, name, interpolation)
        end
    end
    Ferrite.close!(dofhandler)
    return dofhandler
end


"""
    field_dofs(dofhandler, name)

XXXX Return the global degrees of freedom of the field called `name`, in increasing order,
gathered over every subdomain that carries it.
"""
function field_dofs(dofhandler::Ferrite.DofHandler, name::Symbol)
    dofs = Set{Int}()
    for subhandler in dofhandler.subdofhandlers
        if !(name in subhandler.field_names)
            continue
        end
        range = Ferrite.dof_range(subhandler, name)
        for cell in subhandler.cellset
            cell_dofs = Ferrite.celldofs(dofhandler, cell)
            union!(dofs, view(cell_dofs, range))
        end
    end
    return sort!(collect(dofs))
end
