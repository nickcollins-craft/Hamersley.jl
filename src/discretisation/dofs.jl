#=
YYYY
Degrees of freedom.

The degree-of-freedom handler is built per subdomain (one Ferrite `SubDofHandler` per
concrete cell type, see `integration_groups.jl`) from the start, even when there is only
one subdomain. That is what allows mixed element shapes in one mesh, and will later allow
fields that only exist in part of the domain (a pore pressure in one layer, say).
=#


"""
    build_dofhandler(problem, grid)

XXXX Build and close the Ferrite `DofHandler` for `problem` on `grid`, with one `SubDofHandler`
per subdomain and the fields added in the order `problem` declares them, each with its
interpolation resolved on the subdomain's reference shape.
"""
function build_dofhandler(problem::Problem, grid::Ferrite.AbstractGrid)
    dofhandler = Ferrite.DofHandler(grid)
    dimension = Ferrite.getspatialdim(grid)
    for subdomain in subdomains(grid)
        shape = subdomain_shape(subdomain)
        subhandler = Ferrite.SubDofHandler(dofhandler, Set(subdomain.cells))
        for field in problem.fields
            interpolation = resolve_interpolation(field, shape, dimension)
            Ferrite.add!(subhandler, field_name(field), interpolation)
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
