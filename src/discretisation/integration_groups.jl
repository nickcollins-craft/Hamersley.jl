#=
YYYY
Subdomains and integration groups.

A grid is split into subdomains, one per pair of a concrete cell type and the set of fields
present on the cells. A Ferrite `SubDofHandler`, a set of cell values and a quadrature rule
each belong to one reference shape (and one geometric interpolation), and a sub-handler
carries the same fields on every one of its cells. A mesh of triangles alone, with every
field defined everywhere, is one subdomain; a mesh mixing triangles and quadrilaterals is
two; and a pore pressure defined only on the cell set `porous` splits each of those again,
into the cells that carry it and those that do not (see `Field`'s `on`).

Within a subdomain, terms are grouped by how they are integrated: on cells or on facets,
and with which rule. An integration group holds what does not change while assembling (the
rule, the interpolation of every field, the terms it integrates and the cells or facets
each one covers) and builds fresh cell or facet values on request ([`group_values`](@ref)),
so that every task of a threaded assembly can own its own. Terms with the same rule share
a group even when they cover different cell sets: a group is a set of points, and data
stored at quadrature points (state, history, averages) is indexed by group, so two terms
reading the same state at the same points read one copy of it.
=#


"""
    Subdomain(cell_type, fields, cells)

XXXX The cells of a grid that share one concrete cell type and carry the same fields.

# Fields
- `cell_type::DataType`: the Ferrite cell type (`Ferrite.Triangle`, say).
- `fields::Vector{Symbol}`: the names of the fields defined on the cells, in the order in
  which the problem declares them.
- `cells::Vector{Int}`: the indices of the cells, in increasing order.
"""
struct Subdomain
    cell_type::DataType
    fields::Vector{Symbol}
    cells::Vector{Int}
end


"""
    subdomain_shape(subdomain)

XXXX Return the reference shape of the cells of `subdomain`.
"""
subdomain_shape(subdomain::Subdomain) = Ferrite.getrefshape(subdomain.cell_type)


"""
    subdomains(grid, problem)

XXXX Return the subdomains of `grid` for `problem`: one per pair of a concrete cell type
and the set of fields of `problem` defined on the cells, in the order in which the pairs
first appear. Every cell of a subdomain carries every field of the subdomain, and no
other.
"""
function subdomains(grid::Ferrite.AbstractGrid, problem::Problem)
    # The cells of each restricted field's domain, looked up once (a field without `on`
    # is defined on every cell, and needs no lookup).
    domains = Dict(
        field_name(field) => field_cells(grid, field) for
        field in restricted_fields(problem)
    )
    present_on(name, cell) = !haskey(domains, name) || cell in domains[name]

    # Each cell joins the subdomain of its type and its fields, which we key by both.
    keys_in_order = Tuple{DataType,Vector{Symbol}}[]
    cells_of = Vector{Int}[]
    for (index, cell) in enumerate(Ferrite.getcells(grid))
        fields = Symbol[name for name in field_names(problem) if present_on(name, index)]
        key = (typeof(cell), fields)
        position = findfirst(==(key), keys_in_order)
        if position === nothing
            push!(keys_in_order, key)
            push!(cells_of, [index])
        else
            push!(cells_of[position], index)
        end
    end
    return [
        Subdomain(cell_type, fields, cells) for
        ((cell_type, fields), cells) in zip(keys_in_order, cells_of)
    ]
end


"""
    GroupTerm(label, test_field, term, phases, cells, facets)

XXXX A term as integrated by one integration group: the phases in which it is active,
and the
cells (for a volume term) or facets (for a term on facets) of the group's subdomain that it
covers.

# Fields
- `label::String`: the term's label, as in [`labelled_terms`](@ref).
- `test_field::Symbol`: the test field of the equation the term belongs to, with respect
  to which its test side is varied.
- `term::Term`: the term.
- `phases::Vector{Int}`: the positions of the phases of the schedule in which the term is
  active (every phase, for a term written in an equation).
- `cells::Vector{Int}`: the cells it is integrated over (empty for a term on facets).
- `facets::Vector{Ferrite.FacetIndex}`: the facets it is integrated over (empty for a
  volume term).
"""
struct GroupTerm
    label::String
    test_field::Symbol
    term::Term
    phases::Vector{Int}
    cells::Vector{Int}
    facets::Vector{Ferrite.FacetIndex}
end


"""
    entity_cell(entity)

XXXX Return the cell of `entity`: the cell itself, or the cell that owns a facet.
"""
entity_cell(cell::Int) = cell
entity_cell(facet::Ferrite.FacetIndex) = first(facet.idx)


"""
    is_active(member, phase)

XXXX Return `true` when the term of `member` (a [`GroupTerm`](@ref)) is active in the
phase at
position `phase` of the schedule.
"""
is_active(member::GroupTerm, phase::Int) = phase in member.phases


"""
    IntegrationGroup

The terms of one subdomain that are integrated at the same points: on cells or on facets,
with the same Ferrite rule.

# Fields
- `subdomain::Subdomain`: the subdomain.
- `on_facets::Bool`: whether the points lie on facets.
- `order::Int`: the Ferrite order of the rule (see [`ferrite_quadrature_order`](@ref)).
- `rule::R`: the `QuadratureRule` or `FacetQuadratureRule`.
- `interpolations::I`: a named tuple of the interpolation of every field defined on the
  subdomain (and of no other), which decides the fields the group's values, kernels and
  scratch hold.
- `geometric_interpolation::G`: the interpolation of the cells' geometry.
- `hessians::Vector{Symbol}`: the fields whose second derivatives the group's terms need.
- `terms::Vector{GroupTerm}`: the terms, with what each covers.
"""
struct IntegrationGroup{R,I<:NamedTuple,G}
    subdomain::Subdomain
    on_facets::Bool
    order::Int
    rule::R
    interpolations::I
    geometric_interpolation::G
    hessians::Vector{Symbol}
    terms::Vector{GroupTerm}
end


"""
    integration_groups(problem, grid)

XXXX Return the integration groups of `problem` on `grid`: for every subdomain, the
terms (of every phase, including the boundary terms of natural conditions) grouped by
whether they are integrated on cells or on facets and by their rule. A term restricted to a
cell set or facet set covers only its part of each subdomain, a term that reads a field
the subdomain does not carry covers none of it, and a subdomain a term does not reach gives
it no group.

The groups hold the terms of every phase, each marked with the phases in which it is
active, so that the points (and the state stored at them) are laid out once for the whole
analysis. Which terms are integrated is decided per phase when the kernels are built (see
[`group_kernels`](@ref)).
"""
function integration_groups(problem::Problem, grid::Ferrite.AbstractGrid)
    # The interpolations depend on the reduction, which must suit the grid.
    check_grid_dimension(grid, problem)
    groups = IntegrationGroup[]
    for subdomain in subdomains(grid, problem)
        shape = subdomain_shape(subdomain)
        interpolations = field_interpolations(problem, subdomain)
        geometry = Ferrite.geometric_interpolation(subdomain.cell_type)

        # Each term joins the group of its rule, if it covers any of the subdomain.
        keyed = Dict{Tuple{Bool,Int},Vector{GroupTerm}}()
        keys_in_order = Tuple{Bool,Int}[]
        for (label, field, term, phases) in tested_terms(problem)
            member = group_term(problem, label, field, term, phases, subdomain, grid)
            if member === nothing
                continue
            end
            key = term_rule(term, problem, shape)
            if !haskey(keyed, key)
                keyed[key] = GroupTerm[]
                push!(keys_in_order, key)
            end
            push!(keyed[key], member)
        end

        for key in keys_in_order
            on_facets, order = key
            rule = if on_facets
                Ferrite.FacetQuadratureRule{shape}(order)
            else
                Ferrite.QuadratureRule{shape}(order)
            end
            members = keyed[key]
            group = IntegrationGroup(
                subdomain,
                on_facets,
                order,
                rule,
                interpolations,
                geometry,
                hessian_fields(problem, members),
                members,
            )
            push!(groups, group)
        end
    end
    return groups
end


"""
    field_interpolations(problem, subdomain)

XXXX Return a named tuple of the interpolation of every field of `problem` defined on
`subdomain`, on cells of its reference shape, under the problem's dimensional reduction.
The fields of `problem` that are not defined there are left out.
"""
function field_interpolations(problem::Problem, subdomain::Subdomain)
    names = Tuple(subdomain.fields)
    shape = subdomain_shape(subdomain)
    reduction = dimensional_reduction(problem)
    interpolations = Tuple(
        resolve_interpolation(field_by_name(problem, name), shape, reduction) for
        name in names
    )
    return NamedTuple{names}(interpolations)
end


"""
    group_term(problem, label, test_field, term, phases, subdomain, grid)

XXXX Return the [`GroupTerm`](@ref) of `term` of `problem`, active in `phases`, on
`subdomain`, or `nothing` when the term covers none of it.

A term covers nothing on a subdomain that lacks one of the fields it reads (see
[`term_fields`](@ref)). For a volume term the grid check has already made sure that
this happens only off the term's cells. For a term on facets it is what makes a facet set
drawn around the whole body act only on the facets that bound the domain of a field
defined on part of it.
"""
function group_term(
    problem::Problem,
    label::String,
    test_field::Symbol,
    term::Term,
    phases::Vector{Int},
    subdomain::Subdomain,
    grid::Ferrite.AbstractGrid,
)
    # A term can only be integrated where every field it reads is defined.
    assumption = kinematic_assumption(problem)
    if !all(in(subdomain.fields), term_fields(term, test_field, assumption))
        return nothing
    end

    domain = term_domain(term)
    if is_volume_term(term)
        cells = if domain === nothing
            copy(subdomain.cells)
        else
            in_set = Ferrite.getcellset(grid, String(domain))
            filter(in(in_set), subdomain.cells)
        end
        if isempty(cells)
            return nothing
        end
        return GroupTerm(label, test_field, term, phases, cells, Ferrite.FacetIndex[])
    elseif is_boundary_term(term)
        if domain === nothing
            not_yet_implemented("boundary terms over the whole boundary; name a facet set")
        end
        in_subdomain = Set(subdomain.cells)
        facets = Ferrite.FacetIndex[
            facet for facet in Ferrite.getfacetset(grid, String(domain)) if
            first(facet.idx) in in_subdomain
        ]
        if isempty(facets)
            return nothing
        end
        return GroupTerm(label, test_field, term, phases, Int[], facets)
    else
        not_yet_implemented("integration of interface terms")
        return nothing
    end
end


"""
    hessian_fields(problem, members)

XXXX Return the fields whose second derivatives the terms of `members` take, so that
only their
values compute hessians.
"""
function hessian_fields(problem::Problem, members::Vector{GroupTerm})
    names = Symbol[]
    for member in members
        for side in (term_test(member.term), term_flux(member.term))
            for vertex in collect_vertices(side)
                if vertex isa SecondGradient
                    push_unique!(names, operand_field(vertex))
                end
            end
        end
    end
    return filter(name -> field_by_name(problem, name) !== nothing, names)
end


"""
    group_values(group)

XXXX Return fresh Ferrite values for `group`: a named tuple with one `CellValues` (or
`FacetValues`, for a group on facets) per field. Values are mutated by every `reinit!`, so
each task that assembles the group builds its own with this function, once, and keeps
them.
"""
function group_values(group::IntegrationGroup)
    names = keys(group.interpolations)
    values = map(names) do name
        interpolation = group.interpolations[name]
        hessians = name in group.hessians
        if group.on_facets
            Ferrite.FacetValues(
                group.rule,
                interpolation,
                group.geometric_interpolation;
                update_hessians=hessians,
            )
        else
            Ferrite.CellValues(
                group.rule,
                interpolation,
                group.geometric_interpolation;
                update_hessians=hessians,
            )
        end
    end
    return NamedTuple{names}(values)
end


"""
    group_label(group)

XXXX Return a short description of `group`, for messages and reports.
"""
function group_label(group::IntegrationGroup)
    shape = shape_label(subdomain_shape(group.subdomain))
    entity = group.on_facets ? "facet" : "cell"
    return "$shape, $(points_per_entity(group)) points per $entity"
end


"""
    points_per_entity(group)

XXXX Return the number of quadrature points of `group` on each of its cells, or on each
of its
facets for a group on facets.
"""
points_per_entity(group::IntegrationGroup) =
    group.on_facets ? length(Ferrite.getweights(first(group.rule.facet_rules))) :
    length(Ferrite.getweights(group.rule))
