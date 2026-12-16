#=
YYYY
Grids.

Hamersley takes its meshes as Ferrite grids with named cell, facet and vertex sets,
wherever they come from: the `Meshing` submodule, Ferrite's own `generate_grid`, or a
user's file. This file checks that a grid provides every set and region a problem refers
to, and that the terms of each equation cover every cell between them: a material given
on cell sets that leave a gap would leave rows of the tangent empty there. Where two
materials restricted to cell sets overlap, the problem may be a composite or a mistake, so
that is reported as a warning rather than an error. It also checks that the grid has the
dimension that the problem's dimensional reduction says it has, which is checked again
wherever the problem first meets a grid (the degree-of-freedom handler and the integration
groups), since everything after that relies on it.
=#


"""
    grid_issues(grid, problem)

This function checks the `grid` for aspects that are required by `problem`. The following aspects are checked:
    1. The grid has the dimensionality that is expected by the problem (see [`grid_dimension_issues`](@ref) for more details on this check);
    2. The grid has all of the named cell/facet/edge/vertex sets that the problem expects (such as a named boundary like `:support`, a named region like `:specimen`, or the cell set (e.g. `:porous`) that a field is defined `on`), for every distinct phase of the simulation for which they are required (see [`region_grid_issues`](@ref) for more details on this check);
    3. Whether there are any parts of the grid that are not covered by any volume (as opposed to boundary) term of the equations in the problem, among the cells on which each equation's test field is defined (see [`coverage_issues`](@ref) for more details on this check);
    4. The terms that read a field defined on only part of the body stay on just that part. A volume term that is restricted to one part of the domain lies inside the field's domain, and a boundary term's facet set has some non-zero number of facets in it (see [`domain_issues`](@ref) for more details on this check);
    5. The (effective) radius of any nonlocal weighting kernel is larger than the largest cell of the grid (see [`nonlocal_grid_issues`](@ref) for more details on this check).

The function returns a list of messages that describe any issues found with the grid. If a region has a problem over several phases of boundary conditions, it is reported only once to make the message list easier to parse. If there are no issues, an empty list is returned and the check has passed.
"""
function grid_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]

    # The grid must sit in three dimensions the way the problem's dimensionality reduction specifies
    append!(messages, grid_dimension_issues(grid, problem))

    # Boundary conditions appropriately name the regions that are required, in every phase (inclusive of phases where those boundary conditions are released).
    for phase in problem_phases(problem)
        for entry in phase.conditions
            for region in condition_regions(entry)
                append!(messages, region_grid_issues(grid, region))
            end
        end
    end

    # The terms that are required for the weak form name cell sets (volume terms) or facet sets (boundary terms).
    facet_set_names = keys(Ferrite.getfacetsets(grid))
    cell_set_names = keys(Ferrite.getcellsets(grid))
    # Go through each term of the weak form and check that the grid has the named set that it requires.
    for (_, term) in weak_form_terms(problem)
        # Extract the domain
        domain = term_domain(term)
        # If the domain is unspecified, continue onwards.
        if domain === nothing
            continue
        # If it's a volume term and the grid doesn't have a cell set matching the required name, add an error message
        elseif is_volume_term(term) && !(String(domain) in cell_set_names)
            push!(messages, "the grid has no cell set named $domain")
        # If it's a boundary term and the grid doesn't have a facet set matching the required name, add an error message
        elseif is_boundary_term(term) && !(String(domain) in facet_set_names)
            push!(messages, "the grid has no facet set named $domain")
        end
    end

    # Every field defined on part of the body names the cell set that is its domain.
    # (We test the domain itself, since inference cannot see that a restricted field's
    # domain is never `nothing`.)
    for field in restricted_fields(problem)
        domain = field_domain(field)
        if domain isa Symbol && !(String(domain) in cell_set_names)
            push!(messages, "the grid has no cell set named $domain")
        end
    end

    # Every cell on which an equation's test field is defined must be covered by some
    # volume term of the equation, and the terms that read a restricted field must stay on
    # its domain (the sets they use must exist for these to be checked).
    if isempty(messages)
        append!(messages, coverage_issues(grid, problem))
        append!(messages, domain_issues(grid, problem))
    end

    # A nonlocal average must have a weighted-averaging kernel with a(n effective) radius bigger than the largest cell (otherwise the behaviour within this cell would be local).
    append!(messages, nonlocal_grid_issues(grid, problem))

    # A region named in several phases is reported once to make the message list easier to parse.
    return unique(messages)
end


"""
    grid_dimension_issues(grid, problem)

This function returns a message when the `grid` does not have the spatial dimensions that were expected from the dimensional reduction specified in `problem` (see [`mesh_dimension`](@ref)). It will then list the reductions that are suitable it. In the cae of an axisymmetric problem, the function also checks whether any nodes are located at a negative radius, and throws an error if so.
As constitituive models are typically three-dimensional, a three-dimensional grid will function happily. However, a grid of fewer than three dimensions will throw an error unless an approrpriate reduction is supplied. In this case, there is typically more than one "legitimate" interpretation of what the fields represent, so the program will demand that they be specified rather than assume them.
"""
function grid_dimension_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    # Declare the messages array
    messages = String[]
    # Get the redcution of the problem and the dimension of the grid
    reduction = dimensional_reduction(problem)
    dimension = Ferrite.getspatialdim(grid)

    # The mesh must have as many coordinates as the reduction places on physical axes.
    if dimension != mesh_dimension(reduction)
        choices = join(reductions_for_dimension(dimension), ", ")
        push!(
            messages,
            "the grid is $(dimension)-dimensional, but the problem declares " *
                "reduction = $(reduction_label(reduction)), which needs a " *
                "$(mesh_dimension(reduction))-dimensional grid; please choose from: " *
                "$choices",
        )
    end

    # A body of revolution is meshed in its meridian plane, at radii r = X_1 ≥ 0.
    if reduction isa Axisymmetric
        radii = (Ferrite.get_node_coordinate(node)[1] for node in Ferrite.getnodes(grid))
        negative = count(r -> r < 0.0, radii)
        if negative > 0
            push!(
                messages,
                "the problem is Axisymmetric(), whose first coordinate is the radius, " *
                    "but $negative node(s) of the grid lie at a negative radius",
            )
        end

        # An integral average over a body of revolution runs over rings, not over the meridian plane, which the neighbour lists do not yet weight, hence throw an error message if any nonlocal averages are present.
        if !isempty(nonlocal_averages(problem))
            push!(
                messages,
                "nonlocal averages are not yet implemented under Axisymmetric(); it is currently better to implement the nonlocal variable as an implicit-gradient field instead",
            )
        end
    end
    return messages
end


"""
    check_grid_dimension(grid, problem)

This function checks that the dimensions of the `grid` match those of the reduction specified in `problem` (see [`grid_dimension_issues`](@ref) for further details), and throws an `ArgumentError` when it doesn't. If the check passes, the function returns nothing.
"""
function check_grid_dimension(grid::Ferrite.AbstractGrid, problem::Problem)
    # Extract the messages from the grid_dimension_issues function
    messages = grid_dimension_issues(grid, problem)
    # If it isn't empty, throw an ArgumentError with the messages joined together
    if !isempty(messages)
        throw(ArgumentError(join(messages, "\n")))
    end
    return nothing
end


"""
    cell_set_cells(grid, domain)

XXXX Return the cells of the cell set `domain` of `grid` as a `Set`, or every cell of
`grid` when `domain` is `nothing` (which is how both a term and a field say that they
cover the whole body).
"""
function cell_set_cells(grid::Ferrite.AbstractGrid, domain::Union{Symbol,Nothing})
    if domain === nothing
        return Set(1:Ferrite.getncells(grid))
    end
    # Ferrite keys its sets by strings, while Hamersley names them with symbols.
    return Set(Ferrite.getcellset(grid, String(domain)))
end


"""
    term_cells(grid, term)

This function returns the cells over which the `term` (which is volumetric) is integrated on `grid`. This could be every cell in the grid, or if it is restricted to only part of the grid, just those cells.
"""
term_cells(grid::Ferrite.AbstractGrid, term::Term) = cell_set_cells(grid, term_domain(term))


"""
    field_cells(grid, field)

This function returns the cells of `grid` on which `field` is defined (i.e. its domain). It could be every cell in the grid, or a subset of cells on which it was declared `on`.
"""
field_cells(grid::Ferrite.AbstractGrid, field::Field) =
    cell_set_cells(grid, field_domain(field))


"""
    volume_terms(equation)

Return the terms that are in `equation` that are volume terms.
"""
volume_terms(equation::Equation) =
    Term[term for term in equation_terms(equation) if term isa Term && is_volume_term(term)]


"""
    coverage_issues(grid, problem)

XXXX Return a message for every equation of `problem` that has volume terms, but none on
some of the cells of `grid` on which its test field is defined (every cell, or the cells
of the field's domain, see `Field`'s `on`). The equation's rows there (those of the test
field's degrees of freedom on those cells) would receive nothing from the body, which is
usually a material given on cell sets that leave a gap. Cells off the test field's
domain carry none of its degrees of freedom, so they need no term.
"""
function coverage_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]
    for equation in problem.equations
        terms = volume_terms(equation)
        if isempty(terms)
            continue
        end

        # The cells the equation must cover are those of its test field's domain (an
        # undeclared test field is reported by the formulation verification, so we take
        # every cell for it here).
        field = field_by_name(problem, test_field(equation))
        required = if field === nothing
            Set(1:Ferrite.getncells(grid))
        else
            field_cells(grid, field)
        end

        # The cells no volume term reaches, of which we name the first few.
        covered = reduce(union, [term_cells(grid, term) for term in terms])
        uncovered = sort!(collect(setdiff(required, covered)))
        if !isempty(uncovered)
            shown = join(first(uncovered, 5), ", ")
            more = length(uncovered) > 5 ? ", …" : ""
            push!(
                messages,
                "equation $(equation_name(equation)) has no volume term on " *
                    "$(length(uncovered)) cell(s) ($shown$more), so its rows there would " *
                    "be empty; check the cell sets its terms are restricted to",
            )
        end
    end
    return messages
end


"""
    domain_issues(grid, problem)

XXXX Return a message for every term of `problem` (natural conditions included) that
reads a field defined on part of the body (see [`term_fields`](@ref)) but does not stay on
the field's domain: a volume term restricted to a cell set with cells outside the domain,
or a term on a facet set none of whose facets belongs to a cell of the domain.

A volume term written without `on` is reported by the formulation verification instead
(see [`verification_field_domains`](@ref)), since that needs no grid. A facet set may reach
beyond the domain: a set drawn around the whole specimen acts on the part of it that bounds
the domain, and only a set with no facet there at all is a mistake.
"""
function domain_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]
    assumption = kinematic_assumption(problem)
    for (label, test_field, term, _) in tested_terms(problem)
        domain = term_domain(term)
        if domain === nothing
            continue
        end

        # The restricted fields the term reads, with the cells of their domains.
        # (Undeclared fields are reported by the formulation verification, and skipped.)
        fields_read = [
            field_by_name(problem, name) for
            name in term_fields(term, test_field, assumption)
        ]
        restricted = [
            field for
            field in fields_read if field !== nothing && field_domain(field) !== nothing
        ]
        for field in restricted
            inside = field_cells(grid, field)

            # A volume term must lie inside the domain, cell by cell.
            if is_volume_term(term)
                outside = length(setdiff(term_cells(grid, term), inside))
                if outside > 0
                    push!(
                        messages,
                        "$label is integrated over the cell set $domain and reads field " *
                            "$(field_name(field)), which is defined only on the cell set " *
                            "$(field_domain(field)), but $outside cell(s) of $domain " *
                            "lie outside $(field_domain(field))",
                    )
                end

            # A term on facets must reach the domain through at least one facet.
            elseif is_boundary_term(term)
                facets = Ferrite.getfacetset(grid, String(domain))
                if !any(facet -> first(facet.idx) in inside, facets)
                    push!(
                        messages,
                        "$label acts on the facet set $domain, which has no facet on the " *
                            "cell set $(field_domain(field)), where field " *
                            "$(field_name(field)) is defined",
                    )
                end
            end
        end
    end
    return messages
end


"""
    region_overlaps(grid, problem)

XXXX Return a message for every pair of volume terms of one equation that look like
materials
given on overlapping cell sets: both restricted to cell sets that share cells, with the
same test side, and with fluxes that are the same output of a law (of two bindings, or of
one given twice). This is reported as a warning, since a composite (reinforcement smeared
over a matrix, say) is written the same way.
"""
function region_overlaps(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]
    for equation in problem.equations
        terms = [term for term in volume_terms(equation) if term_domain(term) !== nothing]
        for (k, a) in enumerate(terms), b in terms[(k + 1):end]
            if !plays_same_material_role(a, b)
                continue
            end
            shared = intersect(term_cells(grid, a), term_cells(grid, b))
            if !isempty(shared)
                push!(
                    messages,
                    "equation $(equation_name(equation)) integrates two materials on " *
                        "the $(length(shared)) cell(s) shared by $(term_domain(a)) and " *
                        "$(term_domain(b)); their contributions add there",
                )
            end
        end
    end
    return messages
end


"""
    plays_same_material_role(a, b)

XXXX Return `true` when the terms `a` and `b` pair the same test side with the same
output of a law, or both with an inertial force, as the materials of different parts of one
body do (and as one material given twice does).
"""
function plays_same_material_role(a::Term, b::Term)
    flux_a, flux_b = term_flux(a), term_flux(b)
    same_test = isequal(term_test(a), term_test(b))

    # The inertia of two materials plays the same role when it is tested alike.
    if flux_a isa InertialForce && flux_b isa InertialForce
        return same_test
    end
    if !(flux_a isa ConstitutiveOutput && flux_b isa ConstitutiveOutput)
        return false
    end
    same_output = flux_a.name === flux_b.name
    return same_test && same_output
end


"""
    nonlocal_grid_issues(grid, problem)

XXXX Return a message for every nonlocal average of `problem` whose interaction radius is no
larger than the largest cell of `grid`: its neighbourhood would hold only the points of one
or two cells, so the average would not be resolved (a radius of several cells is usual).
"""
function nonlocal_grid_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]
    averages = nonlocal_averages(problem)
    if isempty(averages)
        return messages
    end

    # One measure of the mesh serves every average.
    h = largest_cell_diameter(grid)
    for average in averages
        R = interaction_radius(average.kernel)
        if R <= h
            push!(
                messages,
                "the nonlocal average with $(average.kernel) reaches $R, which is not " *
                    "beyond the largest cell (diameter $h); use a radius of several cells",
            )
        end
    end
    return messages
end


"""
    largest_cell_diameter(grid)

XXXX Return the largest distance between two nodes of any cell of `grid`.
"""
function largest_cell_diameter(grid::Ferrite.AbstractGrid)
    h = 0.0
    for cell_index in 1:Ferrite.getncells(grid)
        coordinates = Ferrite.getcoordinates(grid, cell_index)
        for a in coordinates, b in coordinates
            h = max(h, norm(a - b))
        end
    end
    return h
end


"""
    region_grid_issues(grid, region)

This function checks whether all of the `region`s expected in the problem formulation are provided by the `grid`. It checks facets (surfaces in 3D and curves in 2D), edges (the intersection of facets in 3D) and vertices (the corners of cells in 2D and 3D). Each of these are distinct types, and the function dispatches to the appropriate check. In the event that any expected regions are missing, it returns an error message.
"""
function region_grid_issues(grid::Ferrite.AbstractGrid, region::FacetSet)
    # Declare the message array
    messages = String[]
    # Match the region name (which is a Symbol) to the facet sets of the grid (which are Strings), and push an error message if it is not found.
    if !(String(region.name) in keys(Ferrite.getfacetsets(grid)))
        push!(messages, "the grid has no facet set named $(region.name)")
    end
    return messages
end

function region_grid_issues(grid::Ferrite.AbstractGrid, region::VertexSet)
    # Declare the message array
    messages = String[]
    # Match the region name (which is a Symbol) to the vertex sets of the grid (which are Strings), and push an error message if it is not found.
    if !(String(region.name) in keys(Ferrite.getvertexsets(grid)))
        push!(messages, "the grid has no vertex set named $(region.name)")
    end
    return messages
end

function region_grid_issues(grid::Ferrite.AbstractGrid, region::EdgeSet)
    # Declare the message array
    messages = String[]

    # Edges are a region of their own only in 3D; in 2D the facets are the edges. If the user tries to use an EdgeSet in 2D, we throw an error message.
    if Ferrite.getspatialdim(grid) != 3
        push!(
            messages,
            "$(region_label(region)) needs a 3D grid; in 2D the facets are the edges, so " *
                "use a FacetSet",
        )
        return messages
    end

    # Ferrite grids don't have named edge sets, so they have to be inferred from the intersection of two facet sets. If the user has not provided two facet sets, we throw an error message.
    if region.between === nothing
        push!(
            messages,
            "the grid cannot provide $(region_label(region)): Ferrite grids carry no " *
                "named edge sets, so give the edge as the meeting of two facet sets, " *
                "EdgeSet(:first, :second)",
        )
    else
        # If the user has provided two facet sets, we check that they exist on the grid. If they do not, we throw an error message.
        for name in region.between
            append!(messages, region_grid_issues(grid, FacetSet(name)))
        end
    end
    return messages
end


"""
    validate_grid(grid, problem)

XXXX Throw an `ArgumentError` listing every issue of `problem` on `grid` (see
[`grid_issues`](@ref)), and warn of every pair of materials given on overlapping cell sets
(see [`region_overlaps`](@ref)).
"""
function validate_grid(grid::Ferrite.AbstractGrid, problem::Problem)
    # We report every issue at once, rather than only the first.
    messages = grid_issues(grid, problem)
    if !isempty(messages)
        throw(ArgumentError(join(messages, "\n")))
    end

    # An overlap may be intended, so it does not stop the compilation.
    for message in region_overlaps(grid, problem)
        @warn message
    end
    return nothing
end
