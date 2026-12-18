#=
YYYY
Grids.

Hamersley takes its meshes as Ferrite grids with named cell, facet and vertex sets,
wherever they come from: the `Meshing` submodule, Ferrite's own `generate_grid`, or a
user's file. This file checks that a grid provides every set and region a problem refers
to, and that the terms of each equation cover every cell between them: a material given
on cell sets that leave a gap would leave rows of the tangent empty there. Two volume terms
with the same material role in one equation must have disjoint domains. It also checks that the grid has the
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
    4. Volume terms with the same material role in one equation have disjoint domains (see [`region_overlaps`](@ref)).
    5. The terms that read a field defined on only part of the body stay on just that part. A volume term that is restricted to one part of the domain lies inside the field's domain, and a boundary term's facet set has some non-zero number of facets in it (see [`domain_issues`](@ref) for more details on this check);
    6. The (effective) radius of any nonlocal weighting kernel is larger than the largest cell of the grid (see [`nonlocal_grid_issues`](@ref) for more details on this check);
    7. The direction of every shear load is "sufficiently far" enough from the normal of all of the facet its applied to. This ensure that its projection onto the facet isn't degenerate (see [`shear_direction_issues`](@ref) for more details on this check);
    8. All of the frames in which the tangential components of a boundary condition are written give at least one tangential component at every point of all the facets contained in the appropriate boundary set (see [`frame_set_issues`](@ref) for more details on this check).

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
        append!(messages, region_overlaps(grid, problem))
    end

    # A nonlocal average must have a weighted-averaging kernel with a(n effective) radius bigger than the largest cell (otherwise the behaviour within this cell would be local).
    append!(messages, nonlocal_grid_issues(grid, problem))

    # The direction of a shear load should not be close-to-parallel to the normal of any facet it is acting on.
    if isempty(messages)
        append!(messages, shear_direction_issues(grid, problem))
        append!(messages, frame_set_issues(grid, problem))
        append!(messages, essential_normal_set_issues(grid, problem))
        append!(messages, periodic_grid_issues(grid, problem))
    end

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

This function returns the cells that belong to a `domain` in the `grid` as a set. If `domain` is nothing then a set with all of the cells is returned.
"""
function cell_set_cells(grid::Ferrite.AbstractGrid, domain::Union{Symbol,Nothing})
    # If the domain is nothing, all of the cells are in the set
    if domain === nothing
        return Set(1:Ferrite.getncells(grid))
    end
    # Ferrite uses strings to indicate the names of sets of cells, but Hamersley uses Symbols, so there is a conversion before they are passed to Ferrite. The result is then returned as a Set.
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

This function checks whether all of the (volume terms of the) equations declared in `problem` are defined over the cells which make up the `domain` for which its corresponding field is defined.
"""
function coverage_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    # Create the messages array
    messages = String[]
    # Loop through every equation specified in the problem
    for equation in problem.equations
        # Get the volume terms of the equation. If there are none, continue to the next equation.
        terms = volume_terms(equation)
        if isempty(terms)
            continue
        end

        # We get all of the cells that are covered by a given field's domain. If it is undeclared, we take the entire grid.
        field = field_by_name(problem, test_field(equation))
        required = if field === nothing
            Set(1:Ferrite.getncells(grid))
        else
            field_cells(grid, field)
        end

        # If there are cells that don't have any volume term being integrated over them, then we report an error. We only do this ffor the first few, as this is sufficient to diagnose an issue.
        covered = reduce(union, [term_cells(grid, term) for term in terms])
        # The uncovered cells (which are the problematic ones) are the difference between the required cells and those that we have verified to be covered.
        uncovered = sort!(collect(setdiff(required, covered)))
        # If there are any entries in the uncovered set, then we report the error.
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

This function checks that for all of the terms that are found in a `problem`, the cells and facets over which the field is defined are coherent with the declared domain for that field.
"""
function domain_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    # Get the messages array
    messages = String[]
    # Get the relevant kinematic assumption made for the problem
    assumption = kinematic_assumption(problem)
    # Loop through all of the labels/test fields/terms of the problem
    for (label, test_field, term, _) in tested_terms(problem)
        # Get the domain of the term
        domain = term_domain(term)
        # If the domain is nothing, continue on to the next term (we automatically have full coverage)
        if domain === nothing
            continue
        end

        # Here we only need to consider the "restricted" fields, that is those that are only defined on part of the grid.
        fields_read = [
            field_by_name(problem, name) for
            name in term_fields(term, test_field, assumption)
        ]
        restricted = [
            field for
            field in fields_read if field !== nothing && field_domain(field) !== nothing
        ]
        # Now, we loop through each restricted field
        for field in restricted
            # Get the cells that are inside the field's domain.
            inside = field_cells(grid, field)

            # For a given term in the field, check if it is a volume term.
            if is_volume_term(term)
                # Check if the term is outside the field's domain. If it is, we report an error message.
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

            # In the case that the term is on a facet, it has to be on at at least one facet that is on the boundary of the domain.
            elseif is_boundary_term(term)
                # Get the list of facets that belong to the domain
                facets = Ferrite.getfacetset(grid, String(domain))
                # If there is no facet that is part of the boundary of the domain, then throw an error.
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

    # An essential condition on a field defined on part of the body acts on the part
    # of its region that bounds the field's domain (Ferrite keeps only the entities of the
    # cells that carry the field), so its region must reach the domain somewhere.
    append!(messages, essential_domain_issues(grid, problem))
    return messages
end


"""
    essential_domain_issues(grid, problem)

XXXX Return a message for every essential condition, in any phase of `problem`, on a
field defined on part of the body whose region has no entity (facet, edge or vertex) on a
cell of the field's domain, so that it would constrain nothing.
"""
function essential_domain_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    # Get the messages array
    messages = String[]
    # Loop through each boundary condition
    for bc in written_conditions(problem)
        # If the boundary condition isn't an Essential condition, continue
        if !(bc isa EssentialBC)
            continue
        end

        # Any field that's defined over the entire body will necessarily be defined over its appropriate region. Only fields defined on part of the body can be incorrectly defined on the wrong region.
        field = field_by_name(problem, bc_field(bc))
        if field === nothing || field_domain(field) === nothing
            # The field is defined everywhere, proceed
            continue
        end
        # The field isn't defined everywhere, get which cells belong to it
        inside = field_cells(grid, field)
        entities = region_entities(grid, bc_region(bc))
        if !any(entity -> entity_cell(entity) in inside, entities)
            push!(
                messages,
                "an essential condition on field $(field_name(field)) acts on " *
                    "$(region_label(bc_region(bc))), which has no facet, edge or vertex " *
                    "on the cell set $(field_domain(field)), where the field is defined",
            )
        end
    end
    return messages
end


"""
    region_overlaps(grid, problem)

Report each pair of volume terms in one equation that play the same material role
on shared cells. A term without an explicit domain covers the whole grid.
"""
function region_overlaps(grid::Ferrite.AbstractGrid, problem::Problem)
    # Get the message vector
    messages = String[]
    # Loop through each equation in the problem
    for equation in problem.equations
        terms = volume_terms(equation)
        for (k, a) in enumerate(terms), b in terms[(k + 1):end]
            plays_same_material_role(a, b) || continue
            shared = intersect(term_cells(grid, a), term_cells(grid, b))
            if !isempty(shared)
                push!(
                    messages,
                    "equation $(equation_name(equation)) has overlapping material terms " *
                        "on $(length(shared)) cell(s) shared by $(something(term_domain(a), "the whole grid")) " *
                        "and $(something(term_domain(b), "the whole grid"))",
                )
            end
        end
    end
    return messages
end


"""
    plays_same_material_role(a, b)

This function returns `true` when `a` and `b` are doing the same thing in some sense (specifically they are pairing the same test functions with the same output/inertia etc).
"""
function plays_same_material_role(a::Term, b::Term)
    # Get the two fluxes associated with a and b
    flux_a, flux_b = term_flux(a), term_flux(b)
    # Check whether the fluxes are being tested against the same expression
    same_test = isequal(term_test(a), term_test(b))

    # We also check the case that the fluxes are inertias. If they are we return that it's the same test (in a weak form sense)
    if flux_a isa InertialForce && flux_b isa InertialForce
        return same_test
    end
    # If we don't have both fluxes as constitutive outputs, then we can return false (we're not overlapping two things that shouldn't be overlapped)
    if !(flux_a isa ConstitutiveOutput && flux_b isa ConstitutiveOutput)
        return false
    end
    # If the outputs have the same name (e.g. both sigma, we take out it that they are the same thing and therefore we need to return that fact)
    same_output = flux_a.name === flux_b.name
    return same_test && same_output
end


"""
    nonlocal_grid_issues(grid, problem)

This function checks whether any of the cells in `grid` are too big to allow nonlocal effects to occur, by finding the largest cell diameter and then checking that all of the effective radii of the averaging kernels are larger than this diameter.
"""
function nonlocal_grid_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    # Get the message array
    messages = String[]
    # Get the nonlocal averaging kernels that will be used
    averages = nonlocal_averages(problem)
    # If there are no averages, there is no problem
    if isempty(averages)
        return messages
    end

    # Get the largest cell diameter.
    h = largest_cell_diameter(grid)
    # Loop through all of the averageing kernels
    for average in averages
        # Get the effective radius of the kernel
        R = interaction_radius(average.kernel)
        # If the radius is smaller than the biggest cell diameter, throw an error (because this cell won't experience any nonlocal behaviour)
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

This function returns the largest distance between any two nodes of an cell that belongs to `grid`. This is the largest possible interpretation of "diameter".
"""
function largest_cell_diameter(grid::Ferrite.AbstractGrid)
    # Assume the diamater starts at zero
    h = 0.0
    # Loop through each cell in the grid
    for cell_index in 1:Ferrite.getncells(grid)
        # Get the coordinates of the nodes of the curent cell
        coordinates = Ferrite.getcoordinates(grid, cell_index)
        # Go through all the pairs of nodes and find the largest distance in the Euclidian norm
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

        # Two facet sets that exist but never meet name no edge at all, which is almost
        # certainly a mistyped set rather than an intended empty region.
        if isempty(messages) && isempty(region_entities(grid, region))
            first_name, second_name = region.between
            push!(
                messages,
                "the facet sets $first_name and $second_name share no edge, so " *
                    "$(region_label(region)) is empty",
            )
        end
    end
    return messages
end


"""
    validate_grid(grid, problem)

Throw an `ArgumentError` listing all issues returned by [`grid_issues`](@ref).
"""
function validate_grid(grid::Ferrite.AbstractGrid, problem::Problem)
    # We report every issue at once, rather than only the first.
    messages = grid_issues(grid, problem)
    if !isempty(messages)
        throw(ArgumentError(join(messages, "\n")))
    end
    return nothing
end


# ---------------------------------------------------------------------------------------- #
# ----------------------------------- Shear directions ----------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    MINIMUM_SHEAR_PROJECTION

XXXX The smallest length that the projection of a unit shear direction onto a facet may
have, ``\\lVert (I - n_0 \\otimes n_0) \\, \\hat{d} \\rVert``, which is the sine of the
angle between the direction and the normal. Below it (an angle of about half a degree) the
direction of the projection is decided by round-off and by the faceting of a curved
surface rather than by the user, so the grid check reports it.
"""
const MINIMUM_SHEAR_PROJECTION = 1.0e-2


"""
    shear_direction_issues(grid, problem)

XXXX Return a message for every natural condition on [`Tangential`](@ref) components with a
direction ``d`` whose projection onto some facet of its region is too short to have a
direction of its own (see [`MINIMUM_SHEAR_PROJECTION`](@ref)): ``d`` (nearly) parallel to
the normal there. The normals are the lifted reference normals at the points of a facet
quadrature rule, as the kernels see them, and the message names the region and the facet
where the projection is shortest.
"""
function shear_direction_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]
    reduction = dimensional_reduction(problem)
    facet_sets = Ferrite.getfacetsets(grid)
    for bc in written_conditions(problem)
        # Only shear loads with a direction, on facet sets that the grid has, are checked
        # (a missing set, and a direction of zero length, are reported elsewhere).
        selection = bc_components(bc)
        name = facet_set_name(bc_region(bc))
        if !(bc isa NaturalBC && selection isa Tangential) ||
            selection.direction === nothing ||
            name === nothing ||
            !haskey(facet_sets, String(name)) ||
            all(iszero, selection.direction)
            continue
        end

        # The unit direction d̂, and the facet where its projection is shortest.
        d = Vec{PHYSICAL_DIMENSION}(selection.direction)
        d_hat = d / norm(d)
        shortest, worst = Inf, nothing
        for facet in facet_sets[String(name)]
            for n in lifted_facet_normals(grid, facet, reduction)
                length_of_projection = norm(projected_direction(d_hat, n))
                if length_of_projection < shortest
                    shortest, worst = length_of_projection, facet
                end
            end
        end

        # A projection shorter than the tolerance has no reliable direction.
        if worst !== nothing && shortest < MINIMUM_SHEAR_PROJECTION
            cell, local_facet = worst.idx
            push!(
                messages,
                "the shear direction $(selection.direction) of a natural condition on " *
                    "field $(bc_field(bc)) on $(region_label(bc_region(bc))) is (nearly) " *
                    "parallel to the normal of facet $local_facet of cell $cell, so its " *
                    "projection onto the face has no direction; choose a direction that " *
                    "lies along the face",
            )
        end
    end
    return messages
end


"""
    lifted_facet_normals(grid, facet, reduction)

XXXX Return the outward reference normals of the facet `facet` of `grid`, lifted into three
dimensions by `reduction`, at the points of a facet quadrature rule of degree 2 (enough to
see a curved facet of a quadratic cell turn).
"""
lifted_facet_normals(
    grid::Ferrite.AbstractGrid,
    facet::Ferrite.FacetIndex,
    reduction::AbstractDimensionalReduction,
) = last.(lifted_facet_points(grid, facet, reduction))


"""
    lifted_facet_points(grid, facet, reduction)

XXXX Return the reference positions and outward reference normals of the facet `facet` of
`grid`, each lifted into three dimensions by `reduction` as the kernels lift them, as
pairs, at the points of a facet quadrature rule of degree 2.
"""
function lifted_facet_points(
    grid::Ferrite.AbstractGrid,
    facet::Ferrite.FacetIndex,
    reduction::AbstractDimensionalReduction,
)
    # The facet's geometry is that of its cell, described by the cell's own interpolation.
    cell_index, local_facet = facet.idx
    cell = Ferrite.getcells(grid, cell_index)
    geometry = Ferrite.geometric_interpolation(typeof(cell))
    rule = Ferrite.FacetQuadratureRule{Ferrite.getrefshape(cell)}(2)
    values = Ferrite.FacetValues(rule, geometry, geometry)
    coordinates = Ferrite.getcoordinates(grid, cell_index)
    Ferrite.reinit!(values, cell, coordinates, local_facet)

    # Each position and normal is lifted as the kernels lift it.
    axes = Val(mesh_axes(reduction))
    points = [
        (
            embed_vector(Ferrite.spatial_coordinate(values, point, coordinates), axes),
            lift_normal(reduction, Ferrite.getnormal(values, point)),
        ) for point in 1:Ferrite.getnquadpoints(values)
    ]
    return points
end


# ---------------------------------------------------------------------------------------- #
# --------------------------------- Frames of facet sets --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    FRAME_TOLERANCE

XXXX The tolerance with which the grid check compares the normals of a set for flatness,
and the tangent of a [`PrescribedFrame`](@ref) with a unit vector normal to the facet (and,
on a two-dimensional mesh, in its plane).
"""
const FRAME_TOLERANCE = 1.0e-6


"""
    frame_set_issues(grid, problem)

XXXX Return a message for every natural condition of `problem` whose tangential components
are written in a frame (see [`FrameComponents`](@ref)) that gives no first tangent, or an
unreliable one, somewhere on its facet set in `grid`, naming the frame and the first facet
where it fails (see [`frame_issues_at`](@ref) and [`automatic_frame_issue`](@ref)). A
condition on the normal component alone needs no tangent and is not checked.
"""
function frame_set_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]
    reduction = dimensional_reduction(problem)
    facet_sets = Ferrite.getfacetsets(grid)
    for bc in written_conditions(problem)
        # Only natural conditions on tangential frame components of a well-formed frame,
        # on facet sets that the grid has, are checked.
        selection = bc_components(bc)
        name = facet_set_name(bc_region(bc))
        if !(bc isa NaturalBC && selection isa FrameComponents) ||
            !selects_tangential(selection) ||
            !isempty(frame_issues(selection.frame)) ||
            name === nothing ||
            !haskey(facet_sets, String(name))
            continue
        end
        facets = facet_sets[String(name)]
        label =
            "the frame $(frame_label(selection.frame)) of a natural condition on field " *
            "$(bc_field(bc)) on $(region_label(bc_region(bc)))"

        # An automatic frame is checked over the whole set at once.
        if selection.frame isa AutomaticFrame
            issue = automatic_frame_issue(grid, facets, reduction)
            if issue !== nothing
                push!(messages, "$label $issue")
            end
            continue
        end

        # Any other frame is checked point by point, and reported at its first failure.
        # The frame is built on the user's normal ν = s N, as the kernels build it.
        rule = frame_tangent_rule(selection.frame, reduction)
        axes = mesh_axes(reduction)
        s = normal_sign(sign_convention(problem))
        failure = nothing
        for facet in facets, (X, n) in lifted_facet_points(grid, facet, reduction)
            issue = frame_issues_at(rule, s*n, X, axes)
            if issue !== nothing
                cell, local_facet = facet.idx
                failure = "$issue (facet $local_facet of cell $cell)"
                break
            end
        end
        if failure !== nothing
            push!(messages, "$label $failure")
        end
    end
    return messages
end


"""
    periodic_grid_issues(grid, problem)

XXXX Return a message for every periodic condition of `problem` whose mirror and image do
not pair up facet by facet in `grid` (Ferrite's `collect_periodic_facets` finds no match
for some facet, or the sets have different numbers of facets).
"""
function periodic_grid_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]
    for bc in written_conditions(problem)
        bc isa PeriodicBC || continue
        issue = periodic_pairing_issue(grid, bc)
        if issue !== nothing
            push!(
                messages,
                "the periodic condition on field $(bc_field(bc)) cannot pair " *
                    "$(regions_label(bc)): $issue",
            )
        end
    end
    return messages
end


"""
    periodic_pairing_issue(grid, bc)

XXXX Return why the facets of the mirror and image of the periodic condition `bc` do not pair
up in `grid`, or `nothing`.
"""
function periodic_pairing_issue(grid::Ferrite.AbstractGrid, bc::PeriodicBC)
    mirror = Ferrite.getfacetset(grid, String(bc.mirror.name))
    image = Ferrite.getfacetset(grid, String(bc.image.name))
    if length(mirror) != length(image)
        return "they have $(length(mirror)) and $(length(image)) facets"
    end
    try
        Ferrite.collect_periodic_facets(grid, mirror, image, bc.transform)
    catch error
        return sprint(showerror, error)
    end
    return nothing
end


"""
    KINK_ANGLE

XXXX The angle (30°) beyond which two facets of one facet set that meet at a vertex count
as a kink, where an averaged nodal normal is no longer a sensible normal for a `Normal()` or
`Tangential()` essential condition (see [`essential_normal_set_issues`](@ref)). The facets
of a curved set discretised with any reasonable number of elements meet at much smaller
angles.
"""
const KINK_ANGLE = π / 6


"""
    essential_normal_set_issues(grid, problem)

XXXX Return a message for every essential condition of `problem` on a [`Normal`](@ref) or
[`Tangential`](@ref) selection whose facet set in `grid` has a kink: a vertex where two of
its facets meet at more than [`KINK_ANGLE`](@ref). Such a condition is imposed with one
normal per node, averaged over the facets that meet there, which means nothing at a
corner; the set should be split into one condition per face, which are solved together
where they meet. The message names the first such vertex.
"""
function essential_normal_set_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]
    reduction = dimensional_reduction(problem)
    for bc in written_conditions(problem)
        selection = bc_components(bc)
        region = bc_region(bc)
        if !(bc isa EssentialBC) || !(selection isa Union{Normal,Tangential}) ||
            !(region isa FacetSet)
            continue
        end
        X = set_kink(grid, region_entities(grid, region), reduction)
        if X !== nothing
            push!(
                messages,
                "an essential condition on the $(nameof(typeof(selection)))() components " *
                    "of field $(bc_field(bc)) acts on $(region_label(region)), which has a " *
                    "kink at X = $(Tuple(X)), where its facets meet at more than " *
                    "$(round(Int, rad2deg(KINK_ANGLE)))°; a normal averaged there means " *
                    "nothing, so split the set into one condition per face",
            )
        end
    end
    return messages
end


"""
    set_kink(grid, facets, reduction)

XXXX Return the position of the first vertex of the facets `facets` of `grid` at which two of
them meet at more than [`KINK_ANGLE`](@ref), or `nothing`. The normal of each facet is
taken at the vertex itself (Ferrite's `weighted_normal`), lifted by `reduction`.
"""
function set_kink(grid::Ferrite.AbstractGrid, facets, reduction::AbstractDimensionalReduction)
    normals = Dict{Int,Vector{Ferrite.Vec{3,Float64}}}()
    for (cell_index, local_facet) in facets
        cell = Ferrite.getcells(grid, cell_index)
        geometry = Ferrite.geometric_interpolation(typeof(cell))
        shape = Ferrite.getrefshape(cell)
        coordinates = Ferrite.getcoordinates(grid, cell_index)
        ξ = Ferrite.reference_coordinates(geometry)
        for local_vertex in Ferrite.reference_facets(shape)[local_facet]
            J = sum(
                Ferrite.otimes(
                    coordinates[g],
                    Ferrite.reference_shape_gradient(geometry, ξ[local_vertex], g),
                ) for g in eachindex(coordinates)
            )
            n = lift_normal(reduction, Ferrite.weighted_normal(J, shape, local_facet))
            node = Ferrite.get_node_ids(cell)[local_vertex]
            push!(get!(normals, node, Ferrite.Vec{3,Float64}[]), n / norm(n))
        end
    end
    for node in sort!(collect(keys(normals)))
        at_node = normals[node]
        for a in at_node, b in at_node
            if dot(a, b) < cos(KINK_ANGLE)
                return Ferrite.get_node_coordinate(grid, node)
            end
        end
    end
    return nothing
end


"""
    automatic_frame_issue(grid, facets, reduction)

XXXX Return a description of why an [`AutomaticFrame`](@ref) cannot be used on the facets
`facets` of `grid`, or `nothing`. On a mesh of fewer than three dimensions it always can.
On a three-dimensional mesh the set must be flat, its normals all within
[`FRAME_TOLERANCE`](@ref) of each other, and all choose the same dominant axis (see
[`cyclic_tangent`](@ref)), or its first tangent would jump from facet to facet.
"""
function automatic_frame_issue(
    grid::Ferrite.AbstractGrid,
    facets,
    reduction::AbstractDimensionalReduction,
)
    if length(mesh_axes(reduction)) < 3
        return nothing
    end
    first_normal = nothing
    for facet in facets, n in lifted_facet_normals(grid, facet, reduction)
        if first_normal === nothing
            first_normal = n
        elseif norm(n - first_normal) > FRAME_TOLERANCE ||
            dominant_axis(n) != dominant_axis(first_normal)
            return "chooses its tangents from the normal of a flat set, but the normals " *
                   "of this set differ; give a ReferenceAxisFrame, a CylindricalFrame or a " *
                   "PrescribedFrame"
        end
    end
    return nothing
end


"""
    frame_issues_at(rule, n, X, axes)

XXXX Return a description of why the [`AbstractTangentRule`](@ref) `rule` of a frame gives
no reliable first tangent at a point with lifted reference position `X` and lifted
reference normal `n`, on a mesh whose axes are `axes`, or `nothing`: an axis (nearly)
parallel to the normal, a point on the axis of a cylinder or a facet in one of its radial
planes, a prescribed tangent that is not three numbers, not of unit length or not normal to
the facet, or, on a two-dimensional mesh, a tangent off the plane.
"""
function frame_issues_at(rule::AbstractTangentRule, n::Vec, X::Vec, axes::Tuple)
    issue = tangent_rule_issue(rule, n, X)
    if issue !== nothing
        return issue
    end

    # On a two-dimensional mesh the first tangent stays in the plane, so that the second
    # is the direction off it.
    t_1 = first_tangent(rule, n, X)
    off_plane = Tuple(k for k in 1:PHYSICAL_DIMENSION if !(k in axes))
    if length(axes) == 2 && any(k -> abs(t_1[k]) > FRAME_TOLERANCE, off_plane)
        return "gives a first tangent $(Tuple(t_1)) off the plane of the mesh, which " *
               "lies along the axes $axes"
    end
    return nothing
end


"""
    tangent_rule_issue(rule, n, X)

XXXX Return a description of why `rule` gives no reliable first tangent at a point with
lifted position `X` and normal `n`, before any tangent is computed, or `nothing`.
"""
tangent_rule_issue(::AbstractTangentRule, ::Vec, ::Vec) = nothing

function tangent_rule_issue(rule::ShearDirection, n::Vec, ::Vec)
    d_hat = rule.d / norm(rule.d)
    if norm(projected_direction(d_hat, n)) < MINIMUM_SHEAR_PROJECTION
        return "has an axis (nearly) parallel to the normal, so its projection onto the " *
               "face has no direction"
    end
    return nothing
end

function tangent_rule_issue(rule::CylindricalTangent, n::Vec, X::Vec)
    θ = rule.a × (X - rule.o)
    if iszero(norm(θ))
        return "has no circumferential direction at the point $(Tuple(X)) on its axis"
    elseif norm(projected_direction(θ / norm(θ), n)) < MINIMUM_SHEAR_PROJECTION
        return "has a circumferential direction (nearly) parallel to the normal (the " *
               "facet lies in a radial plane), so it gives no tangent"
    end
    return nothing
end

function tangent_rule_issue(rule::PrescribedTangent, n::Vec, X::Vec)
    t = rule.f(X, n)
    if length(t) != PHYSICAL_DIMENSION
        return "returns $(length(t)) number(s), not the three of a first tangent"
    end
    t_1 = Vec{PHYSICAL_DIMENSION}(NTuple{PHYSICAL_DIMENSION,Float64}(Tuple(t)))
    if abs(norm(t_1) - 1) > FRAME_TOLERANCE
        return "returns a first tangent $(Tuple(t_1)) that is not of unit length"
    elseif abs(t_1 ⋅ n) > FRAME_TOLERANCE
        return "returns a first tangent $(Tuple(t_1)) that is not normal to the facet"
    end
    return nothing
end
