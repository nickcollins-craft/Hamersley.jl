#=
YYYY
Grids.

Hamersley takes its meshes as Ferrite grids with named cell, facet and vertex sets,
wherever they come from: the `Meshing` submodule, Ferrite's own `generate_grid`, or a
user's file. This file checks that a grid provides every set and region a problem refers
to, and that the terms of each equation cover every cell between them: a material given
on cell sets that leave a gap would leave rows of the tangent empty there. Where two
materials restricted to cell sets overlap, the problem may be a composite or a mistake, so
that is reported as a warning rather than an error.
=#


"""
    grid_issues(grid, problem)

XXXX Return a message for every cell set, facet set or vertex set that `problem` names but
`grid` does not provide, for every edge region that `grid` cannot provide, and for every
equation whose volume terms leave some cells uncovered.
"""
function grid_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]

    # Boundary conditions name regions, in every phase (releases included).
    for phase in problem_phases(problem)
        for entry in phase.conditions
            for region in condition_regions(entry)
                append!(messages, region_grid_issues(grid, region))
            end
        end
    end

    # Restricted terms name cell sets (volume terms) or facet sets (boundary terms).
    facet_set_names = keys(Ferrite.getfacetsets(grid))
    cell_set_names = keys(Ferrite.getcellsets(grid))
    for (_, term) in weak_form_terms(problem)
        domain = term_domain(term)
        if domain === nothing
            continue
        elseif is_volume_term(term) && !(String(domain) in cell_set_names)
            push!(messages, "the grid has no cell set named $domain")
        elseif is_boundary_term(term) && !(String(domain) in facet_set_names)
            push!(messages, "the grid has no facet set named $domain")
        end
    end

    # A nonlocal average must reach beyond the largest cell to be resolved.
    append!(messages, nonlocal_grid_issues(grid, problem))

    # Every cell must be covered by some volume term of each equation (the sets it uses
    # must exist for this to be checked).
    if isempty(messages)
        append!(messages, coverage_issues(grid, problem))
    end

    # A region named in several phases is reported once.
    return unique(messages)
end


"""
    term_cells(grid, term)

XXXX Return the cells that the volume term `term` is integrated over on `grid`: every cell, or
those of the cell set it is restricted to.
"""
function term_cells(grid::Ferrite.AbstractGrid, term::Term)
    domain = term_domain(term)
    if domain === nothing
        return Set(1:Ferrite.getncells(grid))
    end
    return Set(Ferrite.getcellset(grid, String(domain)))
end


"""
    volume_terms(equation)

XXXX Return the volume terms written in `equation`.
"""
volume_terms(equation::Equation) =
    Term[term for term in equation_terms(equation) if term isa Term && is_volume_term(term)]


"""
    coverage_issues(grid, problem)

XXXX Return a message for every equation of `problem` that has volume terms, but none on some
cells of `grid`. Every field lives on every cell, so the rows of the equation's field
there would receive nothing from the body: usually a material given on cell sets that
leave a gap.
"""
function coverage_issues(grid::Ferrite.AbstractGrid, problem::Problem)
    messages = String[]
    every_cell = Set(1:Ferrite.getncells(grid))
    for equation in problem.equations
        terms = volume_terms(equation)
        if isempty(terms)
            continue
        end

        # The cells no volume term reaches, of which we name the first few.
        covered = reduce(union, [term_cells(grid, term) for term in terms])
        uncovered = sort!(collect(setdiff(every_cell, covered)))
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
    region_overlaps(grid, problem)

XXXX Return a message for every pair of volume terms of one equation that look like materials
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

XXXX Return `true` when the terms `a` and `b` pair the same test side with the same output of a
law, as the materials of different parts of one body do (and as one material given twice
does).
"""
function plays_same_material_role(a::Term, b::Term)
    flux_a, flux_b = term_flux(a), term_flux(b)
    if !(flux_a isa ConstitutiveOutput && flux_b isa ConstitutiveOutput)
        return false
    end
    same_test = isequal(term_test(a), term_test(b))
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

XXXX Return a message if `grid` does not provide `region`. Ferrite keys its sets by strings,
while Hamersley names them with symbols.
"""
function region_grid_issues(grid::Ferrite.AbstractGrid, region::FacetSet)
    messages = String[]
    if !(String(region.name) in keys(Ferrite.getfacetsets(grid)))
        push!(messages, "the grid has no facet set named $(region.name)")
    end
    return messages
end

function region_grid_issues(grid::Ferrite.AbstractGrid, region::VertexSet)
    messages = String[]
    if !(String(region.name) in keys(Ferrite.getvertexsets(grid)))
        push!(messages, "the grid has no vertex set named $(region.name)")
    end
    return messages
end

function region_grid_issues(grid::Ferrite.AbstractGrid, region::EdgeSet)
    messages = String[]

    # Edges are a region of their own only in 3D; in 2D the facets are the edges.
    if Ferrite.getspatialdim(grid) != 3
        push!(
            messages,
            "$(region_label(region)) needs a 3D grid; in 2D the facets are the edges, so " *
                "use a FacetSet",
        )
        return messages
    end

    # Ferrite grids carry no named edge sets, so only edges between facet sets can be
    # found on one.
    if region.between === nothing
        push!(
            messages,
            "the grid cannot provide $(region_label(region)): Ferrite grids carry no " *
                "named edge sets, so give the edge as the meeting of two facet sets, " *
                "EdgeSet(:first, :second)",
        )
    else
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
