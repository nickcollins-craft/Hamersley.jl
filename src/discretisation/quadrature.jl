#=
YYYY
Quadrature.

Quadrature belongs to a term, not to a cell (see the quadrature and assembly design page).
The degree of a term is chosen in the formulation layer, automatically from its integrand
or explicitly (see `formulation/quadrature_degrees.jl`); here it becomes a Ferrite rule
for one reference shape, per subdomain, the same way interpolations are resolved. Ferrite's
`order` is the degree on simplices but the number of points per direction on hypercubes
(and on lines, the facets of triangles and quadrilaterals), which
`ferrite_quadrature_order` accounts for.
=#


"""
    quadrature_rule(term, problem, shape)

XXXX Return the Ferrite rule that integrates `term` of `problem` on cells of reference shape
`shape`: a `QuadratureRule` for a volume term, and a `FacetQuadratureRule` for a term on
facets.
"""
function quadrature_rule(term::Term, problem::Problem, shape::RefShape)
    degree = term_degree(term, problem, shape)
    if is_volume_term(term)
        return Ferrite.QuadratureRule{shape}(ferrite_quadrature_order(shape, degree))
    else
        order = ferrite_quadrature_order(shape, degree; facet=true)
        return Ferrite.FacetQuadratureRule{shape}(order)
    end
end
