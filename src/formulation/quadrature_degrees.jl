#=
YYYY
Quadrature degrees.

The automatic quadrature of a term is read off its integrand: the polynomial degree of its
test side, plus that of its flux, plus that of its measure's pull-back factor. Degrees are
propagated through the graph vertex by vertex, from the interpolation orders of the
fields. They depend on the reference shape: on a simplex a polynomial has a total degree,
and a gradient lowers it by one; on a hypercube a tensor-product polynomial has a degree
per direction, which a gradient does not lower (the derivative of ``xy`` in ``x`` is still
linear in ``y``). The per-direction count reproduces the usual ``2 × 2`` rule of bilinear
quadrilaterals, and on linear triangles the stiffness comes out at one point and the mass
at three.

Some integrands are not polynomials: a nonlinear law, a non-affine cell's Jacobian, the
inverse of the deformation gradient, a function of position. For those the degree is a
convention, stated with each rule below, and a term that needs more says so with an
explicit degree. The conventions lean towards more points rather than fewer.

A degree becomes a Ferrite rule only at the end ([`ferrite_quadrature_order`](@ref)),
because Ferrite's `order` is the degree on simplices but the number of Gauss points per
direction on hypercubes, and on the facets of triangles and quadrilaterals (lines).
=#


"""
    RefShape

The type of a Ferrite reference shape (`Ferrite.RefTriangle`, say), as the degrees below
take it.
"""
const RefShape = Type{<:Ferrite.AbstractRefShape}


"""
    QUADRATURE_SHAPES

The reference shapes for which quadratures are checked and reported before a mesh is
known.
"""
const QUADRATURE_SHAPES = (
    Ferrite.RefTriangle,
    Ferrite.RefQuadrilateral,
    Ferrite.RefTetrahedron,
    Ferrite.RefHexahedron,
)


"""
    shape_label(shape)

XXXX Return the plural name of the cells of reference shape `shape`, for messages and
reports.
"""
shape_label(::Type{Ferrite.RefTriangle}) = "triangles"
shape_label(::Type{Ferrite.RefQuadrilateral}) = "quadrilaterals"
shape_label(::Type{Ferrite.RefTetrahedron}) = "tetrahedra"
shape_label(::Type{Ferrite.RefHexahedron}) = "hexahedra"
shape_label(shape::RefShape) = string(shape)


"""
    is_simplex_shape(shape)

XXXX Return `true` when `shape` is a simplex (a triangle or a tetrahedron), whose
polynomials
have a total degree, and `false` for a hypercube, whose polynomials have a degree per
direction.
"""
is_simplex_shape(::Type{<:Ferrite.RefSimplex}) = true
is_simplex_shape(::RefShape) = false


"""
    reference_dimension(shape)

XXXX Return the dimension of the reference shape `shape`.
"""
reference_dimension(::Type{<:Ferrite.AbstractRefShape{dim}}) where {dim} = dim


"""
    facet_shape(shape)

XXXX Return the reference shape of the facets of `shape`, or `nothing` for a line,
whose facets
are points (Ferrite has no reference shape for a point).
"""
facet_shape(::Type{Ferrite.RefLine}) = nothing
facet_shape(::Type{Ferrite.RefTriangle}) = Ferrite.RefLine
facet_shape(::Type{Ferrite.RefQuadrilateral}) = Ferrite.RefLine
facet_shape(::Type{Ferrite.RefTetrahedron}) = Ferrite.RefTriangle
facet_shape(::Type{Ferrite.RefHexahedron}) = Ferrite.RefQuadrilateral


"""
    ferrite_quadrature_order(shape, degree; facet = false)

XXXX Return the Ferrite `order` of the rule that integrates polynomials of degree `degree`
exactly on cells of reference shape `shape` (on their facets with `facet = true`). On
triangles and tetrahedra Ferrite's order is the degree itself (at least 1, the one-point
rule). On lines, quadrilaterals and hexahedra it is the number ``n`` of Gauss–Legendre
points per direction, exact to degree ``2n - 1``, so ``n = \\lceil (d + 1)/2 \\rceil``.
"""
function ferrite_quadrature_order(
    shape::RefShape,
    degree::Integer;
    facet::Bool=false,
)
    target = facet ? facet_shape(shape) : shape
    if target === nothing
        # A point is integrated exactly by evaluating at it, whatever the degree.
        return 1
    elseif is_simplex_shape(target)
        return max(Int(degree), 1)
    else
        return max(cld(Int(degree) + 1, 2), 1)
    end
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Vertex degrees ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    field_order(problem, name)

XXXX Return the interpolation order of the field called `name` in `problem`, or 0 when it is
not declared (the verification reports that separately).
"""
function field_order(problem::Problem, name::Symbol)
    field = field_by_name(problem, name)
    if field === nothing
        return 0
    end
    return interpolation_order(field_interpolation(field))
end


"""
    derivative_degree(order, shape)

XXXX Return the degree of a first derivative of a field of interpolation order `order` on
`shape`: one less on a simplex, unchanged per direction on a hypercube.
"""
derivative_degree(order::Integer, shape::RefShape) =
    is_simplex_shape(shape) ? max(order - 1, 0) : order


"""
    lifted_derivative_degree(problem, name, shape)

XXXX Return the degree of the lifted gradient of the field called `name` on `shape` (see
`lifting.jl`): that of a first derivative ([`derivative_degree`](@ref)), except under
[`Axisymmetric`](@ref), where the gradient of a vector field also holds the hoop terms
``u_r / r`` and ``u_θ / r``. Those are not polynomials, and are given the degree of the
field's value, as a convention that leans towards more points.
"""
function lifted_derivative_degree(problem::Problem, name::Symbol, shape::RefShape)
    order = field_order(problem, name)
    degree = derivative_degree(order, shape)
    field = field_by_name(problem, name)
    hoop = dimensional_reduction(problem) isa Axisymmetric
    if hoop && field !== nothing && field_shape(field) isa VectorField
        return max(degree, order)
    end
    return degree
end


"""
    jacobian_factors(problem, shape)

XXXX Return how many entries of the lifted deformation gradient a product such as ``J =
\\det F`` multiplies together on cells of `shape`: one per direction of the mesh, since the
lifted ``F`` has the identity along the axes the mesh does not carry, and one more under
[`Axisymmetric`](@ref), whose hoop entry ``F_{θθ} = 1 + u_r / r`` is not constant.
"""
function jacobian_factors(problem::Problem, shape::RefShape)
    hoop = dimensional_reduction(problem) isa Axisymmetric ? 1 : 0
    return reference_dimension(shape) + hoop
end


"""
    motion_derivative_degree(problem, motion, shape)

XXXX Return the degree of the deformation gradient of the displacement field `motion` on
`shape`, as it is lifted (see [`lifted_derivative_degree`](@ref)).
"""
motion_derivative_degree(problem::Problem, motion::Symbol, shape::RefShape) =
    lifted_derivative_degree(problem, motion, shape)


"""
    vertex_degree(vertex, problem, shape)

XXXX Return the polynomial degree of `vertex` on cells of reference shape `shape` (a total
degree on simplices, a degree per direction on hypercubes), for the automatic quadrature
of the terms it appears in.

- A field value, or a trace that is a value, has the field's order ``p``.
- A gradient, a divergence, a normal gradient, ``F`` and ``ε`` have the degree of a first
  derivative of their field ([`derivative_degree`](@ref)), or, under axisymmetry, of the
  lifted gradient with its hoop terms ([`lifted_derivative_degree`](@ref)).
- A second gradient has ``p - 2`` on simplices and ``p`` on hypercubes.
- Under finite strains, ``E`` has twice the degree of ``F``, and ``J`` the dimension times
  it; under small strains ``E = ε`` and ``J = 1``.
- A transform under finite strains has its vertex's degree plus that of ``J``. Every
  transformation rule is a product with ``F``, its cofactor or ``J``, or a quotient by
  ``J``, so this bounds the polynomial part of each (a convention for the quotients).
- An affine kinematic map, a law and an average have the largest degree of their inputs
  (a convention for a nonlinear law, exact when its inputs are constant); a nonlinear
  kinematic map has the sum of the degrees of its inputs, as a product of them would.
- A rate, a previous value and a variation have their vertex's degree, and lagged state
  has degree 0.
- A load has degree 0 when its value is uniform in space, 1 for a function of position (a
  convention, exact for the commonest varying load, a hydrostatic pressure), and the
  degree of its trace for a Robin value.

A vertex of a kind not listed is an error, rather than a guess that might under-integrate.
"""
function vertex_degree(vertex::AbstractVertex, ::Problem, ::RefShape)
    throw(
        ArgumentError(
            "no automatic quadrature degree is known for $(nameof(typeof(vertex))); give " *
                "the terms that read it an explicit quadrature",
        ),
    )
end

vertex_degree(vertex::Value, problem::Problem, ::RefShape) =
    field_order(problem, operand_field(vertex))

vertex_degree(
    vertex::Union{ReferenceGradient,Divergence},
    problem::Problem,
    shape::RefShape,
) = lifted_derivative_degree(problem, operand_field(vertex), shape)

function vertex_degree(vertex::SecondGradient, problem::Problem, shape::RefShape)
    order = field_order(problem, operand_field(vertex))
    return is_simplex_shape(shape) ? max(order - 2, 0) : order
end

# A boundary trace is a value, except for the normal gradient, which is a derivative.
vertex_degree(vertex::BoundaryTrace, problem::Problem, ::RefShape) =
    field_order(problem, operand_field(vertex))
vertex_degree(
    vertex::BoundaryTrace{NormalGradientTrace},
    problem::Problem,
    shape::RefShape,
) = derivative_degree(field_order(problem, operand_field(vertex)), shape)

vertex_degree(
    vertex::Union{DeformationGradient,InfinitesimalStrain},
    problem::Problem,
    shape::RefShape,
) = motion_derivative_degree(problem, operand_field(vertex), shape)

function vertex_degree(vertex::GreenLagrangeStrain, problem::Problem, shape::RefShape)
    gradient = motion_derivative_degree(problem, operand_field(vertex), shape)
    if kinematic_assumption(problem) isa FiniteStrain
        return 2 * gradient
    else
        return gradient
    end
end

function vertex_degree(vertex::VolumeRatio, problem::Problem, shape::RefShape)
    # J = det F is a product of as many entries of F as there are dimensions; under small
    # strains it is taken as 1.
    if kinematic_assumption(problem) isa FiniteStrain
        gradient = motion_derivative_degree(problem, operand_field(vertex), shape)
        return jacobian_factors(problem, shape) * gradient
    else
        return 0
    end
end

function vertex_degree(
    transform::AbstractTransformVertex,
    problem::Problem,
    shape::RefShape,
)
    inner = vertex_degree(transform.vertex, problem, shape)
    motion = transform_motion(transform, kinematic_assumption(problem))
    if motion === nothing
        return inner
    end

    # The degree of J bounds the polynomial part of every transformation rule.
    gradient = motion_derivative_degree(problem, motion, shape)
    return inner + jacobian_factors(problem, shape) * gradient
end

function vertex_degree(vertex::KinematicMap, problem::Problem, shape::RefShape)
    degrees = Int[vertex_degree(input, problem, shape) for input in values(vertex.inputs)]
    if isempty(degrees)
        return 0
    elseif is_affine(kinematic_relation(vertex))
        return maximum(degrees)
    else
        return sum(degrees)
    end
end

function vertex_degree(vertex::ConstitutiveOutput, problem::Problem, shape::RefShape)
    inputs = dependency_inputs(vertex)
    degrees = Int[vertex_degree(input, problem, shape) for input in inputs]
    input_degree = isempty(degrees) ? 0 : maximum(degrees)

    # A parameter that varies in space multiplies the inputs (a modulus μ(X) times a
    # strain, say), so its degree adds to theirs. Only the parameters this output reads
    # count, so that a varying density does not raise the degree of the stress.
    parameters = vertex.constitutive.parameters
    names = declared_parameter_dependencies(constitutive_law(vertex), vertex.name)
    parameter_degrees =
        Int[prescription_degree(parameters[name], problem) for name in names if
            haskey(parameters, name)]
    parameter_degree = isempty(parameter_degrees) ? 0 : maximum(parameter_degrees)
    return input_degree + parameter_degree
end

# The inertial force ρ_0 a is a product, so the degree of its density adds to that of its
# acceleration.
vertex_degree(force::InertialForce, problem::Problem, shape::RefShape) =
    density_degree(force.density, problem, shape) +
    vertex_degree(force.acceleration, problem, shape)


"""
    density_degree(density, problem, shape)

XXXX Return the degree taken for the density source `density`: that of the prescription the
binding gives a varying density (0 when the law's own value is used), or that of the vertex
that computes it.
"""
function density_degree(parameter::DensityParameter, problem::Problem, ::RefShape)
    parameters = parameter.constitutive.parameters
    if haskey(parameters, :density)
        return prescription_degree(parameters.density, problem)
    end
    return 0
end

density_degree(density::AbstractVertex, problem::Problem, shape::RefShape) =
    vertex_degree(density, problem, shape)

vertex_degree(
    vertex::Union{Variation,Rate,Previous,NonlocalAverage},
    problem::Problem,
    shape::RefShape,
) = vertex_degree(vertex.vertex, problem, shape)

vertex_degree(::StateOf, ::Problem, ::RefShape) = 0

function vertex_degree(load::BoundaryLoad, problem::Problem, shape::RefShape)
    value = prescription_degree(load.value, problem)
    if depends_on_trace(load.value)
        trace = trace_operator(load.field, load.trace)
        return max(value, vertex_degree(trace, problem, shape))
    end
    return value
end


"""
    prescription_degree(prescription, problem)

XXXX Return the degree taken for a prescribed value: 0 for values uniform in space, 1 for a
function of position, at least the order of the motion for a function of the current
position, and the largest degree of its parts for a Robin value.

A value is sampled at the quadrature points whatever its degree; the degree only chooses
the rule, and so how many points it is sampled at. Taking 1 for a function of position is
a choice of exactness, not a requirement of convergence: sampling a smooth value at the
points the rest of the integrand needs keeps the optimal rate of convergence. The extra
degree makes the integral exact when the value is linear in position, as for a
hydrostatic pressure or a material parameter graded linearly through the body, and
often costs nothing (a linear triangle's stiffness still has one point, a bilinear
quadrilateral's still ``2 \\times 2``). Where it matters most is a load on a coarse
boundary: a midpoint rule on a linear edge gives the right resultant of a hydrostatic
pressure but splits it evenly between the two nodes, and so misplaces its moment.

For a value that is not linear (an exponential grading, say), no degree is exact and 1 is
only a convention. If the spatial variation must be integrated more precisely, give the
term or condition an explicit degree with its `quadrature` keyword (an integer `d` or
`QuadratureDegree(d)`), which overrides the automatic one; a variation that jumps inside
an element is better handled by a mesh that follows the jump.
"""
prescription_degree(::AbstractPrescription, ::Problem) = 0
prescription_degree(::SpatiallyVarying, ::Problem) = 1

function prescription_degree(prescription::Prescribed, problem::Problem)
    assumption = kinematic_assumption(problem)
    if prescription.current_position && assumption isa FiniteStrain
        return max(1, field_order(problem, motion_field(assumption)))
    end
    return 1
end

prescription_degree(prescription::Robin, problem::Problem) = max(
    prescription_degree(prescription.reference, problem),
    prescription_degree(prescription.offset, problem),
)


"""
    measure_degree(measure, problem, shape)

XXXX Return the degree of the factor by which `measure` is pulled back to the reference
configuration: none for a reference measure or under small strains, that of ``J`` for a
current volume, and that of the cofactor ``J F^{-T}`` (Nanson's formula) for a current
boundary. Under [`Axisymmetric`](@ref) the factor ``2 π r`` of a full revolution adds one
(see [`measure_factor`](@ref)).
"""
function measure_degree(measure::AbstractMeasure, problem::Problem, shape::RefShape)
    revolution = dimensional_reduction(problem) isa Axisymmetric ? 1 : 0
    assumption = kinematic_assumption(problem)
    if !(assumption isa FiniteStrain) || measure_transformation_rule(measure) === nothing
        return revolution
    end
    gradient = motion_derivative_degree(problem, motion_field(assumption), shape)
    if measure isa AbstractBoundaryMeasure
        return (jacobian_factors(problem, shape) - 1) * gradient + revolution
    else
        return jacobian_factors(problem, shape) * gradient + revolution
    end
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------- Term degrees ------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    automatic_degree(term, problem, shape)

XXXX Return the degree of the integrand of `term` on cells of reference shape `shape`: the
degree of its test side, plus that of its flux, plus that of its measure's pull-back.
"""
function automatic_degree(term::Term, problem::Problem, shape::RefShape)
    test = vertex_degree(term_test(term).vertex, problem, shape)
    flux = vertex_degree(term_flux(term), problem, shape)
    measure = measure_degree(term_measure(term), problem, shape)
    return test + flux + measure
end


"""
    term_degree(term, problem, shape)

XXXX Return the degree that `term` is integrated at on cells of reference shape `shape`.

An explicit degree is used as given. An automatic term takes the largest degree needed by
any term it shares its points with ([`sharing_terms`](@ref)), whether that degree is
automatic or given: data stored at quadrature points lives at one set of points, so terms
that read it must agree, and they agree on the rule that integrates all of them, never on
fewer points. An explicit degree that still disagrees (a deliberately reduced stiffness
reading the state that a fully integrated inertia also reads) is reported by the
verification, rather than overridden.
"""
function term_degree(term::Term, problem::Problem, shape::RefShape)
    choice = term_quadrature(term)
    if choice isa QuadratureDegree
        return choice.degree
    end
    sharing = sharing_terms(problem, term)
    degrees = Int[own_degree(other, problem, shape) for other in sharing]
    return maximum(degrees)
end


"""
    own_degree(term, problem, shape)

XXXX Return the degree of `term` on its own: the one it gives, or its automatic degree.
"""
function own_degree(term::Term, problem::Problem, shape::RefShape)
    choice = term_quadrature(term)
    if choice isa QuadratureDegree
        return choice.degree
    else
        return automatic_degree(term, problem, shape)
    end
end


"""
    sharing_terms(problem, term)

XXXX Return the terms of `problem` that must be integrated at the same points as `term`,
`term` included: those that read data stored at quadrature points that it reads, and,
since sharing is transitive, those that share with them in turn.
"""
function sharing_terms(problem::Problem, term::Term)
    terms = Term[other for (_, other) in labelled_terms(problem)]
    items = [reads for (_, reads) in point_data_items(problem)]
    group = Term[term]
    frontier = Term[term]
    while !isempty(frontier)
        current = pop!(frontier)
        for reads in items
            if !term_reads(current, reads)
                continue
            end
            for other in terms
                if term_reads(other, reads) && !any(member -> isequal(member, other), group)
                    push!(group, other)
                    push!(frontier, other)
                end
            end
        end
    end
    return group
end


"""
    point_data_items(problem)

XXXX Return everything of `problem` stored at quadrature points, as `(label, reads)` pairs,
where `reads(vertex)` says whether a vertex reads it: every law with internal state (read
through its outputs, and through [`StateOf`](@ref)), every nonlocal average, and every
vertex whose history is stored at quadrature points (see [`history_requirements`](@ref)).
"""
function point_data_items(problem::Problem)
    items = Tuple{String,Function}[]
    for binding in problem_constitutive(problem)
        if initial_state(binding.constitutive_law) !== nothing
            name = binding_name(binding)
            reads = vertex -> reads_constitutive_law_state(vertex, binding, name)
            push!(items, ("the state of $(binding_description(binding))", reads))
        end
    end
    for average in nonlocal_averages(problem)
        label = "the nonlocal average of $(vertex_label(average.vertex))"
        push!(items, (label, vertex -> isequal(vertex, average)))
    end
    for entry in history_requirements(problem).points
        label = "the history of $(vertex_label(entry.vertex))"
        push!(items, (label, vertex -> isequal(vertex, entry.vertex)))
    end
    return items
end


"""
    term_reads(term, reads)

XXXX Return `true` when some vertex of the test side or flux of `term` satisfies `reads`.
"""
term_reads(term::Term, reads) =
    any(reads, collect_vertices(term_test(term))) ||
        any(reads, collect_vertices(term_flux(term)))


"""
    reads_constitutive_law_state(vertex, binding, name)

XXXX Return `true` when `vertex` reads the state of the law of `binding`, called `name` (see
[`binding_name`](@ref)): as one of its outputs, or as lagged state.
"""
reads_constitutive_law_state(
    vertex::ConstitutiveOutput,
    binding::ConstitutiveClosure,
    ::Symbol,
) = isequal(vertex.constitutive, binding)
reads_constitutive_law_state(vertex::StateOf, ::ConstitutiveClosure, name::Symbol) =
    vertex.closure === name
reads_constitutive_law_state(::AbstractVertex, ::ConstitutiveClosure, ::Symbol) = false


"""
    term_rule(term, problem, shape)

XXXX Return what identifies the points at which `term` is integrated on cells of reference
shape `shape`: whether they lie on facets, and the Ferrite order of the rule. Two terms
with equal rules evaluate their integrands at the same points.
"""
function term_rule(term::Term, problem::Problem, shape::RefShape)
    on_facets = !is_volume_term(term)
    degree = term_degree(term, problem, shape)
    order = ferrite_quadrature_order(shape, degree; facet=on_facets)
    return (on_facets, order)
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Labelled terms ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    labelled_terms(problem)

XXXX Return every term of `problem` (in every phase) with a label for messages and
reports, as
a vector of `(label, term)` tuples: the terms written in the equations, by position, then
the boundary terms of natural conditions, by region.
"""
labelled_terms(problem::Problem) =
    Tuple{String,Term}[(label, term) for (label, _, term, _) in tested_terms(problem)]


"""
    tested_terms(problem)

XXXX Return every term of `problem` (in every phase) as [`labelled_terms`](@ref) does,
with the
test field of the equation it belongs to and the phases in which it is active, as a vector
of `(label, test_field, term, phases)` tuples. A term written once for several equations
(see [`split_by_test_field`](@ref)) appears once per equation, and is varied with respect
to that equation's field in each.

The terms written in the equations are active in every phase. The boundary term of a
natural condition is active only in the phases whose resolved conditions hold it (see
[`resolved_phases`](@ref)): a condition that a later phase restricts to some of its
components is a different condition there, with a term of its own, so that no load is
counted twice and a released load stops acting. Such a term's label names its phases, so
that two terms on the same region can be told apart in messages.
"""
function tested_terms(problem::Problem)
    resolved = resolved_phases(problem.schedule)
    every_phase = collect(eachindex(resolved))
    labelled = Tuple{String,Symbol,Term,Vector{Int}}[]
    for equation in problem.equations
        for (index, term) in enumerate(equation_terms(equation))
            if term isa Term
                label = "$(equation_name(equation)), term $index"
                push!(labelled, (label, test_field(equation), term, every_phase))
            end
        end
    end

    # A natural condition's term belongs to the equation tested by its field, and is
    # active in the phases that hold the condition.
    for bc in all_conditions(problem)
        term = condition_term(problem, bc)
        if term === nothing
            continue
        end
        field = operand_field(term_test(term).vertex)
        position = findfirst(equation -> test_field(equation) === field, problem.equations)
        if position !== nothing
            phases = [
                index for (index, conditions) in enumerate(resolved) if bc in conditions
            ]
            name = equation_name(problem.equations[position])
            label = "$name, natural condition on $(regions_label(bc))"
            label = label * phases_label(problem, phases)
            push!(labelled, (label, field, term, phases))
        end
    end
    return labelled
end


"""
    phases_label(problem, phases)

XXXX Return the suffix that names the phases `phases` of `problem` in a term's label:
empty when
they are all the phases, and `" in phases pull, hold"` (say) otherwise.
"""
function phases_label(problem::Problem, phases::Vector{Int})
    all_phases = problem_phases(problem)
    if length(phases) == length(all_phases)
        return ""
    end
    names = join([string(phase_name(all_phases[index])) for index in phases], ", ")
    noun = length(phases) == 1 ? "phase" : "phases"
    return " in $noun $names"
end


"""
    quadrature_summary(term, problem)

XXXX Return a description of how `term` is integrated on each of the
[`QUADRATURE_SHAPES`](@ref):
its automatic degree on each (marked as raised where it shares points with a term that
needs more), or its explicit degree (marked as reduced where it is below the automatic
one).
"""
function quadrature_summary(term::Term, problem::Problem)
    choice = term_quadrature(term)
    automatic = [automatic_degree(term, problem, shape) for shape in QUADRATURE_SHAPES]
    if choice isa AutomaticQuadrature
        used = [term_degree(term, problem, shape) for shape in QUADRATURE_SHAPES]
        degrees = join(
            [
                "$degree on $(shape_label(shape))" for
                (degree, shape) in zip(used, QUADRATURE_SHAPES)
            ],
            ", ",
        )
        summary = "automatic, degree $degrees"

        # A degree raised to share points with stored data is said to be.
        raised = [
            shape_label(shape) for
            (own, final, shape) in zip(automatic, used, QUADRATURE_SHAPES) if final > own
        ]
        if !isempty(raised)
            shapes = join(raised, ", ")
            summary *= " (raised on $shapes to share the points of stored data)"
        end
        return summary
    end

    # An explicit degree below the automatic one is reduced integration.
    reduced = [
        shape_label(shape) for
        (degree, shape) in zip(automatic, QUADRATURE_SHAPES) if choice.degree < degree
    ]
    summary = quadrature_label(choice)
    if !isempty(reduced)
        summary *= " (reduced on $(join(reduced, ", ")))"
    end
    return summary
end
