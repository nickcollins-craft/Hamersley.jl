#=
YYYY The formulation verification.

Before anything is discretised, we check that a problem makes sense as a formulation: that
its fields exist, that every weak term pairs work-conjugate quantities over the right
configuration, that every constitutive law is bound correctly, that boundary conditions
target traces that actually exist, and that a claim of linearity is true. The formulation
verification reports every issue it finds rather than stopping at the first, and it never
repairs a problem (for example by inserting a pull-back): where a fix is obvious, the
message suggests it.

The rules, in the order they are applied:

1. Field names are unique, and every field a vertex refers to is declared.
2. Each term's test side is the variation of a vertex of the equation's test field.
3. The test side and flux of each term are work-conjugate under the kinematic assumption.
4. The flux of each term is measured per unit of the configuration it is integrated over.
5. Every kinematic vertex is built from a field it accepts (the strains from the motion),
   every kinematic map's inputs match the tags its relation declares, and under finite
   strains the motion field exists and represents the displacement.
6. Each constitutive binding matches its constitutive law's declared inputs and outputs.
7. Each field's interpolation family is supported and regular enough for the operators
   applied to it, and element-local fields are reported.
8. Boundary conditions target derived traces, with conjugate quantities, and can be imposed;
   in strict mode, no non-standard trace is left defaulted, and no Robin coefficient is
   negative.
9. A claim that the problem is linear agrees with its structure.
10. Every equation's residual depends on at least one unknown, since otherwise its rows of
    the tangent are empty and the system is singular.
11. Nonlocal averages are not nested, and every lagged state variable they average is
    declared by its constitutive law, with the same tag, and is averaged.
12. Every time integrator is assigned to a declared field, every rate is integrated by
    exactly one integrator, which defines its order, and every previous value depends on
    some field.
13. Everything stored at quadrature points (the state of a constitutive law, a nonlocal
    average, a stored history) is integrated with one quadrature, so that it lives at one
    set of points.
=#


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Verification reports
# ------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    VerificationIssue(message)

XXXX One problem found by the verification.

# Fields
- `message::String`: a description of the issue, with a suggested fix where one is
  obvious.
"""
struct VerificationIssue
    message::String
end


"""
    VerificationReport(issues)

XXXX The outcome of [`verification`](@ref).

# Fields
- `issues::Vector{VerificationIssue}`: every issue found, in rule order.
"""
struct VerificationReport
    issues::Vector{VerificationIssue}
end


Base.show(io::IO, issue::VerificationIssue) = print(io, issue.message)

function Base.show(io::IO, report::VerificationReport)
    # We print a one-line summary; the messages themselves are in `issue_messages`.
    if isempty(report.issues)
        print(io, "VerificationReport: pass")
    else
        print(io, "VerificationReport: $(length(report.issues)) issue(s)")
    end
    return nothing
end


"""
    passed(report)

XXXX Return `true` when the verification found no issues.
"""
passed(report::VerificationReport) = isempty(report.issues)


"""
    issue_messages(report)

XXXX Return the messages of every issue in `report`.
"""
issue_messages(report::VerificationReport) =
    String[issue.message for issue in report.issues]


# ---------------------------------------------------------------------------------------- #
# -------------------------------------- The verification
# --------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    verification(problem; throw_on_error = false)

XXXX Check `problem` against every rule listed at the top of `formulation/verification.jl`.

# Returns
An [`VerificationReport`](@ref). With `throw_on_error = true`, an `ArgumentError` listing
every
issue is thrown instead when the verification fails.
"""
function verification(problem::Problem; throw_on_error::Bool=false)
    messages = String[]

    # We apply the rules in order, so that the report reads from fields to boundaries.
    append!(messages, verification_fields(problem))
    append!(messages, verification_field_domains(problem))
    append!(messages, verification_terms(problem))
    append!(messages, verification_kinematics(problem))
    append!(messages, verification_constitutive(problem))
    append!(messages, verification_interpolations(problem))
    append!(messages, verification_boundary_conditions(problem))
    append!(messages, verification_linearity(problem))
    append!(messages, verification_dependence(problem))
    append!(messages, verification_nonlocal(problem))
    append!(messages, verification_time_integration(problem))
    append!(messages, verification_quadrature(problem))

    report = VerificationReport(VerificationIssue.(messages))
    if throw_on_error && !passed(report)
        throw(ArgumentError(join(messages, "\n")))
    end
    return report
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------- Rule 1: declared fields -------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    verification_fields(problem)

XXXX Rule 1: return a message for every field name declared more than once, and for every
field that a vertex refers to but `problem` does not declare.
"""
function verification_fields(problem::Problem)
    messages = String[]

    # Field names must be unique.
    seen = Symbol[]
    for name in field_names(problem)
        if name in seen
            push!(messages, "field $name is declared more than once")
        end
        push!(seen, name)
    end

    # Every field that a vertex refers to must be declared.
    for (equation, term) in problem_terms(problem)
        for vertex in (term_test(term), term_flux(term))
            for name in referenced_fields(vertex)
                if !(name in seen)
                    push!(
                        messages,
                        "equation $(equation_name(equation)) refers to undeclared " *
                            "field $name",
                    )
                end
            end
        end
    end
    return messages
end


"""
    verification_field_domains(problem)

XXXX Rule 1, continued: return a message for every volume term that reads a field defined
on part of the body (see `Field`'s `on`) but is not itself restricted to a cell set.

A field has no value off its domain, so a term that reads it may only be integrated on
cells of that domain. A term written without `on` is integrated everywhere, so we ask for
it to be restricted. (Whether the cell set a restricted term names lies inside the domain
depends on the grid, and is checked against it, see [`domain_issues`](@ref).) Terms on
facets are not reported: a facet set drawn around the whole body acts on the part of it
that bounds the domain.
"""
function verification_field_domains(problem::Problem)
    messages = String[]
    assumption = kinematic_assumption(problem)
    for equation in problem.equations
        name = equation_name(equation)
        for (index, term) in enumerate(equation_terms(equation))
            # Only volume terms written everywhere can reach cells off a domain.
            if !(term isa Term) || !is_volume_term(term) || term_domain(term) !== nothing
                continue
            end

            # The restricted fields that the term reads (undeclared fields are reported
            # by rule 1 itself).
            for field_symbol in term_fields(term, test_field(equation), assumption)
                field = field_by_name(problem, field_symbol)
                if field === nothing || field_domain(field) === nothing
                    continue
                end
                domain = field_domain(field)
                push!(
                    messages,
                    "equation $name, term $index reads field $field_symbol, which is " *
                        "defined only on the cell set $domain, but the term is " *
                        "integrated over every cell; please restrict it, for example " *
                        "with on = :$domain",
                )
            end
        end
    end
    return messages
end


# ---------------------------------------------------------------------------------------- #
# ---------------------- Rules 2–4: test sides, conjugacy, measures ---------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    verification_terms(problem)

XXXX Rules 2 to 4: return a message for every equation whose test field is undeclared,
and for
every term whose test side, conjugacy or measure is wrong (see
[`verification_test_side`](@ref),
[`verification_conjugacy`](@ref) and [`verification_measure`](@ref)).
"""
function verification_terms(problem::Problem)
    messages = String[]
    assumption = kinematic_assumption(problem)

    # We verification equation by equation, so that every message can name its equation.
    for equation in problem.equations
        name = equation_name(equation)

        # Rule 2, first half: the test field itself must be declared.
        if field_by_name(problem, test_field(equation)) === nothing
            push!(
                messages,
                "equation $name uses undeclared test field $(test_field(equation))",
            )
            continue
        end

        # Rules 2 (second half) to 4 apply to each term in turn.
        for term in equation_terms(equation)
            append!(messages, verification_test_side(problem, equation, term))
            append!(messages, verification_conjugacy(problem, assumption, name, term))
            append!(messages, verification_measure(problem, assumption, name, term))
        end
    end
    return messages
end


"""
    verification_test_side(problem, equation, term)

XXXX Rule 2: return a message if the test side of `term` is not the variation of a
vertex built
from field operators, kinematic vertices, transforms and kinematic maps that depends on
the test field of `equation`. The vertex may depend on other fields as well (a Cosserat
strain depends on the displacement and the micro-rotation): the variation is then the
partial variation with respect to the test field.
"""
function verification_test_side(problem::Problem, equation::Equation, term::Term)
    messages = String[]
    name = equation_name(equation)
    varied = term_test(term).vertex

    # Rule 2: the test side cannot be averaged, since the variation of an average would
    # couple each test function to its whole neighbourhood.
    if any(vertex -> vertex isa NonlocalAverage, collect_vertices(varied))
        push!(
            messages,
            "equation $name varies a nonlocal average; averages may only appear on the " *
                "flux side of a term (as inputs to constitutive laws)",
        )
        return messages
    end

    # Rule 2: the test side is varied in the current iterate, so it cannot be a value fixed
    # at the start of the step.
    if any(vertex -> vertex isa Previous, collect_vertices(varied))
        push!(
            messages,
            "equation $name varies a previous value; Previous may only appear on the " *
                "flux side of a term",
        )
        return messages
    end

    # Rule 2: the test side must be built from operators, not from constitutive outputs.
    if any(vertex -> vertex isa ConstitutiveOutput, collect_vertices(varied))
        push!(
            messages,
            "equation $name varies a constitutive output; the test side of a term must " *
                "be built from field operators, kinematic vertices and kinematic maps",
        )
        return messages
    end

    # Rule 2: the varied vertex must depend on the equation's test field, since its partial
    # variation with respect to any other field is not tested by this equation.
    fields = varied_fields(varied)
    if !(test_field(equation) in fields)
        push!(
            messages,
            "equation $name is tested by $(test_field(equation)) but one of its terms " *
                "varies $(join(string.(fields), ", "))",
        )
    end
    return messages
end


"""
    verification_conjugacy(problem, assumption, name, term)

XXXX Rule 3: return a message if the test side and flux of `term` (in the equation called
`name`) are not work-conjugate under `assumption`, or if either is a quantity that is only
meaningful under small strains while `assumption` is finite.
"""
function verification_conjugacy(
    problem::Problem,
    assumption::AbstractKinematicAssumption,
    name::Symbol,
    term::Term,
)
    # We first find the quantity tags of the two sides of the term.
    messages = String[]
    test_tag = quantity(term_test(term), problem.fields)
    flux_tag = quantity(term_flux(term), problem.fields)

    # A transform whose inner quantity has no counterpart leaves the flux without a tag.
    if flux_tag === nothing && term_flux(term) isa AbstractTransformVertex
        inner = quantity(term_flux(term).vertex, problem.fields)
        push!(messages, "equation $name transforms $inner, which has no counterpart")
        return messages
    end

    # Without both tags (undeclared fields or outputs) there is nothing more to check here.
    if test_tag === nothing || flux_tag === nothing
        return messages
    end

    # Quantities that only make sense under small strains are flagged under finite strains.
    if assumption isa FiniteStrain
        for tag in (test_tag, flux_tag)
            if requires_small_strain(tag)
                push!(
                    messages,
                    "equation $name uses $tag, which is only meaningful under SmallStrain",
                )
            end
        end
    end

    # Rule 3: the two sides of the term must do work on each other.
    if !are_conjugate(assumption, test_tag, flux_tag)
        push!(
            messages,
            "equation $name pairs $test_tag with $flux_tag, which are not work-conjugate " *
                "under $assumption",
        )
    end
    return messages
end


"""
    verification_measure(problem, assumption, name, term)

XXXX Rule 4: return a message if the flux of `term` (in the equation called `name`) is not
measured per unit of the configuration it is integrated over, suggesting the transform
that would reconcile them, and report interface terms, which cannot yet be assembled.
"""
function verification_measure(
    problem::Problem,
    assumption::AbstractKinematicAssumption,
    name::Symbol,
    term::Term,
)
    messages = String[]
    measure = term_measure(term)
    flux_tag = quantity(term_flux(term), problem.fields)

    # Interface terms are part of the structure but cannot yet be assembled.
    if is_interface_term(term)
        push!(
            messages,
            "equation $name has an interface term; integration over interior facets " *
                "is not yet implemented",
        )
    end

    # Rule 4: the flux must be measured per unit of the configuration integrated over.
    if flux_tag !== nothing && !same_configuration(assumption, flux_tag, measure)
        push!(
            messages,
            "equation $name integrates $flux_tag over $measure" *
                measure_hint(flux_tag, measure),
        )
    end
    return messages
end


"""
    measure_hint(flux_tag, measure)

XXXX Suggest how to reconcile a flux with the measure it is integrated over. The
formulation verification never
inserts transforms itself, because where they go is a modelling decision.
"""
function measure_hint(flux_tag::AbstractQuantity, measure::AbstractMeasure)
    # Over a reference measure, a spatial flux with a reference counterpart can be pulled
    # back; over a current measure, either the measure or the flux has to change.
    counterpart = pulled_back(flux_tag)
    if configuration(measure) isa ReferenceConfiguration && counterpart !== nothing
        return "; wrap the flux in PullBack(…) to integrate it as $counterpart"
    elseif configuration(measure) isa CurrentConfiguration
        return "; integrate over the matching reference measure, or PushForward(…) the flux"
    else
        return ""
    end
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------- Rule 5: the kinematics --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    verification_kinematics(problem)

XXXX Rule 5: return a message for every kinematic vertex built from a field it does not
accept (a strain of a temperature field, or a deformation gradient of a velocity field),
for every kinematic map whose inputs do not match the tags its relation declares, and,
under finite strains, if the motion field is undeclared or does not represent the
displacement.
"""
function verification_kinematics(problem::Problem)
    messages = String[]
    fields = problem_fields(problem)
    for vertex in problem_vertices(problem)
        append!(messages, kinematic_issues(vertex, problem, fields))
    end
    append!(messages, motion_issues(problem, kinematic_assumption(problem)))
    return messages
end


"""
    kinematic_issues(vertex, problem, fields)

XXXX Return the messages for `vertex` under rule 5: whether a kinematic vertex accepts its
field, and whether a kinematic map's binding matches its relation. Other vertices have none.
"""
kinematic_issues(::AbstractVertex, ::Problem, ::Tuple) = String[]

kinematic_issues(vertex::KinematicMap, ::Problem, fields::Tuple) =
    kinematic_binding_issues(vertex, fields)

function kinematic_issues(vertex::AbstractKinematicVertex, problem::Problem, ::Tuple)
    # An undeclared field is reported by rule 1, so only declared fields are checked here.
    field = field_by_name(problem, operand_field(vertex))
    if field === nothing
        return String[]
    end

    # The field's tag must be one the vertex accepts.
    accepted = accepted_field_quantity(vertex)
    represents = field_value_quantity(field)
    if tag_matches(accepted, represents)
        return String[]
    end
    message =
        "$(vertex_label(vertex)) must be built from a field representing " *
        "$(accepted_description(accepted)), but $(field_name(field)) represents " *
        "$represents" * kinematic_hint(vertex, represents)
    return [message]
end


"""
    accepted_description(accepted)

XXXX Return how messages describe the fields a kinematic vertex accepts.
"""
accepted_description(::Type{Displacement}) = "Displacement()"
accepted_description(::Type{AbstractMotion}) =
    "the motion (Displacement(), Velocity() or Acceleration())"


"""
    kinematic_hint(vertex, represents)

XXXX Return a suggestion to append to the message reporting that `vertex` cannot be built
from a field representing `represents`, or an empty string when there is none. The rate of
the deformation gradient is the material gradient of the velocity.
"""
kinematic_hint(::AbstractKinematicVertex, ::AbstractQuantity) = ""
kinematic_hint(vertex::DeformationGradient, ::Velocity) =
    "; the rate Ḟ = ∇_0 v is ReferenceGradient(:$(operand_field(vertex)))"


"""
    motion_issues(problem, assumption)

XXXX Return a message if, under finite strains, the motion field of `problem` is
undeclared, does not represent the displacement (``F = I + ∇_0 u``), or is defined on part
of the body alone. The motion defines the configurations, which must exist on every cell
(a void is a hole in the mesh, not a set of cells without a displacement). Under small
strains there is no motion to check.
"""
motion_issues(::Problem, ::SmallStrain) = String[]

function motion_issues(problem::Problem, assumption::FiniteStrain)
    messages = String[]
    motion = motion_field(assumption)
    field = field_by_name(problem, motion)

    # The motion must be a declared field representing the displacement.
    if field === nothing
        push!(messages, "FiniteStrain motion field $motion is not declared")
    elseif !(field_value_quantity(field) isa Displacement)
        push!(
            messages,
            "FiniteStrain motion field $motion must represent Displacement(), but " *
                "represents $(field_value_quantity(field))",
        )
    end

    # The motion must be defined on every cell, since it carries the configurations.
    if field !== nothing && field_domain(field) !== nothing
        push!(
            messages,
            "FiniteStrain motion field $motion is defined only on the cell set " *
                "$(field_domain(field)), but the motion must be defined on every cell; " *
                "please remove its on = :$(field_domain(field)) (a void is a hole in the " *
                "mesh)",
        )
    end
    return messages
end


# ---------------------------------------------------------------------------------------- #
# ---------------------------- Rule 6: constitutive bindings ----------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    binding_label(binding)

XXXX Return the name of `binding` (with its constitutive law's, when it has a name of its
own), followed by the parameters and initial state that vary through the body, if any:
`NeoHookean (varying shear_modulus)`, `rubber: NeoHookean (varying initial κ)`.
"""
function binding_label(binding::ConstitutiveClosure)
    constitutive_law = string(constitutive_law_name(binding.constitutive_law))
    name = binding_name(binding)
    label =
        name === constitutive_law_name(binding.constitutive_law) ? constitutive_law :
        "$name: $constitutive_law"
    varying = String[string(parameter) for parameter in keys(binding.parameters)]
    append!(varying, ["initial $variable" for variable in keys(binding.initial_state)])
    if isempty(varying)
        return label
    end
    return label * " (varying " * join(varying, ", ") * ")"
end


"""
    verification_constitutive(problem)

XXXX Rule 6: return a message for every binding whose inputs do not match its constitutive
law's declared slots, every inconsistent dependency or density-output declaration, every
output vertex that names an output its constitutive law does not have, and every inertial
force whose density or acceleration cannot be read (see [`inertia_issues`](@ref)).
"""
function verification_constitutive(problem::Problem)
    messages = String[]

    # Each binding must match its constitutive law's declared input slots.
    for binding in problem_constitutive(problem)
        append!(messages, binding_issues(binding, problem.fields))
        append!(messages, dependency_issues(binding.constitutive_law))
        append!(messages, density_output_issues(binding.constitutive_law))
    end

    # Each inertial force must find its density, and be given an acceleration.
    for vertex in problem_vertices(problem)
        if vertex isa InertialForce
            append!(messages, inertia_issues(vertex, problem.fields))
        end
    end

    # Each output vertex must name an output the constitutive law has.
    for (equation, term) in problem_terms(problem)
        for vertex in collect_vertices(term_flux(term))
            if vertex isa ConstitutiveOutput
                outputs = constitutive_law_outputs(constitutive_law(vertex))
                if !haskey(outputs, vertex.name)
                    valid = join(string.(keys(outputs)), ", ")
                    push!(
                        messages,
                        "equation $(equation_name(equation)) uses output " *
                            "$(vertex.name) of constitutive law $(constitutive_law_name(
                                constitutive_law(vertex),
                            )); " *
                            "please choose from: " *
                            valid,
                    )
                end
            end
        end
    end
    return messages
end


"""
    dependency_issues(law)

XXXX Return messages for declared dependencies that name unknown outputs or input slots.
"""
function dependency_issues(law::AbstractConstitutiveLaw)
    messages = String[]
    inputs = constitutive_law_inputs(law)
    outputs = constitutive_law_outputs(law)
    for (output_name, slots) in pairs(output_dependencies(law))
        # Each declared output must be one that the law actually produces.
        if !haskey(outputs, output_name)
            push!(
                messages,
                "law $(constitutive_law_name(law)) declares dependencies for unknown " *
                    "output $output_name",
            )
        end

        # Each slot that the output depends on must be one of the law's inputs.
        for slot in slots
            if !haskey(inputs, slot)
                push!(
                    messages,
                    "law $(constitutive_law_name(law)) output $output_name depends on " *
                        "unknown input $slot",
                )
            end
        end
    end
    return messages
end


# ---------------------------------------------------------------------------------------- #
# ---------------------------- Rule 7: interpolation families ---------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    verification_interpolations(problem)

XXXX Rule 7: return a message for every field whose interpolation family is not supported,
for every element-local field (whose static condensation is not yet written), and for every
operator applied to a field whose interpolation is not regular enough for it (see
[`verification_regularity`](@ref)).
"""
function verification_interpolations(problem::Problem)
    messages = verification_regularity(problem)
    for field in problem.fields
        # The single gate on interpolation families.
        if !is_supported_family(field_interpolation(field))
            push!(messages, unsupported_family_message(field))
        end

        # Static condensation of element-local fields is not yet written.
        if field.element_local
            push!(
                messages,
                "field $(field_name(field)) is element-local; static condensation is " *
                    "not yet implemented",
            )
        end
    end
    return messages
end


"""
    verification_regularity(problem)

XXXX Rule 7: return a message for every operator (or kinematic vertex) applied, on either
side of a weak term, to a field of a supported family whose conformity is too weak for it
(see [`supports_operator`](@ref)), such as a second gradient of a ``C^0`` Lagrange field.
Each field and kind of operator is reported once.
"""
function verification_regularity(problem::Problem)
    messages = String[]
    reported = Tuple{Symbol,DataType}[]
    for (_, term) in weak_form_terms(problem)
        for side in (term_test(term), term_flux(term))
            for vertex in collect_vertices(side)
                # Only operators on declared fields of supported families are checked here.
                if !(vertex isa AbstractFieldOperator || vertex isa AbstractKinematicVertex)
                    continue
                end
                field = field_by_name(problem, operand_field(vertex))
                if field === nothing || !is_supported_family(field_interpolation(field))
                    continue
                end

                # The family's conformity must be regular enough for the operator.
                conformity = family_conformity(field_interpolation(field))
                key = (field_name(field), typeof(vertex))
                if supports_operator(conformity, vertex) || key in reported
                    continue
                end
                push!(reported, key)
                push!(messages, regularity_message(field, vertex, conformity))
            end
        end
    end
    return messages
end


"""
    regularity_message(field, vertex, conformity)

XXXX Return the message reporting that `vertex` cannot be applied to `field`, whose
interpolation has the conformity `conformity`.
"""
function regularity_message(field::Field, vertex::AbstractVertex, conformity)
    family = interpolation_family(field_interpolation(field))
    message =
        "field $(field_name(field)) uses $family ($(nameof(typeof(conformity)))), " *
            "which cannot represent the $(operator_description(vertex)) taken by $vertex"
    if vertex isa SecondGradient
        message *=
            "; write the problem in a mixed (micromorphic) form with an auxiliary " *
                "gradient field, since C^0 interior-penalty terms are not yet implemented"
    end
    return message
end


# ---------------------------------------------------------------------------------------- #
# ----------------------------- Rule 8: boundary conditions ------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    verification_boundary_conditions(problem)

XXXX Rule 8: return the messages of [`verification_schedule`](@ref), of
[`verification_boundary_condition`](@ref) for every condition as written, and, phase by
phase, of [`verification_conflicts`](@ref) and (in strict mode) one for every non-standard
trace that is left defaulted to zero. When the problem has several phases, the messages that
belong to one phase name it.
"""
function verification_boundary_conditions(problem::Problem)
    messages = String[]

    # The schedule itself must make sense.
    append!(messages, verification_schedule(problem))

    # Each condition is checked once, as it was written.
    for bc in written_conditions(problem)
        append!(messages, verification_boundary_condition(problem, bc))
    end

    # Conflicts and defaulted traces depend on the phase, after inheritance.
    phases = problem_phases(problem)
    for (index, phase) in enumerate(phases)
        prefix = length(phases) > 1 ? "in phase $(phase_name(phase)), " : ""
        conditions = phase_conditions(problem, index)
        for message in verification_conflicts(problem, conditions)
            push!(messages, prefix * message)
        end
        if index == 1
            append!(messages, first_phase_hold_issues(conditions))
        end
        if problem.strict_boundaries
            for message in strict_boundary_issues(problem, index)
                push!(messages, prefix * message)
            end
        end
    end
    return messages
end


"""
    solution_value_issues(problem, bc, location)

XXXX Return a message when the value of `bc` reads the solution where it cannot yet: a
[`Hold`](@ref) or a [`PrescribedRate`](@ref) on anything but an essential condition (a
held load needs the reaction of the previous phase, and an integrated load is not yet
built), or a `PrescribedRate` on a field whose integrator does not define its order. A
field without an integrator is quasi-static, and today's `QuasiStatic()` has no rates to
integrate one with. `location` names the regions in the messages.
"""
function solution_value_issues(problem::Problem, bc::AbstractBoundaryCondition, location::String)
    messages = String[]
    value = bc_value(bc)
    if !reads_solution(value)
        return messages
    end
    label = "value of $(condition_label(bc)) on field $(bc_field(bc)) $location"
    kind = value isa Hold ? "Hold()" : "PrescribedRate"
    if !(bc isa EssentialBC)
        push!(
            messages,
            "$label is a $kind, which only an essential condition may have so far " *
                "(a held or integrated load is not yet implemented)",
        )
        return messages
    end

    # A prescribed rate is integrated by the integrator of the field it constrains.
    if value isa PrescribedRate
        target_name = first(translated_condition(problem, bc))
        integrator = field_integrator(problem, target_name)
        if integrator === nothing || integrator isa QuasiStatic
            push!(
                messages,
                "$label is a PrescribedRate, but field $target_name is quasi-static, whose " *
                    "rates all vanish; give it BackwardEuler() or Newmark(...) in " *
                    "time_integration (a quasi-static field that computes rates is not yet " *
                    "implemented)",
            )
        elseif value.order > max_order(integrator)
            push!(
                messages,
                "$label is a PrescribedRate of order $(value.order), which " *
                    "$(integrator_label(integrator)), the integrator of field " *
                    "$target_name, does not define",
            )
        end
    end
    return messages
end


"""
    first_phase_hold_issues(conditions)

XXXX Return a message for every condition among `conditions` (those of the first phase) that
holds a value with `Hold()`, as its value or as the initial value or rate of a
[`PrescribedRate`](@ref): there is no committed solution to read before the analysis
starts, and initial conditions are not yet implemented.
"""
function first_phase_hold_issues(conditions)
    messages = String[]
    for bc in conditions
        value = bc_value(bc)
        holds =
            value isa Hold ||
            (value isa PrescribedRate && (value.initial isa Hold || value.initial_rate isa Hold))
        if holds
            push!(
                messages,
                "$(condition_label(bc)) on field $(bc_field(bc)) on $(regions_label(bc)) " *
                    "holds a value with Hold() in the first phase, where there is no " *
                    "solution to read (initial conditions are not yet implemented)",
            )
        end
    end
    return messages
end


"""
    strict_boundary_issues(problem, phase)

XXXX Return a message for every non-standard trace that no claim covers at all in `phase`.
Traces covered on only some components leave a remainder whose existence depends on the
spatial dimension, which the compile step checks.
"""
function strict_boundary_issues(problem::Problem, phase)
    messages = String[]
    for status in boundary_status(problem, phase)
        if status.status isa DefaultedToZero &&
            selects_all(status.components) &&
            !is_standard_trace(status.trace)
            push!(
                messages,
                "trace $(status.trace) of field $(status.field) on " *
                    "$(region_label(status.region)) is not specified " *
                    "(strict_boundaries = true)",
            )
        end
    end
    return messages
end


"""
    verification_schedule(problem)

XXXX Return a message for every phase name used twice, every phase that can never be reached
(after a phase that never ends, or ending no later than the phase before it), and every
release that removes nothing.
"""
function verification_schedule(problem::Problem)
    messages = String[]
    phases = problem_phases(problem)

    # Phase names must be unique, since messages and reports name phases.
    seen = Symbol[]
    for phase in phases
        if phase_name(phase) in seen
            push!(messages, "phase $(phase_name(phase)) is declared more than once")
        end
        push!(seen, phase_name(phase))
    end

    # Phases must end in order, and only the last may never end.
    previous_time = 0.0
    for (index, phase) in enumerate(phases)
        if phase.until isa Never && index < length(phases)
            push!(
                messages,
                "phase $(phase_name(phase)) never ends, so phase " *
                    "$(phase_name(phases[index+1])) is never reached",
            )
        elseif phase.until isa AtTime
            if phase.until.time <= previous_time
                push!(
                    messages,
                    "phase $(phase_name(phase)) ends at time $(phase.until.time), " *
                        "which is not after $(previous_time)",
                )
            end
            previous_time = phase.until.time
        end
    end

    # A release that removes nothing is almost always a mistyped region or field.
    for (phase, release) in ineffective_releases(problem.schedule)
        push!(
            messages,
            "phase $(phase_name(phase)) releases trace $(bc_trace(release)) of field " *
                "$(bc_field(release)) on $(regions_label(release))" *
                "$(selection_label(bc_components(release))), which it does not inherit",
        )
    end
    return messages
end


"""
    verification_boundary_condition(problem, bc)

XXXX Return a message if `bc` targets an undeclared field; acts on a kind of region it
cannot act on; targets a trace that the weak form does not produce; pairs a quantity with a
trace it is not conjugate to; cannot be imposed by the field's interpolation; selects
components badly (including a [`Tangential`](@ref) selection that cannot hold on its
mesh, see [`tangential_issues`](@ref)); has a value of the wrong shape; depends on the
solution in a way its category does not allow; or, in strict mode, has a negative
[`Robin`](@ref) coefficient.
"""
function verification_boundary_condition(problem::Problem, bc::AbstractBoundaryCondition)
    messages = String[]
    location = "on $(regions_label(bc))"

    # The condition's field must be declared.
    written = field_by_name(problem, bc_field(bc))
    if written === nothing
        push!(messages, "boundary condition targets undeclared field $(bc_field(bc))")
        return messages
    end

    # Where it acts is checked on the discretised fields, after the template's
    # translation: the target field, its trace and the selection of its components.
    target_name, trace, selection = translated_condition(problem, bc)
    target = field_by_name(problem, target_name)
    if target === nothing
        push!(
            messages,
            "boundary condition is translated onto undeclared field $target_name",
        )
        return messages
    end

    # The condition must act on a kind of region that can carry it.
    issue = region_issue(bc)
    if issue !== nothing
        push!(messages, "boundary condition on field $(bc_field(bc)): " * issue)
    end

    # The trace must be one that the weak form actually produces for this field; values at
    # points or along edges are discrete, and are not traces of the weak form.
    derived = derived_traces(problem, target_name)
    if !is_discrete_condition(bc) && !(trace in derived)
        available = isempty(derived) ? "none" : join(string.(derived), ", ")
        push!(
            messages,
            "trace $trace of field $target_name $location does not appear in " *
                "the weak form (derived traces: $available)",
        )
    end

    # A natural condition's quantity must do work against its trace.
    if bc isa NaturalBC && conjugate_trace(bc_quantity(bc)) != bc_trace(bc)
        push!(
            messages,
            "$(bc_quantity(bc)) is conjugate to $(conjugate_trace(bc_quantity(bc))), " *
                "not to $(bc_trace(bc))",
        )
    end

    # Only supported families have a meaningful conformity to impose against, and it is the
    # translated trace that is imposed.
    if bc isa EssentialBC && is_supported_family(field_interpolation(target))
        if essential_imposition(target, trace, selection) isa WeakImposition
            push!(
                messages,
                "trace $trace of field $target_name cannot be imposed strongly by its " *
                    "interpolation, and weak (Nitsche) imposition is not yet implemented",
            )
        end
    end

    # The value is written for the continuum quantity, so its components and shape are
    # checked against the field it was written on.
    if bc isa PeriodicBC
        append!(messages, periodic_value_issues(bc, written))
        return messages
    elseif bc isa Union{EssentialBC,NaturalBC}
        append!(messages, verification_condition_value(bc, written, location))
        append!(messages, solution_value_issues(problem, bc, location))
    end

    # A tangential selection must make sense on the mesh the reduction describes, and a
    # coefficient split along the normal needs a vector trace to split.
    label = "$(condition_label(bc)) on field $(bc_field(bc)) $location"
    for issue in tangential_issues(bc, dimensional_reduction(problem))
        push!(messages, "$label $issue")
    end
    assumption = kinematic_assumption(problem)
    for issue in normal_tangential_issues(bc, field_shape(written), assumption)
        push!(messages, "$label $issue")
    end
    for issue in frame_component_issues(bc, written, dimensional_reduction(problem))
        push!(messages, "$label $issue")
    end

    # A positive Robin coefficient resists; a negative one pushes the trace away from its
    # reference, which is almost never physical (a negative stiffness has its uses, so
    # only strict mode reports it).
    value = bc_value(bc)
    if problem.strict_boundaries &&
        value isa Robin &&
        any(<(0.0), coefficient_values(value.coefficient))
        push!(
            messages,
            "value of $(condition_label(bc)) on field $(bc_field(bc)) $location has a " *
                "negative Robin coefficient $(value.coefficient), which pushes the trace " *
                "away from its reference; a positive coefficient resists " *
                "(strict_boundaries = true)",
        )
    end
    return messages
end


"""
    verification_condition_value(bc, target, location)

XXXX Return a message for every badly formed component selection of `bc`, every value of the
wrong shape for the field `target` it is written on, a dependence on the current position by
anything but a follower load, and a [`Robin`](@ref) value on anything but a natural
condition. `location` names the regions in the messages.
"""
function verification_condition_value(
    bc::Union{EssentialBC,NaturalBC},
    target::Field,
    location::String,
)
    messages = String[]
    label = "$(condition_label(bc)) on field $(bc_field(bc)) $location"
    components = bc_components(bc)
    full_shape = full_value_shape(bc, field_shape(target))

    # A selection must be well formed, and a scalar has no components to select.
    for issue in selection_issues(components)
        push!(messages, "$label $issue")
    end
    if full_shape isa ScalarValue && !selects_all(components)
        push!(messages, "$label selects components of a scalar")
    end

    # The value (or the reference value of a Robin condition) must have the right shape.
    shape = condition_value_shape(bc, full_shape)
    for issue in prescription_shape_issues(bc_value(bc), shape)
        push!(messages, "value of $label $issue")
    end

    # Only a follower load may depend on the current position.
    is_follower = bc isa NaturalBC && is_follower_quantity(bc_quantity(bc))
    if depends_on_current_position(bc_value(bc)) && !is_follower
        push!(
            messages,
            "value of $label depends on the current position, which only a follower " *
                "load (a quantity per unit current area) may",
        )
    end

    # Only a natural condition's load can be affine in the trace it works against.
    if depends_on_trace(bc_value(bc)) && !(bc isa AbstractNaturalCondition)
        push!(
            messages,
            "value of $label is a Robin value, which only a natural condition may have",
        )
    end
    return messages
end


"""
    verification_conflicts(problem, conditions)

XXXX Return a message for every pair of claims (by `conditions`, or by boundary terms
written in the equations) on overlapping components of the same trace on the same region
that cannot both hold: anything together with an essential condition, or two natural
conditions. A natural condition and boundary terms written in the equations may share
components, since the terms are part of the weak form and their sum is explicit there.
"""
function verification_conflicts(problem::Problem, conditions)
    messages = String[]
    claims = trace_claims(problem, conditions; include_discrete=true)
    for i in eachindex(claims), j in eachindex(claims)
        a = claims[i]
        b = claims[j]

        # Each pair is considered once, and only on the same trace of the same region.
        if j <= i || a.region != b.region || a.field !== b.field || a.trace != b.trace
            continue
        end
        if !overlaps(a.components, b.components) || !claims_conflict(a, b)
            continue
        end
        push!(
            messages,
            "trace $(a.trace) of field $(a.field) on $(region_label(a.region)) is " *
                "claimed by both $(claim_label(a)) and $(claim_label(b))",
        )
    end
    return messages
end


"""
    claims_conflict(a, b)

XXXX Return `true` when the claims `a` and `b` on the same components cannot both hold.
"""
function claims_conflict(a::TraceClaim, b::TraceClaim)
    # An essential condition constrains the trace, so nothing else can claim it.
    if a.source isa AbstractEssentialCondition || b.source isa AbstractEssentialCondition
        return true
    end

    # Two natural conditions would be silently superposed.
    both_natural =
        a.source isa AbstractNaturalCondition && b.source isa AbstractNaturalCondition
    return both_natural
end


"""
    claim_label(claim)

XXXX Return a description of what makes `claim`, for messages.
"""
function claim_label(claim::TraceClaim)
    label = if claim.source isa AbstractBoundaryCondition
        condition_label(claim.source)
    else
        "a boundary term"
    end
    return label * selection_label(claim.components)
end


# ---------------------------------------------------------------------------------------- #
# ---------------------------------- Rule 9: linearity ----------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    verification_linearity(problem)

XXXX Rule 9: return a message if `problem` is declared linear but its residual is not affine
in the unknowns.
"""
function verification_linearity(problem::Problem)
    messages = String[]

    # The claim is checked once, here, so that the solver can trust it without rechecking.
    if problem.linear === true && !is_affine(problem)
        push!(
            messages,
            "the problem is declared linear but its residual is not affine in the " *
                "unknowns under $(kinematic_assumption(problem))",
        )
    end
    return messages
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------ Rule 10: dependence on unknowns ------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    verification_dependence(problem)

XXXX Rule 10: return a message for every equation whose residual depends on none of the
unknowns, naming the laws whose dependency declarations should be checked.

Such an equation contributes empty rows to the tangent, so the system is singular whatever
the formulation. Saddle points are unaffected: the incompressibility equation tested by
``δp`` has a zero diagonal block, but still depends on ``u``.
"""
function verification_dependence(problem::Problem)
    messages = String[]
    assumption = kinematic_assumption(problem)
    unknowns = field_names(problem)

    for equation in problem.equations
        name = equation_name(equation)

        # An undeclared test field has already been reported by rule 2, and a flux without
        # a tag (an undeclared field or an unknown output) by rules 1, 3 or 6, so we do
        # not repeat them as a missing dependence.
        if field_by_name(problem, test_field(equation)) === nothing
            continue
        end
        untagged = term -> quantity(term_flux(term), problem.fields) === nothing
        if any(untagged, equation_terms(equation))
            continue
        end

        # An equation without terms has nothing to depend on.
        terms = equation_terms(equation)
        if isempty(terms)
            push!(
                messages,
                "equation $name has no terms, so its rows of the tangent are empty",
            )
            continue
        end

        # We gather every unknown the equation's terms depend on, and the constitutive laws they use.
        dependencies = Symbol[]
        constitutive_laws = Symbol[]
        for term in terms
            for field in term_dependencies(term, assumption)
                push_unique!(dependencies, field)
            end
            for binding in collect_constitutive(term_flux(term))
                law_label = constitutive_law_name(binding.constitutive_law)
                push_unique!(constitutive_laws, law_label)
            end
        end

        # Undeclared fields were reported by rule 1, so only declared ones count here.
        if !any(field -> field in unknowns, dependencies)
            hint = if isempty(constitutive_laws)
                ""
            else
                "; check the dependency declarations of " *
                    join(string.(constitutive_laws), ", ")
            end
            push!(
                messages,
                "equation $name does not depend on any unknown, so its rows of the " *
                    "tangent are empty" * hint,
            )
        end
    end
    return messages
end


# ---------------------------------------------------------------------------------------- #
# -------------------------------- Rule 11: nonlocal averages ---------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    verification_nonlocal(problem)

XXXX Rule 11: return a message for every nonlocal average of another average, and the
messages of [`verification_lagged_state`](@ref).

Assembly evaluates the inputs of every average first, then the averages, then the
constitutive laws that read them (see `assembly/kernels.jl`); a nested average would need a
further pass.

When the averaged quantity depends only on the current global iterate (the equivalent strain
of nonlocal damage, say), each point's local update stays local. When it is produced by the
local update that reads it (the plastic strain of nonlocal plasticity), the local problems
are coupled across the neighbourhood. A constitutive law cannot read an average of its own
current outputs (the graph cannot express the cycle, since a binding's inputs exist before
its outputs), but it can read an average of its own *lagged* state, through
[`StateOf`](@ref): the coupling is then iterated together with the global Newton iteration,
and checked here like any other vertex.
"""
function verification_nonlocal(problem::Problem)
    messages = String[]
    averages = nonlocal_averages(problem)
    for average in averages
        # An average must not contain another average.
        if any(vertex -> vertex isa NonlocalAverage, collect_vertices(average.vertex))
            push!(
                messages,
                "a nonlocal average averages another nonlocal average; nested averages " *
                    "are not yet supported",
            )
        end
    end
    append!(messages, verification_lagged_state(problem))
    return messages
end


"""
    verification_lagged_state(problem)

XXXX Rule 11: return a message for every [`StateOf`](@ref) vertex that names a constitutive
law no binding of `problem` uses (or that several use), a state variable its law does not
declare (see [`constitutive_law_state`](@ref)), a tag other than the declared one, or a
constitutive law without internal state, and for every one that is not beneath a nonlocal
average, where alone the lag means something.
"""
function verification_lagged_state(problem::Problem)
    messages = String[]
    bindings = problem_constitutive(problem)

    # Every lagged state must resolve, by name, to exactly one binding, whose constitutive
    # law declares it. A binding goes by its constitutive law's name unless it is given one of its own.
    for vertex in problem_vertices(problem)
        if !(vertex isa StateOf)
            continue
        end
        label = "StateOf($(repr(vertex.closure)), $(repr(vertex.variable)))"
        matches =
            filter(binding -> binding_name(binding) === vertex.closure, bindings)
        if isempty(matches)
            push!(messages, "$label names a binding that the problem does not use")
            continue
        elseif length(matches) > 1
            push!(
                messages,
                "$label is ambiguous: several bindings are called $(vertex.closure); " *
                    "give them distinct names with ConstitutiveClosure(…; name = …)",
            )
            continue
        end
        constitutive_law = only(matches).constitutive_law
        declared = constitutive_law_state(constitutive_law)
        if !haskey(declared, vertex.variable)
            valid = isempty(declared) ? "none" : join(string.(keys(declared)), ", ")
            push!(
                messages,
                "$label names a state variable that law $(vertex.closure) does not " *
                    "declare, please choose from: $valid",
            )
        elseif declared[vertex.variable] != vertex.quantity
            push!(
                messages,
                "$label carries $(vertex.quantity), but law $(vertex.closure) declares " *
                    "$(declared[vertex.variable])",
            )
        end
        if initial_state(constitutive_law) === nothing
            push!(
                messages,
                "$label reads law $(vertex.closure), which carries no state"
            )
        end
    end

    # The lag only means something beneath an average.
    for vertex in vertices_outside_averages(problem)
        if vertex isa StateOf
            push!(
                messages,
                "StateOf($(repr(vertex.closure)), $(repr(vertex.variable))) is not " *
                    "beneath a nonlocal average; a constitutive law reads its own state " *
                    "directly",
            )
        end
    end
    return messages
end


"""
    problem_vertices(problem)

XXXX Return every distinct vertex beneath the test and flux sides of every term of
`problem`.
"""
function problem_vertices(problem::Problem)
    vertices = AbstractVertex[]
    for (_, term) in problem_terms(problem)
        for side in (term_test(term), term_flux(term))
            for vertex in collect_vertices(side)
                push_unique!(vertices, vertex)
            end
        end
    end
    return vertices
end


"""
    vertices_outside_averages(problem)

XXXX Return every distinct vertex of `problem` that can be reached from a term without
passing through a nonlocal average.
"""
function vertices_outside_averages(problem::Problem)
    vertices = AbstractVertex[]
    for (_, term) in problem_terms(problem)
        for side in (term_test(term), term_flux(term))
            collect_outside_averages!(vertices, side)
        end
    end
    return vertices
end


"""
    collect_outside_averages!(vertices, vertex)

XXXX Append `vertex` and everything beneath it to `vertices`, stopping at nonlocal averages.
"""
function collect_outside_averages!(vertices::Vector{AbstractVertex}, vertex::AbstractVertex)
    if vertex isa NonlocalAverage
        return nothing
    end
    push_unique!(vertices, vertex)
    for child in subvertices(vertex)
        collect_outside_averages!(vertices, child)
    end
    return nothing
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------- Rule 12: time integration ------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    verification_time_integration(problem)

XXXX Rule 12: return a message for every entry of the `time_integration` of `problem` that
names an undeclared field, the messages of [`rate_issues`](@ref) for every [`Rate`](@ref),
and a message for every [`Previous`](@ref) of a vertex that depends on no field (lagged
state, or a constitutive law output that depends on no input), whose value at the start of
the step is not something the history can hold.
"""
function verification_time_integration(problem::Problem)
    messages = String[]

    # Every integrator must belong to a declared field.
    declared = field_names(problem)
    for name in keys(time_integration(problem))
        if !(name in declared)
            valid = join(string.(declared), ", ")
            push!(
                messages,
                "time_integration names undeclared field $name, please choose from: $valid",
            )
        end
    end

    # Every rate must resolve to one integrator that defines its order, and every previous
    # value must be of something computed from the fields.
    assumption = kinematic_assumption(problem)
    for vertex in problem_vertices(problem)
        if vertex isa Rate
            append!(messages, rate_issues(problem, vertex))
        elseif vertex isa Previous && isempty(vertex_fields(vertex.vertex, assumption))
            push!(
                messages,
                "$(previous_label(vertex)) depends on no field; Previous only applies to " *
                    "quantities computed from the fields",
            )
        end
    end
    return messages
end


"""
    rate_issues(problem, rate)

XXXX Return a message when `rate` depends on no field; names, through its `field`, a field
that its vertex does not depend on; is integrated by a declared field without an integrator;
depends on fields with different integrators without naming one; or has an order that its
integrator does not define. Undeclared fields are left to rule 1.
"""
function rate_issues(problem::Problem, rate::Rate)
    label = rate_label(rate)
    fields = vertex_fields(rate.vertex, kinematic_assumption(problem))
    if isempty(fields)
        return ["$label depends on no field, so no time integrator applies to it"]
    end

    # A named field must be one the rate depends on; it then decides alone.
    if rate.field !== nothing
        if !(rate.field in fields)
            valid = join(string.(fields), ", ")
            return [
                "$label names field $(rate.field), which its vertex does not depend on, " *
                    "please choose from: $valid",
            ]
        end
        fields = [rate.field]
    end
    fields = filter(name -> field_by_name(problem, name) !== nothing, fields)

    # Every field that integrates the rate needs an integrator, given explicitly.
    integrated = Pair{Symbol,AbstractTimeIntegrator}[]
    missing_fields = Symbol[]
    for name in fields
        integrator = field_integrator(problem, name)
        if integrator === nothing
            push!(missing_fields, name)
        else
            push!(integrated, name => integrator)
        end
    end
    if !isempty(missing_fields)
        names = join(string.(missing_fields), ", ")
        example = join(["$name = BackwardEuler()" for name in missing_fields], ", ")
        return [
            "$label is integrated by field(s) $names, which have no time integrator; " *
                "give one with time_integration = ($example,), or QuasiStatic() for a " *
                "steady solve",
        ]
    end

    # The fields must agree on the integrator, unless the rate names the one it uses.
    integrators = unique(AbstractTimeIntegrator[last(entry) for entry in integrated])
    if length(integrators) > 1
        described = join(
            [
                "$name ($(integrator_label(integrator)))" for
                (name, integrator) in integrated
            ],
            ", ",
        )
        return [
            "$label depends on fields with different time integrators, $described; " *
                "name the one that integrates it with Rate(…; field = :$(first(fields)))",
        ]
    elseif isempty(integrators)
        return String[]
    end

    # The integrator must define the order of the rate.
    integrator = only(integrators)
    if rate.order > max_order(integrator)
        return [
            "$label has order $(rate.order), which $(integrator_label(integrator)) does " *
                "not define (it defines rates up to order $(max_order(integrator)))",
        ]
    end
    return String[]
end


# ---------------------------------------------------------------------------------------- #
# --------------------------------- Rule 13: quadrature ---------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    verification_quadrature(problem)

XXXX Rule 13: return a message for everything stored at quadrature points that the terms of
`problem` integrate with different rules on some reference shape (see
[`point_data_items`](@ref)). Such data lives at the points of one rule: a constitutive law
with state read by a stiffness at one point and by an inertia at three would carry two
unrelated histories. It is never transferred between rules, so the terms must share their
quadrature. Automatic terms already do (see [`term_degree`](@ref)), so what is reported is
an explicit degree that disagrees, or data read both in the volume and on facets.
"""
function verification_quadrature(problem::Problem)
    messages = String[]
    labelled = labelled_terms(problem)
    for (item, reads) in point_data_items(problem)
        users = [(label, term) for (label, term) in labelled if term_reads(term, reads)]
        if length(users) < 2
            continue
        end

        # One message per item, for the first shape on which its rules differ.
        for shape in QUADRATURE_SHAPES
            rules = [term_rule(term, problem, shape) for (_, term) in users]
            if all(==(first(rules)), rules)
                continue
            end
            described = join(
                [
                    "$label: degree $(term_degree(term, problem, shape))" *
                        (is_volume_term(term) ? "" : " on facets") for
                    (label, term) in users
                ],
                "; ",
            )
            push!(
                messages,
                "$item is stored at quadrature points, but its terms are integrated " *
                    "with different quadratures on $(shape_label(shape)) ($described); " *
                    "give them the same quadrature with Term(…; " *
                    "quadrature = d), or leave " *
                    "them automatic",
            )
            break
        end
    end
    return messages
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------- Explanation -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    explain(problem)

XXXX Return a human-readable summary of `problem`: its kinematic assumption, its dimensional
reduction, its sign convention, its fields (with the physical axes each vector field lies
along), its equations, constitutive laws, whether it is linear, the time integrator of each
field, the history kept from one step to the next, how each term is integrated, and, phase
by phase, the status of every derived boundary trace and the discrete conditions (at
points and along edges).
"""
function explain(problem::Problem)
    lines = String["Problem under $(kinematic_assumption(problem))"]
    reduction = dimensional_reduction(problem)
    push!(lines, "  reduction: $(reduction_label(reduction))")
    push!(lines, "  sign convention: $(convention_label(sign_convention(problem)))")

    # Fields, with their interpolations and, for a vector field, the axes it lies along.
    push!(lines, "  fields:")
    for field in problem.fields
        spec = field_interpolation(field)
        axes = field_axes(field, reduction)
        along = isempty(axes) ? "" : ", along axes $axes"
        push!(
            lines,
            "    $(field_name(field)): $(nameof(typeof(field_shape(field)))), " *
                "$(interpolation_family(spec)) order $(interpolation_order(spec))$along",
        )
    end

    # Equations and constitutive laws.
    push!(lines, "  equations: " * join(string.(equation_names(problem)), ", "))
    constitutive_law_names =
        [binding_label(binding) for binding in problem_constitutive(problem)]
    push!(
        lines,
        "  constitutive_laws: " *
            (isempty(constitutive_law_names) ? "none" : join(constitutive_law_names, ", "))
    )
    push!(lines, "  linear (inferred): $(is_affine(problem))")

    # The time integrator of every field that has one.
    integrators = String[
        "$name: $(integrator_label(integrator))" for
        (name, integrator) in pairs(time_integration(problem))
    ]
    summary = isempty(integrators) ? "none" : join(integrators, ", ")
    push!(lines, "  time integration: " * summary)
    append!(lines, history_lines(problem, "  "))

    # How every term is integrated.
    push!(lines, "  quadrature:")
    for (label, term) in labelled_terms(problem)
        push!(lines, "    $label: $(quadrature_summary(term, problem))")
    end

    # The status of every derived trace on every named region, phase by phase.
    phases = problem_phases(problem)
    for (index, phase) in enumerate(phases)
        indent = "  "
        if length(phases) > 1
            push!(lines, "  phase $(phase_name(phase)) (until $(phase.until)):")
            indent = "    "
        end
        append!(lines, explain_phase(problem, index, indent))
    end
    return join(lines, "\n")
end


"""
    explain_phase(problem, phase, indent)

XXXX Return the lines of [`explain`](@ref) for the phase `phase`: the status of every
derived trace, and the discrete conditions, indented by `indent`.
"""
function explain_phase(problem::Problem, phase, indent::String)
    lines = String[]

    # Every derived trace, component by component.
    push!(lines, indent * "boundary traces:")
    for status in boundary_status(problem, phase)
        push!(
            lines,
            indent *
                "  $(region_label(status.region)): $(status.field) $(status.trace)" *
                "$(selection_label(status.components)) — $(status_label(status.status))",
        )
    end

    # Conditions at points and along edges are not traces, so they are listed apart.
    discrete = filter(is_discrete_condition, phase_conditions(problem, phase))
    if !isempty(discrete)
        push!(lines, indent * "discrete conditions:")
        for bc in discrete
            push!(
                lines,
                indent *
                    "  $(region_label(bc_region(bc))): $(bc_field(bc)) $(bc_trace(bc))" *
                    "$(selection_label(bc_components(bc))) — Prescribed",
            )
        end
    end
    return lines
end
