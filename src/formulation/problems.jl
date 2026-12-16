#=
YYYY
Problems.

A problem gathers the fields, the equations and the boundary conditions (as a schedule of
phases, see `schedules.jl`), the time integrator of each field that is integrated in time,
together with the declarations that everything else depends on: the kinematic
assumption, the dimensional reduction by which the mesh sits in three-dimensional space
(see `core/reductions.jl`), and the sign convention in which the user's values are given
and results are reported (see `core/sign_conventions.jl`). It also records an optional
user claim that the problem is linear, which the formulation verification checks once
against the structure of the formulation.
=#


"""
    Problem(; fields, equations = (), boundary_conditions = (), schedule = nothing,
              kinematics, reduction = NoReduction(),
              sign_convention = TensionPositive(), time_integration = (;),
              linear = nothing, strict_boundaries = false, template = NoTemplate())

XXXX A formulation, ready to be verified and (eventually) compiled against a mesh.

# Fields
- `fields::Fs`: a tuple of [`Field`](@ref)s. Their order is the order of the fields in
  the degree-of-freedom handler and the coupling matrix.
- `equations::Es`: a tuple of [`Equation`](@ref)s, one per test field.
- `schedule::S`: the [`Schedule`](@ref) of boundary conditions. Giving
  `boundary_conditions` instead (a tuple of [`AbstractBoundaryCondition`](@ref)s) makes a
  single phase that never ends; giving both is an error.
- `kinematics::K`: the [`AbstractKinematicAssumption`](@ref), either `SmallStrain()` or
  `FiniteStrain(motion = :u)`.
- `reduction::R`: the [`AbstractDimensionalReduction`](@ref) by which the mesh sits in
  three-dimensional space: `NoReduction()` (the default, for a three-dimensional grid),
  `PlaneStrain()`, `Axisymmetric()` or `UniaxialStrain()`. Every quantity a field operator
  produces is lifted into three dimensions accordingly, so that laws are written in three
  dimensions alone. A grid of fewer dimensions than three must be given a reduction; that
  is checked when the problem meets the grid.
- `sign_convention::C`: the [`AbstractSignConvention`](@ref), `TensionPositive()` (the
  default) or `CompressionPositive()`, which says along which normal the normal quantities
  the user gives and reads are measured, and so whether stresses are positive in tension
  or in compression. It applies to the whole analysis, every phase included.
- `time_integration::TI`: a named tuple mapping field names to their
  [`AbstractTimeIntegrator`](@ref)s, such as
  `(u = Newmark(beta = 1/4, gamma = 1/2), T = BackwardEuler())`. A field left out has no
  integrator, and a [`Rate`](@ref) of it is a verification error rather than a silent
  zero; a steady solve of a problem with rates gives its fields `QuasiStatic()`
  explicitly.
- `linear::Union{Bool,Nothing}`: a user claim that the problem is (or is not) linear, or
  `nothing` to let the structure decide. A claim of `true` is checked by the formulation
  verification; a claim of `false` is always honoured, and selects Newton's method even for
  an affine formulation.
- `strict_boundaries::Bool`: whether every non-standard trace (such as the normal
  gradient of a second-gradient field) must be dealt with explicitly on every boundary,
  and whether a negative [`Robin`](@ref) coefficient (one that pushes its trace away from
  its reference) is reported.
- `template::T`: the [`AbstractFormulationTemplate`](@ref) that translates boundary
  conditions onto the discretised fields.
"""
struct Problem{
    Fs<:Tuple,
    Es<:Tuple,
    S<:Schedule,
    K<:AbstractKinematicAssumption,
    R<:AbstractDimensionalReduction,
    C<:AbstractSignConvention,
    T<:AbstractFormulationTemplate,
    TI<:NamedTuple,
}
    fields::Fs
    equations::Es
    schedule::S
    kinematics::K
    reduction::R
    sign_convention::C
    linear::Union{Bool,Nothing}
    strict_boundaries::Bool
    template::T
    time_integration::TI
end


function Problem(;
    fields::Tuple,
    equations::Tuple=(),
    boundary_conditions::Union{Tuple,Nothing}=nothing,
    schedule::Union{Schedule,Nothing}=nothing,
    kinematics::Union{AbstractKinematicAssumption,Nothing}=nothing,
    reduction::AbstractDimensionalReduction=NoReduction(),
    sign_convention::AbstractSignConvention=TensionPositive(),
    time_integration::NamedTuple=(;),
    linear::Union{Bool,Nothing}=nothing,
    strict_boundaries::Bool=false,
    template::AbstractFormulationTemplate=NoTemplate(),
)
    # The kinematic assumption is never guessed: it decides which pairings are valid.
    if kinematics === nothing
        throw(
            ArgumentError(
                "a Problem must declare its kinematic assumption, please choose from: " *
                    "kinematics = SmallStrain(), kinematics = FiniteStrain(motion = :u)",
            ),
        )
    end

    # Boundary conditions are given either as one fixed set or as a schedule of phases.
    if boundary_conditions !== nothing && schedule !== nothing
        throw(
            ArgumentError(
                "a Problem takes boundary_conditions or schedule, not both; put the " *
                    "conditions in the first phase of the schedule",
            ),
        )
    end
    resolved_schedule = if schedule !== nothing
        schedule
    else
        single_phase_schedule(something(boundary_conditions, ()))
    end

    # Every entry of the time integration must be an integrator; which fields they name is
    # checked by the formulation verification, with the other references to fields.
    for (name, integrator) in pairs(time_integration)
        if !(integrator isa AbstractTimeIntegrator)
            throw(
                ArgumentError(
                    "time_integration.$name must be a time integrator, got " *
                        "$(repr(integrator)), please choose from: QuasiStatic(), " *
                        "BackwardEuler(), Newmark(beta = …, gamma = …)",
                ),
            )
        end
    end

    problem = Problem(
        fields,
        equations,
        resolved_schedule,
        kinematics,
        reduction,
        sign_convention,
        linear,
        strict_boundaries,
        template,
        time_integration,
    )
    return problem
end


problem_fields(problem::Problem) = problem.fields
problem_equations(problem::Problem) = problem.equations
problem_schedule(problem::Problem) = problem.schedule
kinematic_assumption(problem::Problem) = problem.kinematics
dimensional_reduction(problem::Problem) = problem.reduction
sign_convention(problem::Problem) = problem.sign_convention
time_integration(problem::Problem) = problem.time_integration


"""
    field_integrator(problem, name)

XXXX Return the [`AbstractTimeIntegrator`](@ref) that `problem` assigns to the field called
`name`, or `nothing` when it assigns none.
"""
field_integrator(problem::Problem, name::Symbol) =
    get(problem.time_integration, name, nothing)


"""
    rate_integrator(problem, rate)

XXXX Return the [`AbstractTimeIntegrator`](@ref) that integrates `rate` in `problem`:
that of
the field it names, or the one shared by every declared field beneath it. Return `nothing`
when there is none, or no single one (the formulation verification reports why).
"""
function rate_integrator(problem::Problem, rate::Rate)
    fields = vertex_fields(rate.vertex, kinematic_assumption(problem))
    if rate.field !== nothing
        if !(rate.field in fields)
            return nothing
        end
        fields = [rate.field]
    end

    # Every declared field must have an integrator, and they must all agree.
    integrators = AbstractTimeIntegrator[]
    for name in fields
        if field_by_name(problem, name) === nothing
            continue
        end
        integrator = field_integrator(problem, name)
        if integrator === nothing
            return nothing
        end
        push_unique!(integrators, integrator)
    end
    if length(integrators) == 1
        return only(integrators)
    else
        return nothing
    end
end


"""
    field_names(problem)

XXXX Return the names of the fields of `problem`, in declaration order.
"""
field_names(problem::Problem) = Symbol[field_name(field) for field in problem.fields]


"""
    equation_names(problem)

XXXX Return the names of the equations of `problem`, in declaration order.
"""
equation_names(problem::Problem) =
    Symbol[equation_name(equation) for equation in problem.equations]


"""
    field_by_name(problem, name)

XXXX Return the field of `problem` called `name`, or `nothing`.
"""
field_by_name(problem::Problem, name::Symbol) = lookup_field(problem.fields, name)


"""
    restricted_fields(problem)

XXXX Return the fields of `problem` that are defined on part of the body alone (those
declared with `on`), in declaration order.
"""
restricted_fields(problem::Problem) =
    [field for field in problem.fields if field_domain(field) !== nothing]


# ---------------------------------------------------------------------------------------- #
# ---------------------------------------- Phases ---------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    problem_phases(problem)

XXXX Return the phases of the schedule of `problem`, in order.
"""
problem_phases(problem::Problem) = problem.schedule.phases


"""
    phase_index(problem, phase)

XXXX Return the position of the phase called `phase` in the schedule of `problem` (an
integer
is returned as it is when it is a position of the schedule), throwing an `ArgumentError`
that lists the phases otherwise.
"""
function phase_index(problem::Problem, index::Integer)
    phases = problem_phases(problem)
    if !(1 <= index <= length(phases))
        positions = String["$k ($(phase_name(phase)))" for (k, phase) in enumerate(phases)]
        valid = join(positions, ", ")
        throw(ArgumentError("the problem has no phase $index, please choose from: $valid"))
    end
    return Int(index)
end

function phase_index(problem::Problem, name::Symbol)
    names = Symbol[phase_name(phase) for phase in problem_phases(problem)]
    index = findfirst(==(name), names)
    if index === nothing
        valid = join(String[string(phase) for phase in names], ", ")
        throw(ArgumentError("the problem has no phase $name, please choose from: $valid"))
    end
    return index
end


"""
    phase_conditions(problem, phase = 1)

XXXX Return the boundary conditions that apply in `phase` (a name or a position) of
`problem`,
after inheritance, replacement and releases.
"""
phase_conditions(problem::Problem, phase=1) =
    resolved_phases(problem.schedule)[phase_index(problem, phase)]


"""
    all_conditions(problem)

XXXX Return every boundary condition that applies in some phase of `problem`, once each.
"""
function all_conditions(problem::Problem)
    conditions = AbstractBoundaryCondition[]
    for conditions_of_phase in resolved_phases(problem.schedule)
        for bc in conditions_of_phase
            push_unique!(conditions, bc)
        end
    end
    return conditions
end


"""
    written_conditions(problem)

XXXX Return every boundary condition as written in some phase of `problem` (before inherited
conditions are restricted), once each. These are the conditions checked one by one.
"""
function written_conditions(problem::Problem)
    conditions = AbstractBoundaryCondition[]
    for phase in problem_phases(problem)
        for entry in phase.conditions
            if entry isa AbstractBoundaryCondition
                push_unique!(conditions, entry)
            end
        end
    end
    return conditions
end


"""
    translated_condition(problem, bc)

XXXX Return `(field, trace, selection)`: what `bc` acts on in the discretised
formulation, after
the translation of the problem's template (see [`translate_condition`](@ref)).
"""
translated_condition(problem::Problem, bc) = translate_condition(
    problem.template,
    bc_field(bc),
    bc_trace(bc),
    bc_components(bc),
)


# ---------------------------------------------------------------------------------------- #
# ------------------------------------- Weak terms --------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    weak_form_terms(problem)

XXXX Return the weak terms written in the equations of `problem`, paired with the
equation they
belong to, as a vector of `(equation, term)` tuples.
"""
function weak_form_terms(problem::Problem)
    # We flatten the equations into one list, remembering which equation each term is in.
    pairs = Tuple{Equation,AbstractWeakTerm}[]
    for equation in problem.equations
        for term in equation_terms(equation)
            push!(pairs, (equation, term))
        end
    end
    return pairs
end


"""
    problem_terms(problem)
    problem_terms(problem, phase)

XXXX Return every weak term of `problem`, paired with the equation it belongs to: the terms
written in the equations, and the boundary terms that natural and Robin conditions become
(see [`condition_terms`](@ref)), in every phase or in the one phase `phase`.
"""
problem_terms(problem::Problem) =
    vcat(weak_form_terms(problem), condition_terms(problem, all_conditions(problem)))

problem_terms(problem::Problem, phase) = vcat(
    weak_form_terms(problem),
    condition_terms(problem, phase_conditions(problem, phase)),
)


"""
    problem_constitutive(problem)

XXXX Return the distinct [`ConstitutiveClosure`](@ref) bindings used anywhere in `problem`.
"""
function problem_constitutive(problem::Problem)
    bindings = ConstitutiveClosure[]
    for (_, term) in problem_terms(problem)
        # A binding may feed several terms, so each one is only reported once.
        for vertex in (term_test(term), term_flux(term))
            for binding in collect_constitutive(vertex)
                push_unique!(bindings, binding)
            end
        end
    end
    return bindings
end


"""
    has_lagged_state(problem)

XXXX Return `true` when some nonlocal average of `problem` reads lagged state (see
[`StateOf`](@ref)), so that its steps must also converge the averaged state between
iterations (see the `lag_tolerance` of [`NewtonStrategy`](@ref)).
"""
function has_lagged_state(problem::Problem)
    for average in nonlocal_averages(problem)
        if any(vertex -> vertex isa StateOf, collect_vertices(average.vertex))
            return true
        end
    end
    return false
end


"""
    nonlocal_averages(problem)

XXXX Return the distinct [`NonlocalAverage`](@ref) vertices used anywhere in `problem`
(inside
laws' inputs included). A problem without any can be assembled one cell at a time; one
with some needs the averaging pass described in `assembly/kernels.jl`.
"""
function nonlocal_averages(problem::Problem)
    averages = NonlocalAverage[]
    for (_, term) in problem_terms(problem)
        for side in (term_test(term), term_flux(term))
            for vertex in collect_vertices(side)
                if vertex isa NonlocalAverage
                    push_unique!(averages, vertex)
                end
            end
        end
    end
    return averages
end
