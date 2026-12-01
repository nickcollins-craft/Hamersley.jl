#=
YYYY
Formulation templates.

Some formulations are discretised differently from how users think about them. A
second-gradient continuum is posed in terms of ``u``, ``∂_{n_0} u`` and the double force,
but with ``C^0`` elements it is discretised as a micromorphic formulation with an
auxiliary gradient field ``ψ ≈ ∇u``, coupled to ``∇u`` energetically or by a multiplier.
The translation between the two belongs to the formulation, not to each user, so a
template declares it once through `translate_trace` (or, when the translation also changes
which components are meant, `translate_condition`).
=#


"""
    AbstractFormulationTemplate

Supertype of formulation templates. A template that discretises a continuum theory
through auxiliary fields overrides [`translate_trace`](@ref).
"""
abstract type AbstractFormulationTemplate end


"""
    NoTemplate()

XXXX The default: boundary conditions are written directly on the discretised fields.
"""
struct NoTemplate <: AbstractFormulationTemplate end


"""
    translate_trace(template, field, trace)

XXXX Map a boundary condition written in terms of the continuum theory (on `field`, trace
`trace`) onto the discretised formulation. Returns a tuple `(field, trace)`; the default
is the identity.
"""
translate_trace(::AbstractFormulationTemplate, field::Symbol, trace::AbstractTrace) =
    (field, trace)


"""
    translate_condition(template, field, trace, selection)

XXXX Map a boundary condition on the components `selection` of `trace` of `field`,
written in
terms of the continuum theory, onto the discretised formulation, returning a tuple
`(field, trace, selection)`. The default translates the field and trace with
[`translate_trace`](@ref) and keeps the selection.

A template overrides this method when the translation changes which part of the trace is
meant. The normal gradient of a second-gradient continuum, ``∂_{n_0} u``, is carried by an
auxiliary gradient field ``ψ ≈ ∇u`` as ``ψ \\, n_0``: its translation is the value of ``ψ``
contracted with the normal, `(:ψ, ValueTrace(), Normal(selection))`, not the whole value of
``ψ``, which would also prescribe the tangential gradient that the value of ``u`` already
fixes.
"""
function translate_condition(
    template::AbstractFormulationTemplate,
    field::Symbol,
    trace::AbstractTrace,
    selection::AbstractComponentSelection,
)
    translated_field, translated_trace = translate_trace(template, field, trace)
    return (translated_field, translated_trace, selection)
end
