#=
YYYY
Equations.

An equation is the set of weak terms tested by one field. A multiphysics problem has one
equation per test field: balance of momentum tested by ``δu``, balance of energy tested by
``δT``, and so on.
=#


"""
    Equation(name, test_field, terms...)

XXXX A weak equation: the sum of `terms`, tested by the field `test_field`, set to zero.

# Fields
- `name::Symbol`: a name for the equation (for example `:momentum`).
- `test_field::Symbol`: the field whose test function the terms are varied in.
- `terms::Terms`: a tuple of [`AbstractWeakTerm`](@ref)s.
"""
struct Equation{Terms<:Tuple}
    name::Symbol
    test_field::Symbol
    terms::Terms
end


function Equation(name::Symbol, test_field::Symbol, terms::AbstractWeakTerm...)
    equation = Equation(name, test_field, terms)
    return equation
end


equation_name(equation::Equation) = equation.name
test_field(equation::Equation) = equation.test_field
equation_terms(equation::Equation) = equation.terms


"""
    split_by_test_field(terms...; names)

XXXX Return the equations of a weak form written once, as a virtual work: each term is added to
the equation of every field its test side depends on, where it stands for the partial
variation with respect to that field. A Cosserat continuum, for example, is

```julia
split_by_test_field(
    Term(Variation(ε), output(law, :σ), ReferenceVolume()),
    Term(Variation(κ), output(law, :m), ReferenceVolume());
    names = (u = :momentum, ω = :moment),
)
```

which gives the momentum equation ``∫ σ : δ_u ε`` and the moment equation
``∫ σ : δ_ω ε + m : δκ``. Writing each shared term once keeps the coupled blocks of the
tangent consistent: both come from the same pairing.

`names` maps each test field to the name of its equation, and fixes the order of the
equations. A field that a test side depends on but `names` leaves out is an error, as is
a name for a field that no test side depends on.
"""
function split_by_test_field(terms::AbstractWeakTerm...; names::NamedTuple)
    # We collect the terms of each named field, in the order they are given.
    terms_of = Dict{Symbol,Vector{AbstractWeakTerm}}(field => AbstractWeakTerm[]
        for field in keys(names))
    for term in terms
        for field in varied_fields(term_test(term).vertex)
            if !haskey(terms_of, field)
                valid = join(String[string(name) for name in keys(names)], ", ")
                throw(
                    ArgumentError(
                        "a term is varied with respect to $field, which has no equation " *
                            "name, please choose from: $valid, or add $field to names",
                    ),
                )
            end
            push!(terms_of[field], term)
        end
    end

    # Every named field must be tested by something.
    for field in keys(names)
        if isempty(terms_of[field])
            throw(ArgumentError("no term is varied with respect to $field"))
        end
    end

    # The equations come in the order of the names.
    equations = Tuple(
        Equation(names[field], field, terms_of[field]...) for field in keys(names)
    )
    return equations
end
