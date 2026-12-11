#=
YYYY
Kinematic maps.

Many formulations measure deformation by a quantity built from several fields at once:
the Cosserat strain ``ε = ∇u - \\mathcal{E} \\cdot ω`` from a displacement and a
micro-rotation, the micromorphic relative strain ``∇u - χ``, the difference ``ψ - ∇u``
between an auxiliary gradient field and the gradient it stands for, in a micromorphic
discretisation of a second-gradient continuum. A kinematic map
defines such a quantity once, as a stateless function of other vertices, so that it can
feed a law on the flux side and be varied on the test side.

As with constitutive laws, the relation is separated from its binding. A
`KinematicRelation` says what the quantity is: the function that computes it, the tags it
expects of its inputs, the tag of its result, and its linearity. A
`KinematicMap` binds a relation to the vertices that supply its inputs, and is the vertex
that appears in weak terms. The relation can then be written once (a library's Cosserat
strain, say) and bound in any formulation, and every binding is checked against the tags the
relation expects, as a constitutive binding is.

The rate of a linear relation is the same relation of the rates of its inputs: the Cosserat
strain rate is ``\\dot{ε} = ∇v - \\mathcal{E} \\cdot \\dot{ω}``. So a linear relation may
also be bound to the rates of its inputs, all of the same order, and the map then carries
the rate of the relation's quantity, as the small strain of a velocity field carries the
strain rate. A relation that is affine but not linear (a thermal strain ``ε - α (T - T_0)``)
has a rate that is not of this form, and may be bound only to its inputs.

Varying a kinematic map takes its *partial* variation with respect to the test field of
the equation it appears in (see [`Variation`](@ref)): in the equation tested by ``u``,
``δ_u ε = ∇δu``; in the equation tested by ``ω``, ``δ_ω ε = -\\mathcal{E} \\cdot δω``. So
the virtual work ``∫ σ : δε`` is written with one vertex in both equations.

A kinematic map, unlike a constitutive law, has no internal state and no history, which
is what allows it on the test side. Its inputs must be built from field operators,
kinematic vertices, transforms and other kinematic maps; the formulation verification
reports a constitutive output beneath it.
=#


# ---------------------------------------------------------------------------------------- #
# ---------------------------------------- Relations ------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    KinematicRelation(
        map;
        inputs,
        quantity,
        linearity = :nonlinear,
        name = default_map_name(map),
    )

XXXX The kinematic quantity `map(values)`, tagged `quantity`, where `values` is a named
tuple holding the value of each input. The relation declares the tag it expects of each
input in `inputs`, in the same way as the input slots of a constitutive law: a tag, which
the bound vertex must carry exactly, or an abstract tag type, which accepts every tag of
that type (see [`tag_matches`](@ref)). It is bound to vertices by [`KinematicMap`](@ref).

The relation declares how `map` depends on its inputs, from the weakest claim to the
strongest, as its `linearity`:
- `:nonlinear`: no claim.
- `:affine`: `map` is affine in its inputs, with constant coefficients (a constant term is
  allowed, as in the thermal strain ``ε - α (T - T_0)``).
- `:linear`: `map` is linear in its inputs (affine with no constant term, as in the
  Cosserat strain ``∇u - \\mathcal{E} \\cdot ω``). A linear relation may also be bound to
  the rates of its inputs, giving the rate of `quantity`.

# Fields
- `map::F`: the function computing the quantity from the named tuple of input values.
- `inputs::I`: a named tuple of the tags (or abstract tag types) expected of each input.
- `quantity::Q`: the [`AbstractQuantity`](@ref) tag of the result.
- `linearity::Symbol`: one of `:nonlinear`, `:affine` or `:linear` (see above).
- `name::Symbol`: a name for the relation, used in messages.

# Examples
```julia
# The small-strain Cosserat strain, ε = ∇u - E ⋅ ω.
cosserat = KinematicRelation(
    cosserat_strain;
    inputs = (G = MaterialGradient(Displacement()), ω = MicroRotation()),
    quantity = CosseratStrainTensor(),
    linearity = :linear,
)
```
"""
struct KinematicRelation{F,I<:NamedTuple,Q<:AbstractQuantity}
    map::F
    inputs::I
    quantity::Q
    linearity::Symbol
    name::Symbol
end


# The linearities a relation may declare, from the weakest claim to the strongest.
const RELATION_LINEARITIES = (:nonlinear, :affine, :linear)


function KinematicRelation(
    map;
    inputs::NamedTuple,
    quantity::AbstractQuantity,
    linearity::Symbol=:nonlinear,
    name::Symbol=default_map_name(map),
)
    if !(linearity in RELATION_LINEARITIES)
        valid = join(repr.(RELATION_LINEARITIES), ", ")
        throw(
            ArgumentError(
                "kinematic relation $name has an unknown linearity $(repr(linearity)), " *
                "please choose from: $valid",
            ),
        )
    end
    relation = KinematicRelation(map, inputs, quantity, linearity, name)
    return relation
end


"""
    is_affine(relation::KinematicRelation)

XXXX Return `true` when `relation` is declared affine in its inputs (or linear, which is
affine).
"""
is_affine(relation::KinematicRelation) = relation.linearity !== :nonlinear


"""
    is_linear(relation)

XXXX Return `true` when `relation` is declared linear in its inputs, so that it may also be
bound to their rates.
"""
is_linear(relation::KinematicRelation) = relation.linearity === :linear


"""
    default_map_name(map)

XXXX Return the name of the function `map`, or `:kinematic_map` for a callable that has
none.
"""
default_map_name(map::Function) = Symbol(nameof(map))
default_map_name(map) = :kinematic_map


# ---------------------------------------------------------------------------------------- #
# ----------------------------------------- Maps ----------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    KinematicMap(relation, inputs)

XXXX The vertex carrying the kinematic quantity of `relation`, computed from the vertices
in `inputs`, one per input the relation declares. The vertex's tag is the relation's
`quantity` or, when a linear relation is bound to the rates of its inputs, the rate of the
same order of it (see [`binding_rate_order`](@ref)). The binding is checked by the
formulation verification (see [`kinematic_binding_issues`](@ref)).

# Fields
- `relation::R`: the [`KinematicRelation`](@ref).
- `inputs::I`: a named tuple of the vertices the quantity is computed from.

# Examples
```julia
ε = KinematicMap(cosserat, (G = ReferenceGradient(:u), ω = Value(:ω)))

# The Cosserat strain rate, in a formulation whose unknowns are v and ω̇ (here :ω_dot).
ε_dot = KinematicMap(cosserat, (G = ReferenceGradient(:v), ω = Value(:ω_dot)))
```
"""
struct KinematicMap{R<:KinematicRelation,I<:NamedTuple} <: AbstractVertex
    relation::R
    inputs::I
end


"""
    kinematic_relation(vertex)

XXXX Return the [`KinematicRelation`](@ref) that the kinematic map `vertex` binds.
"""
kinematic_relation(vertex::KinematicMap) = vertex.relation


"""
    map_name(vertex)

XXXX Return the name of the relation that the kinematic map `vertex` binds, for messages.
"""
map_name(vertex::KinematicMap) = kinematic_relation(vertex).name


function quantity(vertex::KinematicMap, fields::Tuple)
    # An input that refers to an undeclared field has no tag, and nor does the map.
    for input in values(vertex.inputs)
        if quantity(input, fields) === nothing
            return nothing
        end
    end

    # A binding that matches at no order is reported by the verification, and carries the
    # relation's own tag meanwhile.
    relation = kinematic_relation(vertex)
    order = binding_rate_order(vertex, fields)
    if order === nothing
        return relation.quantity
    end
    return rate_of(relation.quantity, order)
end


# The highest order of rate a linear relation is lifted to: the acceleration's.
const MAX_LIFTED_RATE_ORDER = 2


"""
    binding_rate_order(vertex, fields)

XXXX Return the order of the time derivative at which the inputs bound in the kinematic map
`vertex` match its relation: `0` when each carries the tag its input declares and, for a
linear relation only, ``k`` when each carries the rate of order ``k`` of that tag (the
rate of ``∇_0 u`` being ``∇_0 v``, see [`rate_of`](@ref)). Return `nothing` when no order
matches, including when an input is unbound or the binding names an input the relation does
not have.
"""
function binding_rate_order(vertex::KinematicMap, fields::Tuple)
    relation = kinematic_relation(vertex)
    highest = is_linear(relation) ? MAX_LIFTED_RATE_ORDER : 0
    for order in 0:highest
        if is_bound_at_order(relation, vertex.inputs, fields, order)
            return order
        end
    end
    return nothing
end


"""
    is_bound_at_order(relation, inputs, fields, order)

XXXX Return `true` when the vertices in `inputs` are bound to exactly the inputs of
`relation`, and each carries the rate of order `order` of the tag its input declares.
"""
function is_bound_at_order(
    relation::KinematicRelation,
    inputs::NamedTuple,
    fields::Tuple,
    order::Integer,
)
    if !issetequal(keys(relation.inputs), keys(inputs))
        return false
    end
    for slot in keys(relation.inputs)
        supplied = quantity(inputs[slot], fields)
        expected = rate_of(relation.inputs[slot], order)
        if supplied === nothing || !tag_matches(expected, supplied)
            return false
        end
    end
    return true
end


function vertex_fields(vertex::KinematicMap, assumption::AbstractKinematicAssumption)
    # The map depends on every field that any of its inputs depends on.
    fields = Symbol[]
    for input in values(vertex.inputs)
        for field in vertex_fields(input, assumption)
            push_unique!(fields, field)
        end
    end
    return fields
end


# An affine relation of affine inputs is affine; anything else is not.
is_affine(vertex::KinematicMap, assumption::AbstractKinematicAssumption) =
    is_affine(kinematic_relation(vertex)) &&
    all(input -> is_affine(input, assumption), values(vertex.inputs))

subvertices(vertex::KinematicMap) = Tuple(values(vertex.inputs))


"""
    kinematic_binding_issues(vertex, fields)

XXXX Return a vector of messages describing every way in which the inputs bound in the
kinematic map `vertex` fail to match the tags its relation declares: an input left unbound,
an input of the wrong tag, or an input the relation does not have. A binding to the rates of
the inputs of a linear relation, all of one order, matches (see
[`binding_rate_order`](@ref)).
"""
function kinematic_binding_issues(vertex::KinematicMap, fields::Tuple)
    relation = kinematic_relation(vertex)
    if binding_rate_order(vertex, fields) !== nothing
        return String[]
    end

    # The mismatches are those a constitutive binding would show, against the tags the
    # relation declares.
    owner = "kinematic relation $(relation.name)"
    issues = slot_issues(owner, relation.inputs, vertex.inputs, fields)
    if isempty(issues)
        return issues
    end

    # A binding to rates of the inputs is reported with what would admit it: a linear
    # relation needs every input at the same order, and any other needs declaring linear
    # (if it is).
    if is_linear(relation) && any_rate_bound(relation, vertex.inputs, fields)
        push!(
            issues,
            "$owner is linear, so it may be bound to the rates of its inputs, but then " *
                "every input must be a rate of the same order",
        )
    elseif !is_linear(relation) && any(
        order -> is_bound_at_order(relation, vertex.inputs, fields, order),
        1:MAX_LIFTED_RATE_ORDER,
    )
        push!(
            issues,
            "$owner is bound to the rates of its inputs, which give the rate of " *
                "$(relation.quantity) only if the relation is linear; please declare " *
                "linearity = :linear if it is, or bind it to its inputs",
        )
    end
    return issues
end


"""
    any_rate_bound(relation, inputs, fields)

XXXX Return `true` when some vertex in `inputs` carries a rate (of positive order) of the
tag that its input of `relation` declares.
"""
function any_rate_bound(relation::KinematicRelation, inputs::NamedTuple, fields::Tuple)
    for slot in keys(relation.inputs)
        if !haskey(inputs, slot)
            continue
        end
        supplied = quantity(inputs[slot], fields)
        for order in 1:MAX_LIFTED_RATE_ORDER
            expected = rate_of(relation.inputs[slot], order)
            if supplied !== nothing && tag_matches(expected, supplied)
                return true
            end
        end
    end
    return false
end
