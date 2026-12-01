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

Varying a kinematic map takes its *partial* variation with respect to the test field of
the equation it appears in (see [`Variation`](@ref)): in the equation tested by ``u``,
``δ_u ε = ∇δu``; in the equation tested by ``ω``, ``δ_ω ε = -\\mathcal{E} \\cdot δω``. So
the virtual work ``∫ σ : δε`` is written with one vertex in both equations.

A kinematic map, unlike a constitutive law, has no internal state and no history, which
is what allows it on the test side. Its inputs must be built from field operators,
kinematic vertices, transforms and other kinematic maps; the formulation verification
reports a constitutive output beneath it.
=#


"""
    KinematicMap(map; inputs, quantity, affine = false, name = default_map_name(map))

XXXX The kinematic quantity `map(values)`, where `values` is a named tuple holding the
value of
each vertex of `inputs`, tagged `quantity`.

# Fields
- `map::F`: the function computing the quantity from the named tuple of input values.
- `inputs::I`: a named tuple of the vertices the quantity is computed from.
- `quantity::Q`: the [`AbstractQuantity`](@ref) tag of the result.
- `affine::Bool`: whether `map` is affine in its inputs (with constant coefficients).
- `name::Symbol`: a name for the map, used in messages.

# Examples
```julia
# The small-strain Cosserat strain, ε = ∇u - E ⋅ ω.
ε = KinematicMap(
    cosserat_strain;
    inputs = (G = ReferenceGradient(:u), ω = Value(:ω)),
    quantity = CosseratStrainTensor(),
    affine = true,
)
```
"""
struct KinematicMap{F,I<:NamedTuple,Q<:AbstractQuantity} <: AbstractVertex
    map::F
    inputs::I
    quantity::Q
    affine::Bool
    name::Symbol
end


function KinematicMap(
    map;
    inputs::NamedTuple,
    quantity::AbstractQuantity,
    affine::Bool=false,
    name::Symbol=default_map_name(map),
)
    kinematic_map = KinematicMap(map, inputs, quantity, affine, name)
    return kinematic_map
end


function quantity(vertex::KinematicMap, fields::Tuple)
    # An input that refers to an undeclared field has no tag, and nor does the map.
    for input in values(vertex.inputs)
        if quantity(input, fields) === nothing
            return nothing
        end
    end
    return vertex.quantity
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


"""
    default_map_name(map)

XXXX Return the name of the function `map`, or `:kinematic_map` for a callable that has
none.
"""
default_map_name(map::Function) = Symbol(nameof(map))
default_map_name(map) = :kinematic_map


# An affine map of affine inputs is affine; anything else is not.
is_affine(vertex::KinematicMap, assumption::AbstractKinematicAssumption) =
    vertex.affine && all(input -> is_affine(input, assumption), values(vertex.inputs))

subvertices(vertex::KinematicMap) = Tuple(values(vertex.inputs))
