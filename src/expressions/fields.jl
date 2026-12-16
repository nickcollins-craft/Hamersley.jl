#=
YYYY
Fields.

A field is an unknown of the problem, interpolated by finite elements. It declares its
shape, its interpolation (a Ferrite family and an order, resolved against the mesh's
reference shapes later), and the physical quantity it represents. That last declaration is
required, so that every binding of a field to a law is checked against what the law
expects. It is also what makes mixed formulations ordinary: an interpolated pressure or
stress field carries the same quantity tag as a constitutive output, and the formulation
verification treats the two alike.

Fields do not carry a configuration. Under the total Lagrangian approach every field is
parametrised over the reference configuration; configurations belong to quantities and
measures.
=#


# ---------------------------------------------------------------------------------------- #
# ------------------------------------ Interpolations ------------------------------------ #
# ---------------------------------------------------------------------------------------- #

"""
    FamilySpec(family, order)

XXXX A finite element family and polynomial order, not yet tied to a reference shape.

The family is a Ferrite interpolation family such as `Ferrite.Lagrange`, stored as a type
parameter so that support for it can be decided by dispatch. It is resolved to a concrete
Ferrite interpolation (for example `Lagrange{RefTriangle, 2}()`) once the mesh is known;
see `discretisation/interpolations.jl`.

# Fields
- `order::Int`: the polynomial order of the interpolation.
"""
struct FamilySpec{F}
    order::Int
end


function FamilySpec(family::Type{<:Ferrite.Interpolation}, order::Integer)
    # We guard against meaningless orders here rather than at resolution time.
    if order < 0
        throw(ArgumentError("interpolation order must be non-negative, got $order"))
    end
    spec = FamilySpec{family}(Int(order))
    return spec
end


"""
    interpolation_family(spec)

XXXX Return the Ferrite family (for example `Ferrite.Lagrange`) of `spec`.
"""
interpolation_family(::FamilySpec{F}) where {F} = F


"""
    interpolation_order(spec)

XXXX Return the polynomial order of `spec`.
"""
interpolation_order(spec::FamilySpec) = spec.order


# ---------------------------------------------------------------------------------------- #
# ---------------------------------------- Fields ---------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    Field(name, shape, family, order; represents, element_local = false, axes = nothing,
          on = nothing)

XXXX An unknown field of the problem, defined on every cell of the body or, with `on`, on
the cells of one cell set alone.

# Fields
- `name::Symbol`: the symbol of the field (for example `:u` or `:T`).
- `shape::S`: its [`AbstractFieldShape`](@ref).
- `interpolation::I`: its [`FamilySpec`](@ref).
- `represents::Q`: the quantity tag the field's value carries (for example
  `Displacement()`, `Pressure()` or `CauchyStress()`). It is required. A field whose
  meaning the library does not name carries a tag the user defines (a subtype of
  [`AbstractFieldValue`](@ref) of the field's shape), or, explicitly, the generic
  [`FieldValue`](@ref) of its shape. A field-value tag must be of the field's shape.
- `element_local::Bool`: whether the field's degrees of freedom belong to single
  elements, so that they can be statically condensed. Condensation is not yet
  implemented, and the formulation verification reports such fields.
- `axes::A`: for a vector field, the physical axes its components lie along, in order
  (a strictly increasing tuple of axes between 1 and 3), or `nothing` for the axes along
  which the mesh's coordinates lie (see [`mesh_axes`](@ref) and [`field_axes`](@ref)).
  Its value is lifted into three dimensions with zeros on the other axes. A field's
  components are numbered in this order wherever a boundary condition selects some of
  them.
- `domain::Union{Symbol,Nothing}`: the cell set on which the field is defined (its
  _domain_), given as `on`, or `nothing` for a field defined on every cell. A field is
  continuous within its domain, so the nodes on the edge of the domain carry its degrees
  of freedom. The motion of a finite-strain problem cannot be restricted, since the
  configurations it defines must exist on every cell (the formulation verification reports
  it).

# Examples
```julia
u = Field(:u, VectorField(), Lagrange, 2; represents = Displacement())
T = Field(:T, ScalarField(), Lagrange, 1; represents = Temperature())

# In plane strain: a displacement that also moves out of the plane, and the micro-rotation
# of a Cosserat continuum, which turns about the out-of-plane axis alone.
u = Field(:u, VectorField(), Lagrange, 2; represents = Displacement(), axes = (1, 2, 3))
ω = Field(:ω, VectorField(), Lagrange, 1; represents = MicroRotation(), axes = (3,))

# The pore pressure of a porous body with impermeable inclusions, defined only on the
# cells of the cell set `porous`.
p = Field(:p, ScalarField(), Lagrange, 1; represents = Pressure(), on = :porous)
```
"""
struct Field{
    S<:AbstractFieldShape,
    I<:FamilySpec,
    Q<:AbstractQuantity,
    A<:Union{Nothing,Tuple},
}
    name::Symbol
    shape::S
    interpolation::I
    represents::Q
    element_local::Bool
    axes::A
    domain::Union{Symbol,Nothing}
end


function Field(
    name::Symbol,
    shape::AbstractFieldShape,
    family::Type{<:Ferrite.Interpolation},
    order::Integer;
    represents::Union{AbstractQuantity,Nothing}=nothing,
    element_local::Bool=false,
    axes::Union{Tuple,Nothing}=nothing,
    on::Union{Symbol,Nothing}=nothing,
)
    # Every field says what it represents, so that every binding of it to a law can be
    # checked. (The keyword defaults to `nothing` only so that we can say how to fix its
    # absence, which Julia's own message for a missing keyword would not.)
    tag = checked_represents(name, shape, represents)

    # Only the components of a vector field lie along axes; a scalar has none, and the
    # interpolation of tensor fields is not yet implemented.
    if axes !== nothing
        if !(shape isa VectorField)
            throw(
                ArgumentError(
                    "only a VectorField lies along axes, but field $name is a " *
                        "$(nameof(typeof(shape)))",
                ),
            )
        end
        check_axes(axes)
        axes = Tuple(Int(axis) for axis in axes)
    end
    spec = FamilySpec(family, order)
    field = Field(name, shape, spec, tag, element_local, axes, on)
    return field
end


"""
    checked_represents(name, shape, represents)

XXXX Return `represents`, the quantity tag declared by a field `name` of shape `shape`,
once it is known to be one the field may carry. It must be given, and a field-value tag
must be of the field's shape (a `Temperature()` field is a scalar). Other tags, such as the
stress carried by an interpolated stress field, are not tied to a field shape here and are
accepted as given. Otherwise an `ArgumentError` is thrown.
"""
function checked_represents(
    name::Symbol,
    shape::AbstractFieldShape,
    represents::Union{AbstractQuantity,Nothing},
)
    # A missing tag is the likeliest mistake, so we suggest the tags of the field's shape.
    if represents === nothing
        throw(
            ArgumentError(
                "field $name must declare the quantity it represents, please give " *
                    "represents = …, for example " *
                    "$(represents_examples(shape)), or a tag of your own (a subtype of " *
                    "AbstractFieldValue{$(nameof(typeof(shape)))})",
            ),
        )
    end

    # A field-value tag carries its shape, which must be the field's own.
    is_field_value = represents isa AbstractFieldValue
    if is_field_value && !(represents isa AbstractFieldValue{typeof(shape)})
        throw(
            ArgumentError(
                "field $name is a $(nameof(typeof(shape))), but represents $represents, " *
                    "which is the value of a field of another shape",
            ),
        )
    end

    # We return the tag itself, which past the first check is known not to be `nothing`
    # (so that the field built from it has a concrete tag type).
    return represents
end


"""
    represents_examples(shape)

XXXX Return a string listing the library's field-value tags of `shape`, for the message
that asks a field to declare what it represents.
"""
represents_examples(::ScalarField) =
    "Temperature(), Pressure() or FieldValue(ScalarField())"
represents_examples(::VectorField) =
    "Displacement(), Velocity(), MicroRotation() or FieldValue(VectorField())"
represents_examples(shape::AbstractFieldShape) =
    "FieldValue($(nameof(typeof(shape)))())"


field_name(field::Field) = field.name
field_shape(field::Field) = field.shape
field_interpolation(field::Field) = field.interpolation


"""
    field_domain(field)

XXXX Return the cell set on which `field` is defined (its domain), or `nothing` for a
field defined on every cell.
"""
field_domain(field::Field) = field.domain


"""
    field_axes(field, reduction)

XXXX Return the physical axes that the components of `field` lie along under
`reduction`: those
it declares, or else, for a vector field, the axes of the mesh's coordinates
([`mesh_axes`](@ref)). A scalar field lies along no axis, and has the empty tuple.
"""
field_axes(field::Field, reduction::AbstractDimensionalReduction) =
    field_axes(field.shape, field.axes, reduction)

field_axes(::VectorField, axes::Tuple, ::AbstractDimensionalReduction) = axes
field_axes(::VectorField, ::Nothing, reduction::AbstractDimensionalReduction) =
    mesh_axes(reduction)
field_axes(::AbstractFieldShape, ::Nothing, ::AbstractDimensionalReduction) = ()


"""
    component_count(field, reduction)

XXXX Return the number of components of `field` under `reduction`: one for a scalar, and
one per
axis that a vector field lies along.
"""
function component_count(field::Field, reduction::AbstractDimensionalReduction)
    if field.shape isa ScalarField
        return 1
    end
    count = length(field_axes(field, reduction))
    return count
end


"""
    field_value_quantity(field)

XXXX Return the quantity tag carried by the point value of `field`: the tag it declares it
represents.
"""
field_value_quantity(field::Field) = field.represents


"""
    lookup_field(fields, name)

XXXX Return the field called `name` in the tuple `fields`, or `nothing` if there is none.
"""
function lookup_field(fields::Tuple, name::Symbol)
    # Problems have a handful of fields, so a linear search is the clearest choice.
    for field in fields
        if field_name(field) === name
            return field
        end
    end
    return nothing
end
