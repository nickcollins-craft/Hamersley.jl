#=
YYYY
Boundary conditions.

Conditions are classified by how they enter the weak form, not by the form of the PDE
condition. An *essential* condition constrains the trial space (and the test functions
vanish, or are tied, where it acts): a prescribed trace, and later a periodic pair or a
rigid tie. A *natural* condition is a boundary integral that integration by parts leaves:
it prescribes the boundary quantity that does work against a trace. The names Dirichlet,
Neumann and Robin describe the form of a value, not a category: a Robin condition is a
natural condition whose value is affine in its own trace (see [`Robin`](@ref)). Which
traces exist for a field is not declared: it is derived from the weak form (see
`trace_derivation.jl`). A natural condition infers its trace from the quantity it
prescribes, so users only write what they are prescribing.

Every condition is built from the same parts: *what* is prescribed (the condition's type,
and its trace or quantity), *where* (a region and a selection of components, see
`core/regions.jl`) and *how much* (a value prescription, see `core/prescriptions.jl`).
*When* a condition applies is decided by the problem's schedule (see `schedules.jl`).

Whether an essential condition can be imposed strongly (by constraining degrees of
freedom) depends on whether the field's interpolation can represent the trace, which
follows from Ferrite's conformity of the interpolation. Otherwise it must be imposed
weakly (by Nitsche's method), which is not yet implemented.
=#


"""
    AbstractBoundaryCondition

Supertype of boundary conditions.
"""
abstract type AbstractBoundaryCondition end


"""
    AbstractEssentialCondition

Supertype of the conditions that constrain the trial space: a prescribed trace
([`EssentialBC`](@ref)), and later periodic pairs and rigid ties. An essential condition
excludes every other claim on the components it constrains.
"""
abstract type AbstractEssentialCondition <: AbstractBoundaryCondition end


"""
    AbstractNaturalCondition

Supertype of the conditions that enter the weak form as boundary integrals
([`NaturalBC`](@ref)). At most one natural condition acts on each component of a trace.
"""
abstract type AbstractNaturalCondition <: AbstractBoundaryCondition end


# ---------------------------------------------------------------------------------------- #
# --------------------------------- The kinds of condition ------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    EssentialBC(field; on, value, trace = ValueTrace(), components = nothing)

XXXX Prescribe the trace `trace` of `field` on the region `on`.

# Fields
- `field::Symbol`: the field constrained.
- `trace::T`: the [`AbstractTrace`](@ref) prescribed.
- `region::R`: the [`AbstractRegion`](@ref); a `Symbol` names a [`FacetSet`](@ref).
- `components::C`: the selected components of the trace (see
  [`component_selection`](@ref)).
- `value_components::V`: the components the value is written for: those selected when the
  condition was written, which a later phase may narrow `components` to some of (see
  [`with_components`](@ref)) while the value keeps its layout.
- `value::P`: the prescribed value, an [`AbstractPrescription`](@ref); numbers, tuples
  and functions are converted (see [`prescription`](@ref)).
"""
struct EssentialBC{
    T<:AbstractTrace,
    R<:AbstractRegion,
    C<:AbstractComponentSelection,
    V<:AbstractComponentSelection,
    P<:AbstractPrescription,
} <: AbstractEssentialCondition
    field::Symbol
    trace::T
    region::R
    components::C
    value_components::V
    value::P
end


function EssentialBC(
    field::Symbol;
    on::Union{Symbol,AbstractRegion},
    value,
    trace::AbstractTrace=ValueTrace(),
    components=nothing,
)
    # As written, the value is laid out over the selected components.
    selection = component_selection(components)
    bc = EssentialBC(field, trace, as_region(on), selection, selection, prescription(value))
    return bc
end


"""
    NaturalBC(field; on, quantity, value, components = nothing,
              trace = conjugate_trace(quantity), quadrature = AutomaticQuadrature())

XXXX Prescribe the boundary quantity `quantity` on the region `on`, doing work against a
trace of `field`. The trace is inferred from the quantity (a traction works against the
value, a double force against the normal derivative), and may be given explicitly only to
document intent. The value is measured per unit of the quantity's configuration: a
`ReferenceTraction` per unit reference area, a `SpatialTraction` or `SpatialPressure` per
unit current area (a follower load). A [`Robin`](@ref) value makes the quantity affine in
the trace it works against (a convective face, an elastic support).

Normal quantities follow the problem's sign convention (see
[`AbstractSignConvention`](@ref)): a normal flux, and a traction on `components =
Normal()` (a scalar along the reference normal), are positive outwards under
`TensionPositive()` and inwards under `CompressionPositive()`. A traction on the axes means
the same under both, and a pressure is compressive positive under both. A shear traction is
a scalar on `components = Tangential(direction = d)`, along the projection of ``d`` onto
the face, the same under both conventions; on a two-dimensional mesh `Tangential()` loads
along the in-plane tangent, the user's normal turned a quarter turn, which reverses with
the convention. Components in a frame (`FrameComponents`) follow the right-hand rule about
the user's normal.

# Fields
- `field::Symbol`: the field whose test function the load does work against.
- `trace::T`: the [`AbstractTrace`](@ref) the quantity is conjugate to.
- `region::R`: the [`AbstractRegion`](@ref); a `Symbol` names a [`FacetSet`](@ref).
- `components::C`: the selected components of the quantity.
- `value_components::V`: the components the value is written for: those selected when the
  condition was written, which a later phase may narrow `components` to some of (see
  [`with_components`](@ref)) while the value keeps its layout.
- `quantity::Q`: the [`AbstractBoundaryQuantity`](@ref) prescribed.
- `value::P`: the prescribed value, an [`AbstractPrescription`](@ref).
- `quadrature::A`: how the boundary term of the condition is integrated, an
  [`AbstractQuadratureChoice`](@ref) (or an integer degree), as for a [`Term`](@ref).
"""
struct NaturalBC{
    T<:AbstractTrace,
    R<:AbstractRegion,
    C<:AbstractComponentSelection,
    V<:AbstractComponentSelection,
    Q<:AbstractBoundaryQuantity,
    P<:AbstractPrescription,
    A<:AbstractQuadratureChoice,
} <: AbstractNaturalCondition
    field::Symbol
    trace::T
    region::R
    components::C
    value_components::V
    quantity::Q
    value::P
    quadrature::A
end


function NaturalBC(
    field::Symbol;
    on::Union{Symbol,AbstractRegion},
    quantity::AbstractBoundaryQuantity,
    value,
    components=nothing,
    trace::AbstractTrace=conjugate_trace(quantity),
    quadrature=AutomaticQuadrature(),
)
    # As written, the value is laid out over the selected components.
    selection = component_selection(components)
    bc = NaturalBC(
        field,
        trace,
        as_region(on),
        selection,
        selection,
        quantity,
        prescription(value),
        quadrature_choice(quadrature),
    )
    return bc
end


bc_field(bc::AbstractBoundaryCondition) = bc.field
bc_region(bc::AbstractBoundaryCondition) = bc.region
bc_components(bc::AbstractBoundaryCondition) = bc.components
bc_value_components(bc::AbstractBoundaryCondition) = bc.value_components
bc_trace(bc::AbstractBoundaryCondition) = bc.trace
bc_quantity(bc::NaturalBC) = bc.quantity
bc_value(bc::AbstractBoundaryCondition) = bc.value


"""
    condition_regions(bc)

XXXX Return the regions that `bc` acts on, as a tuple. Most conditions act on one region; a
periodic pair will act on two (its mirror and image), and so claims both, and is replaced
or released on either.
"""
condition_regions(bc) = (bc_region(bc),)


"""
    regions_label(bc)

XXXX Return a description of the regions of `bc`, for messages.
"""
function regions_label(bc)
    labels = String[region_label(region) for region in condition_regions(bc)]
    return join(labels, " and ")
end


"""
    condition_label(bc)

XXXX Return a short name for the kind of `bc`, for messages.
"""
condition_label(::EssentialBC) = "an essential condition"
condition_label(::NaturalBC) = "a natural condition"


"""
    with_components(bc, components)

XXXX Return a copy of `bc` acting on the component selection `components` instead. This
is how
a condition inherited from an earlier phase is restricted when a later phase replaces
some of its components. The value is not changed: it keeps the layout it was written with
(`bc.value_components`), and only the components in `components` are applied.
"""
with_components(bc::EssentialBC, components::AbstractComponentSelection) = EssentialBC(
    bc.field,
    bc.trace,
    bc.region,
    components,
    bc.value_components,
    bc.value,
)
with_components(bc::NaturalBC, components::AbstractComponentSelection) = NaturalBC(
    bc.field,
    bc.trace,
    bc.region,
    components,
    bc.value_components,
    bc.quantity,
    bc.value,
    bc.quadrature,
)


# ---------------------------------------------------------------------------------------- #
# --------------------------------- Regions and their traces ----------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    carries_trace(region, trace)

XXXX Return `true` when `trace` is one that integration by parts produces on `region`: the
facet traces on facets, and the edge values of second-gradient continua on edges.
Conditions on other regions (a pinned vertex, say) are discrete rather than variational,
and do not enter the status of any trace.
"""
carries_trace(::AbstractRegion, ::AbstractTrace) = false
carries_trace(::FacetSet, ::AbstractTrace) = true
carries_trace(::FacetSet, ::EdgeValueTrace) = false
carries_trace(::EdgeSet, ::EdgeValueTrace) = true


"""
    is_discrete_condition(bc)

XXXX Return `true` when `bc` prescribes a value at points or along edges of an ordinary
continuum (an essential value trace on a vertex or edge region), which is not a trace of
the weak form and so is not checked against the derived traces.
"""
is_discrete_condition(::AbstractBoundaryCondition) = false
is_discrete_condition(bc::EssentialBC) =
    bc_trace(bc) isa ValueTrace && !(bc_region(bc) isa FacetSet)


"""
    region_issue(bc)

XXXX Return a message if `bc` acts on a kind of region it cannot act on, or `nothing`.
"""
function region_issue(bc::EssentialBC)
    region = bc_region(bc)
    trace = bc_trace(bc)

    # A value can be prescribed anywhere; the edge value of a second-gradient continuum
    # only on edges; every other trace needs a facet, since it involves the normal.
    if trace isa ValueTrace || carries_trace(region, trace)
        return nothing
    end
    return "trace $trace cannot be prescribed on $(region_label(region))"
end

function region_issue(bc::NaturalBC)
    region = bc_region(bc)
    quantity = bc_quantity(bc)

    # Edge forces act on edges; every other boundary quantity is measured per unit area.
    expected = quantity isa EdgeForce ? EdgeSet : FacetSet
    if region isa expected
        return nothing
    elseif region isa VertexSet
        return "$quantity cannot act on $(region_label(region)); concentrated forces " *
               "at points are not yet implemented"
    else
        return "$quantity cannot act on $(region_label(region))"
    end
end

# ---------------------------------------------------------------------------------------- #
# --------------------------------------- Value shapes ----------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    trace_value_shape(field_shape, trace)

XXXX Return the shape of the value of `trace` for a field of shape `field_shape`, with every
component selected.
"""
trace_value_shape(::AbstractFieldShape, ::AbstractTrace) = UnknownShape()
trace_value_shape(::ScalarField, ::Union{ValueTrace,NormalGradientTrace,EdgeValueTrace}) =
    ScalarValue()
trace_value_shape(::VectorField, ::Union{ValueTrace,NormalGradientTrace,EdgeValueTrace}) =
    VectorValue(nothing)
trace_value_shape(
    ::Union{TensorField,SymmetricTensorField},
    ::Union{ValueTrace,NormalGradientTrace,EdgeValueTrace},
) = TensorValue()
trace_value_shape(::AbstractFieldShape, ::NormalComponentTrace) = ScalarValue()
trace_value_shape(::VectorField, ::TangentialComponentTrace) = VectorValue(nothing)


"""
    quantity_value_shape(quantity, field_shape)

XXXX Return the shape of the value of the boundary quantity `quantity` acting on a field of
shape `field_shape`, with every component selected.
"""
quantity_value_shape(::AbstractBoundaryQuantity, ::AbstractFieldShape) = UnknownShape()
quantity_value_shape(::Union{ReferenceTraction,SpatialTraction}, ::AbstractFieldShape) =
    VectorValue(nothing)
quantity_value_shape(
    ::Union{
        ReferenceNormalFlux,
        SpatialNormalFlux,
        ReferencePressure,
        SpatialPressure,
        BoundaryPressure,
    },
    ::AbstractFieldShape,
) = ScalarValue()
quantity_value_shape(::Union{DoubleForce,EdgeForce}, field_shape::AbstractFieldShape) =
    trace_value_shape(field_shape, ValueTrace())


"""
    full_value_shape(bc, field_shape)

XXXX Return the shape of the value of `bc`, on a field of shape `field_shape`, with every
component selected.
"""
full_value_shape(bc::EssentialBC, field_shape::AbstractFieldShape) =
    trace_value_shape(field_shape, bc_trace(bc))
full_value_shape(bc::NaturalBC, field_shape::AbstractFieldShape) =
    quantity_value_shape(bc_quantity(bc), field_shape)


"""
    selected_shape(shape, selection)

XXXX Return the shape of a value of shape `shape` restricted to the components `selection`.
"""
selected_shape(shape::AbstractValueShape, ::AbstractComponentSelection) = shape
selected_shape(::VectorValue, selection::AbstractComponentSelection) =
    VectorValue(selected_count(selection))
selected_shape(shape::VectorValue, ::AllComponents) = shape

# Contracting with the normal lowers the order by one; the tangential part keeps it.
selected_shape(::VectorValue, ::Normal) = ScalarValue()
selected_shape(::TensorValue, selection::Normal) =
    selected_shape(VectorValue(nothing), selection.components)
selected_shape(::VectorValue, ::Tangential) = VectorValue(nothing)

# Frame components are counted like the components of the vector they are written for.
selected_shape(shape::VectorValue, selection::FrameComponents) =
    selected_shape(shape, selection.components)


"""
    condition_value_shape(bc, full_shape)

XXXX Return the shape of the value of `bc` as it is written for its selected components,
given the shape `full_shape` of a value on every component (see
[`selected_shape`](@ref)). A natural condition on [`Tangential`](@ref) components takes a
scalar: a shear along its direction, or along the in-plane tangent of a reduced mesh.
"""
condition_value_shape(bc::AbstractBoundaryCondition, full_shape::AbstractValueShape) =
    selected_shape(full_shape, bc_components(bc))

condition_value_shape(
    ::NaturalBC{T,R,<:Tangential},
    ::VectorValue,
) where {T<:AbstractTrace,R<:AbstractRegion} = ScalarValue()


"""
    normal_tangential_issues(bc, field_shape, assumption)

XXXX Return a message when `bc` has a [`Robin`](@ref) value with a
[`NormalTangential`](@ref) coefficient where the split cannot hold: anything but a natural
condition on every component of the value trace of a vector field (a field of shape
`field_shape`), loaded by a traction per unit reference area. Under small strains a
traction per unit current area is the same thing; under finite strains its normal would be
the current one, whose dependence on the motion is not yet designed.
"""
function normal_tangential_issues(
    bc::AbstractBoundaryCondition,
    field_shape::AbstractFieldShape,
    assumption::AbstractKinematicAssumption,
)
    messages = String[]
    value = bc_value(bc)
    if !(value isa Robin{NormalTangential}) || !(bc isa NaturalBC)
        return messages
    end

    # The split pairs the normal part of the trace with a load along the normal, so it
    # needs the whole value of a vector field, loaded by a traction.
    quantity = bc_quantity(bc)
    is_reference_traction =
        quantity isa ReferenceTraction ||
        (quantity isa SpatialTraction && assumption isa SmallStrain)
    if !(field_shape isa VectorField) ||
        !(bc_trace(bc) isa ValueTrace) ||
        !selects_all(bc_components(bc)) ||
        !is_reference_traction
        push!(
            messages,
            "has a NormalTangential coefficient, which acts only on every component of " *
                "the value of a vector field loaded by a ReferenceTraction (or a " *
                "SpatialTraction under small strains)",
        )
    end
    return messages
end


"""
    tangential_issues(bc, reduction)

XXXX Return a message for every way in which the [`Tangential`](@ref) selection of `bc`
cannot hold on a mesh placed by `reduction`: a shear direction on an essential condition
(one tangential direction of a constraint needs a frame, which is not yet built); any
tangential load under a reduction whose facets have no tangent; a shear direction off the
plane of a two-dimensional mesh (whose field components cannot carry it); and a non-zero
tangential load without a direction on a three-dimensional mesh, where nothing says which
way it points.
"""
tangential_issues(::AbstractBoundaryCondition, ::AbstractDimensionalReduction) = String[]

function tangential_issues(bc::EssentialBC, ::AbstractDimensionalReduction)
    messages = String[]
    if bc_components(bc) isa Tangential && bc_components(bc).direction !== nothing
        push!(
            messages,
            "has a shear direction, which only a natural condition may have; " *
                "constraining one tangential direction needs a frame, in which essential " *
                "conditions are not yet built",
        )
    end
    return messages
end

function tangential_issues(bc::NaturalBC, reduction::AbstractDimensionalReduction)
    messages = String[]
    selection = bc_components(bc)
    if !(selection isa Tangential)
        return messages
    end
    axes = mesh_axes(reduction)
    label = reduction_label(reduction)

    # The facets of a mesh of one dimension are points, whose only direction is the normal.
    if length(axes) == 1
        push!(messages, "selects tangential components, which a $label mesh has none of")
        return messages
    end

    # On a two-dimensional mesh the field has no component off the mesh's plane, so a
    # shear direction there would be lost when the load is restricted to the field.
    direction = selection.direction
    if direction !== nothing && length(axes) == 2
        off_plane = Tuple(k for k in 1:PHYSICAL_DIMENSION if !(k in axes))
        if any(k -> !iszero(direction[k]), off_plane)
            push!(
                messages,
                "has a shear direction $direction off the plane of its $label mesh, " *
                    "which lies along the axes $axes",
            )
        end
    end

    # On a three-dimensional mesh, a tangential load without a direction has no
    # direction to point in, so only a zero load (the homogeneous condition) makes sense.
    value = bc_value(bc)
    is_zero = value isa Constant && all(iszero, value.value)
    if direction === nothing && length(axes) == 3 && !is_zero
        push!(
            messages,
            "loads the tangential components of a three-dimensional face without a " *
                "direction; give one, Tangential(direction = (d_1, d_2, d_3)), or a " *
                "value of zero",
        )
    end
    return messages
end


"""
    frame_component_issues(bc, field, reduction)

XXXX Return a message for every way in which the [`FrameComponents`](@ref) of `bc`, on the
field `field` of a mesh placed by `reduction`, cannot be used: in an essential condition
(whose imposition in a frame needs affine constraints, not yet built), on anything but the
value of a vector field loaded by a traction, or on a component the field does not have (a
vector field has as many frame components as it has components).
"""
function frame_component_issues(
    bc::AbstractBoundaryCondition,
    field::Field,
    reduction::AbstractDimensionalReduction,
)
    messages = String[]
    selection = bc_components(bc)
    if !(selection isa FrameComponents)
        return messages
    end
    if bc isa EssentialBC
        push!(
            messages,
            "selects frame components, in which essential conditions (imposed by affine " *
                "constraints) are not yet built",
        )
        return messages
    end

    # A frame splits a vector along the normal and the tangents of the facet.
    shape = field_shape(field)
    is_traction =
        bc isa NaturalBC && bc_quantity(bc) isa Union{ReferenceTraction,SpatialTraction}
    if !(shape isa VectorField) || !(bc_trace(bc) isa ValueTrace) || !is_traction
        push!(
            messages,
            "selects frame components, which only the value of a vector field loaded by " *
                "a traction has",
        )
        return messages
    end

    # The frame has as many components as the field.
    count = component_count(field, reduction)
    beyond = filter(>(count), collect(explicit_indices(selection.components)))
    if selection.components isa SomeComponents && !isempty(beyond)
        push!(
            messages,
            "selects frame component(s) $(join(beyond, ", ")), but field " *
                "$(field_name(field)) has $count component(s)",
        )
    end
    return messages
end


# ---------------------------------------------------------------------------------------- #
# -------------------------------------- Imposition -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractImposition

Supertype of the ways a boundary condition can be imposed.
"""
abstract type AbstractImposition end


"""
    StrongImposition()

XXXX The condition is imposed by constraining degrees of freedom (Ferrite's
`ConstraintHandler`).
"""
struct StrongImposition <: AbstractImposition end


"""
    WeakImposition()

XXXX The condition is imposed weakly, by Nitsche's method. Not yet implemented.
"""
struct WeakImposition <: AbstractImposition end


"""
    AffineImposition()

XXXX The condition acts on the contraction of a trace with the normal (or on what is left of
it): it is imposed strongly, as a selection of components, on faces aligned with the axes,
and by one affine constraint per node (Ferrite's `AffineConstraint`) on other faces. Which
applies is decided at compile time, when the mesh is known.
"""
struct AffineImposition <: AbstractImposition end


"""
    NaturalImposition()

XXXX The condition enters the weak form as a boundary integral.
"""
struct NaturalImposition <: AbstractImposition end


"""
    can_impose_strongly(conformity, trace)

XXXX Return `true` when an interpolation with Ferrite conformity `conformity` has degrees of
freedom that represent `trace` directly: values for ``H^1``, normal components for
``H(\\mathrm{div})`` and tangential components for ``H(\\mathrm{curl})``.
"""
can_impose_strongly(conformity, trace::AbstractTrace) = false
can_impose_strongly(::Ferrite.H1Conformity, ::ValueTrace) = true
can_impose_strongly(::Ferrite.HdivConformity, ::NormalComponentTrace) = true
can_impose_strongly(::Ferrite.HcurlConformity, ::TangentialComponentTrace) = true


"""
    imposition(bc, field)

XXXX Return how `bc` is imposed on `field`.
"""
imposition(::AbstractNaturalCondition, ::Field) = NaturalImposition()

imposition(bc::EssentialBC, field::Field) =
    essential_imposition(field, bc_trace(bc), bc_components(bc))


"""
    essential_imposition(field, trace, selection)

XXXX Return how an essential condition on the components `selection` of `trace` of
`field` is
imposed. Under a formulation template, these are the *translated* field, trace and
selection, since the condition is imposed on the discretised fields.
"""
function essential_imposition(
    field::Field,
    trace::AbstractTrace,
    selection::AbstractComponentSelection,
)
    # The interpolation decides whether the trace is a degree of freedom; a contraction
    # with the normal of one is a degree of freedom only on faces aligned with the axes.
    conformity = family_conformity(field_interpolation(field))
    if !can_impose_strongly(conformity, trace)
        return WeakImposition()
    elseif selection isa Union{Normal,Tangential}
        return AffineImposition()
    else
        return StrongImposition()
    end
end


# ---------------------------------------------------------------------------------------- #
# ------------------------------------------ Periodicity --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    MacroGradient(value)

XXXX The offset of a [`PeriodicBC`](@ref): a macroscopic gradient ``\\bar{G}``, so that
``u(X_\\text{image}) = u(X_\\text{mirror}) + \\bar{G} \\, (X_\\text{image} -
X_\\text{mirror})``. Under `SmallStrain` it is ``\\bar{ε}``; under `FiniteStrain`, total
Lagrangian, it is ``\\bar{F} - I`` in reference coordinates. `value` is a prescription of a
matrix with one row per component of the field and one column per coordinate of the mesh
(a matrix, a table of matrices, or a function of ``(X, t)`` whose value does not depend on
``X``).

# Fields
- `value::P`: the prescription of ``\\bar{G}``.
"""
struct MacroGradient{P<:AbstractPrescription}
    value::P
end

MacroGradient(value) = MacroGradient(prescription(value))


"""
    PeriodicBC(field; mirror, image, components = nothing, transform = nothing,
               offset = nothing)

XXXX Constrain the value of `field` on the facet set `image` to equal its value at the
matching points of the facet set `mirror`, on the selected `components`, plus an optional
`offset` (a [`MacroGradient`](@ref)). The points are matched by Ferrite's
`collect_periodic_facets`, with `transform` mapping a point of the mirror to its image
(found from the sets, for a translation, when it is `nothing`). The components are copied
as they are, so the periodicity is a translation; rotational periodicity is not yet
implemented.

A periodic condition is an essential condition on the pair: it claims the selected
components on both sets (with the status `Paired()`), and is replaced or released on
either. Pinning a point of a periodic boundary (to remove a rigid translation) is allowed;
the constraint handler applies the pin to the point it is paired with when the point is
the one constrained.

# Fields
- `field::Symbol`: the field.
- `trace::ValueTrace`: the trace paired, the value.
- `mirror::FacetSet`, `image::FacetSet`: the two sets.
- `components::C`: the selected components.
- `transform::F`: `nothing`, or a function from a point of the mirror to its image.
- `offset::O`: `nothing`, or a [`MacroGradient`](@ref).
"""
struct PeriodicBC{C<:AbstractComponentSelection,F,O} <: AbstractEssentialCondition
    field::Symbol
    trace::ValueTrace
    mirror::FacetSet
    image::FacetSet
    components::C
    transform::F
    offset::O
end

function PeriodicBC(
    field::Symbol;
    mirror::Union{Symbol,FacetSet},
    image::Union{Symbol,FacetSet},
    components=nothing,
    transform=nothing,
    offset=nothing,
)
    if !(offset === nothing || offset isa MacroGradient)
        throw(
            ArgumentError(
                "the offset of a PeriodicBC is a MacroGradient(value), or nothing; got " *
                    "$(repr(offset))",
            ),
        )
    end
    return PeriodicBC(
        field,
        ValueTrace(),
        as_region(mirror),
        as_region(image),
        component_selection(components),
        transform,
        offset,
    )
end

# A periodic pair acts on both of its sets; the mirror stands for it where one region is
# asked for.
condition_regions(bc::PeriodicBC) = (bc.mirror, bc.image)
bc_region(bc::PeriodicBC) = bc.mirror
bc_value(bc::PeriodicBC) = bc.offset === nothing ? Constant(0.0) : bc.offset.value
condition_label(::PeriodicBC) = "a periodic condition"

with_components(bc::PeriodicBC, components::AbstractComponentSelection) = PeriodicBC(
    bc.field,
    bc.trace,
    bc.mirror,
    bc.image,
    components,
    bc.transform,
    bc.offset,
)

function region_issue(bc::PeriodicBC)
    if bc.mirror == bc.image
        return "a periodic condition pairs $(region_label(bc.mirror)) with itself"
    end
    return nothing
end


"""
    periodic_value_issues(bc, target)

XXXX Return a message for every way the periodic condition `bc` on the field `target`
cannot be imposed: components that are not Cartesian (a normal, tangential or frame
selection), an offset that is not a matrix, and an offset that reads the solution or the
current position.
"""
function periodic_value_issues(bc::PeriodicBC, target::Field)
    messages = String[]
    label = "$(condition_label(bc)) on field $(bc_field(bc)) on $(regions_label(bc))"
    selection = bc_components(bc)
    for issue in selection_issues(selection)
        push!(messages, "$label $issue")
    end
    if selection isa Union{Normal,Tangential,FrameComponents}
        push!(
            messages,
            "$label pairs$(selection_label(selection)), but only Cartesian components " *
                "can be paired so far",
        )
    end
    if field_shape(target) isa ScalarField && !selects_all(selection)
        push!(messages, "$label selects components of a scalar")
    end
    if bc.offset !== nothing
        value = bc.offset.value
        for issue in prescription_shape_issues(value, TensorValue())
            push!(messages, "offset of $label $issue")
        end
        if reads_solution(value) || depends_on_trace(value) ||
            depends_on_current_position(value)
            push!(messages, "offset of $label depends on the solution, which it may not")
        end
    end
    return messages
end
