#=
YYYY
Regions and component selections.

A boundary condition acts on a region of the boundary (a set of facets, edges or
vertices) and, for a trace with several components, on a selection of those components.
Regions are named by the sets of the mesh, but the formulation only needs their kind:
facet regions carry the traces that integration by parts produces, edge regions carry the
edge traces of second-gradient continua, and vertex regions only ever carry discrete
conditions (a pinned point, say).

Which components exist depends on the spatial dimension, which is only known once the mesh
is. A selection is therefore stored symbolically, as every component, some of them, or
every component except some of them, and the set operations below never need the
dimension.
=#


# ---------------------------------------------------------------------------------------- #
# --------------------------------------- Regions ---------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractRegion

Supertype of the regions of the boundary that a condition can act on.
"""
abstract type AbstractRegion end


"""
    FacetSet(name)

XXXX The facets (faces in 3D, edges in 2D) of the mesh's facet set `name`. A bare `Symbol`
given as a region means a facet set.

# Fields
- `name::Symbol`: the name of the facet set.
"""
struct FacetSet <: AbstractRegion
    name::Symbol
end


"""
    EdgeSet(name)
    EdgeSet(first_facet_set, second_facet_set)

XXXX The edges of a 3D mesh: either a named edge set, or the edges where two facet sets meet
(for example `EdgeSet(:top, :front)`). Ferrite grids carry no named edge sets, so the
second form is the one that can be checked against a grid today.

# Fields
- `name::Union{Symbol,Nothing}`: the name of the edge set, or `nothing`.
- `between::Union{Tuple{Symbol,Symbol},Nothing}`: the two facet sets whose shared edges
  form the region, or `nothing`.
"""
struct EdgeSet <: AbstractRegion
    name::Union{Symbol,Nothing}
    between::Union{Tuple{Symbol,Symbol},Nothing}
end

EdgeSet(name::Symbol) = EdgeSet(name, nothing)
EdgeSet(first_facet_set::Symbol, second_facet_set::Symbol) =
    EdgeSet(nothing, (first_facet_set, second_facet_set))


"""
    VertexSet(name)

XXXX The vertices of the mesh's vertex set `name`, for conditions at individual points (most
often pinning a point to remove a rigid-body mode).

# Fields
- `name::Symbol`: the name of the vertex set.
"""
struct VertexSet <: AbstractRegion
    name::Symbol
end


"""
    as_region(on)

XXXX Return the region that `on` names: a region is returned as it is, and a `Symbol` is a
[`FacetSet`](@ref).
"""
as_region(region::AbstractRegion) = region
as_region(name::Symbol) = FacetSet(name)


"""
    region_label(region)

XXXX Return a short description of `region` for messages and reports. A facet set is
labelled
by its name alone, as it always has been.
"""
region_label(region::FacetSet) = string(region.name)
region_label(region::VertexSet) = "vertex set $(region.name)"

function region_label(region::EdgeSet)
    # A named edge set is labelled by its name, otherwise by the two facet sets it joins.
    if region.name !== nothing
        return "edge set $(region.name)"
    else
        first_facet_set, second_facet_set = region.between
        return "edge between $first_facet_set and $second_facet_set"
    end
end


"""
    facet_set_name(region)

XXXX Return the name of the facet set that `region` is, or `nothing` for any other region. A
weak term restricted to a domain names its facet set this way.
"""
facet_set_name(region::FacetSet) = region.name
facet_set_name(::AbstractRegion) = nothing


# ---------------------------------------------------------------------------------------- #
# --------------------------------- Component selections --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    AbstractComponentSelection

Supertype of the selections of the components of a trace (or of a boundary quantity) that
a condition acts on.
"""
abstract type AbstractComponentSelection end


"""
    AllComponents()

XXXX Every component: the default.
"""
struct AllComponents <: AbstractComponentSelection end


"""
    SomeComponents(indices)

XXXX The components `indices`, numbered from one, sorted and without repetition.

# Fields
- `indices::Tuple{Vararg{Int}}`: the selected components.
"""
struct SomeComponents <: AbstractComponentSelection
    indices::Tuple{Vararg{Int}}
end


"""
    AllComponentsExcept(indices)

XXXX Every component except `indices`. This is what remains of a condition on every
component
once a later phase replaces some of them, which can be stated without knowing how many
components there are.

# Fields
- `indices::Tuple{Vararg{Int}}`: the excluded components.
"""
struct AllComponentsExcept <: AbstractComponentSelection
    indices::Tuple{Vararg{Int}}
end


"""
    Normal(components = nothing)

XXXX The contraction of the trace's value with the reference normal ``n_0``: ``u \\cdot
n_0`` for
a vector (a sliding condition), ``ψ \\, n_0`` for a tensor (the normal gradient carried by
an auxiliary gradient field), optionally restricted to some components of the result. The
reference normal is used because a rigid plane's normal does not change, so the condition
is exact for any deformation on a flat face. On faces aligned with the axes it selects
components; on other faces it is imposed by affine constraints.

# Fields
- `components::C`: the selected components of the contraction.
"""
struct Normal{C<:AbstractComponentSelection} <: AbstractComponentSelection
    components::C
end

Normal(components=nothing) = Normal(component_selection(components))


"""
    Tangential(; direction = nothing)

XXXX What is left of the trace's value once its contraction with the reference normal
``n_0`` is taken away (the tangential components of a vector, for example).

Given a `direction` ``d`` (three numbers on the global axes, whatever the reduction), a
natural condition on `Tangential(direction = d)` prescribes the whole tangential traction:
a scalar ``τ`` along the projection of ``d`` onto the face,

```math
t = τ \\, \\frac{P \\, d}{\\lVert P \\, d \\rVert} , \\qquad P = I - n_0 \\otimes n_0 ,
```

and zero across it, so that a shear load needs no tangent frame. The grid check reports a
direction that is (nearly) parallel to the normal of any facet of its region (see
[`shear_direction_issues`](@ref)), and the shear is the same under either sign
convention. Without a direction, a natural condition on a reduced mesh loads along the
in-plane tangent of the user's normal (see [`in_plane_tangent`](@ref)), which follows the
right-hand rule about it and so reverses with the convention, and on a three-dimensional
mesh it may only be zero.

A tangential selection claims every tangential component, with or without a direction, so
it overlaps any other tangential selection and never a [`Normal`](@ref) one.

# Fields
- `direction::D`: ``d``, as an `NTuple{3,Float64}`, or `nothing`.
"""
struct Tangential{D<:Union{Nothing,NTuple{3,Float64}}} <: AbstractComponentSelection
    direction::D
end

Tangential(; direction=nothing) = Tangential(shear_direction(direction))


@doc raw"""
    FrameComponents(frame, components = nothing)

XXXX Components of the trace's value written in the right-handed frame `frame` of each facet
(see [`AbstractBoundaryFrame`](@ref)): component 1 along the user's normal ``ν = s \, N``
(the outward reference normal ``N`` times the [`normal_sign`](@ref) ``s`` of the
convention) and components 2 and 3 along the tangents ``t_1`` and ``t_2 = ν \times t_1``.
`components`
selects among them as elsewhere (`nothing` for every component, an index, or a collection
of indices); a vector field has as many frame components as it has components, so a field
of two components on a two-dimensional mesh has the normal and ``t_1``.

A natural condition on frame components takes one value for each, and loads

```math
t = c_1 \, ν + c_2 \, t_1 + c_3 \, t_2 .
```

Like any normal quantity, component 1 is positive outwards under `TensionPositive()` and
inwards under `CompressionPositive()`, and the tangents follow the right-hand rule about
that normal, so that the frame the user writes in is right-handed under either convention:
reversing ``ν`` reverses ``t_2`` (and, on a two-dimensional mesh, ``t_1`` with it, keeping
``t_2`` off the plane). A frame is needed only when the two tangential
directions must be told apart; a normal load needs [`Normal`](@ref), and a shear along a
given direction [`Tangential`](@ref).

Component 1 overlaps `Normal()` and the normal component of any other frame; components 2
and 3 overlap `Tangential(...)` and the tangential components of any other frame, which are
taken to overlap since which tangents two frames give cannot be decided without the mesh.

# Fields
- `frame::F`: the frame, an [`AbstractBoundaryFrame`](@ref).
- `components::C`: the selected components of the frame.
"""
struct FrameComponents{F<:AbstractBoundaryFrame,C<:AbstractComponentSelection} <:
       AbstractComponentSelection
    frame::F
    components::C

    function FrameComponents{F,C}(frame::F, components::C) where {F,C}
        # The components of a frame are numbered; a frame within a frame means nothing.
        if components isa Union{Normal,Tangential,FrameComponents}
            throw(
                ArgumentError(
                    "the components of a frame are selected by index, not by " *
                        "$(nameof(typeof(components)))",
                ),
            )
        end
        return new{F,C}(frame, components)
    end
end

function FrameComponents(frame::AbstractBoundaryFrame, components=nothing)
    selection = component_selection(components)
    return FrameComponents{typeof(frame),typeof(selection)}(frame, selection)
end


"""
    shear_direction(direction)

XXXX Return the `direction` of a [`Tangential`](@ref) selection as an `NTuple{3,Float64}`
(or `nothing`), throwing an `ArgumentError` when it does not have three components: a
direction is always given on the three physical axes, whatever the reduction.
"""
shear_direction(::Nothing) = nothing

function shear_direction(direction)
    if length(direction) != 3
        throw(
            ArgumentError(
                "a shear direction is given on the three physical axes, whatever the " *
                    "reduction, so it needs three components; got $(repr(direction))",
            ),
        )
    end
    return ntuple(k -> Float64(direction[k]), Val(3))
end


"""
    component_selection(components)

XXXX Return the selection that the `components` keyword of a condition names: `nothing` (or
`AllComponents()`) for every component, an integer for one, or a collection of integers.
Indices are sorted and repeats are dropped; their validity is checked by the formulation
verification (see [`selection_issues`](@ref)).
"""
component_selection(::Nothing) = AllComponents()
component_selection(selection::AbstractComponentSelection) = selection
component_selection(index::Integer) = SomeComponents((Int(index),))
component_selection(indices) = SomeComponents(Tuple(sort!(unique!(collect(Int, indices)))))


"""
    selection_issues(selection)

XXXX Return a message for every way in which `selection` is malformed (no components, or
indices below one).
"""
selection_issues(::AbstractComponentSelection) = String[]

selection_issues(selection::Normal) = selection_issues(selection.components)

function selection_issues(selection::Tangential)
    messages = String[]

    # A direction is projected onto the face and normalised, so it must have a length.
    direction = selection.direction
    if direction !== nothing
        if !all(isfinite, direction)
            push!(messages, "has a shear direction that is not finite")
        elseif all(iszero, direction)
            push!(messages, "has a shear direction of zero length")
        end
    end
    return messages
end

function selection_issues(selection::FrameComponents)
    messages = String[]
    append!(messages, frame_issues(selection.frame))
    for issue in selection_issues(selection.components)
        push!(messages, replace(issue, "components" => "frame components"))
    end

    # A frame has three components: the normal and two tangents.
    if any(>(3), explicit_indices(selection.components))
        push!(messages, "selects frame components numbered above three")
    end
    return messages
end

function selection_issues(selection::Union{SomeComponents,AllComponentsExcept})
    messages = String[]

    # A selection of nothing selects nothing, which is never what was meant.
    if selection isa SomeComponents && isempty(selection.indices)
        push!(messages, "selects no components")
    end

    # Components are numbered from one.
    if any(<(1), selection.indices)
        push!(messages, "selects components numbered below one")
    end
    return messages
end


"""
    selects_all(selection)

XXXX Return `true` when `selection` is every component.
"""
selects_all(::AbstractComponentSelection) = false
selects_all(::AllComponents) = true


"""
    selected_count(selection)

XXXX Return the number of selected components when it is known without the spatial
dimension,
or `nothing`.
"""
selected_count(::AbstractComponentSelection) = nothing
selected_count(selection::SomeComponents) = length(selection.indices)
selected_count(selection::FrameComponents) = selected_count(selection.components)


"""
    overlaps(a, b)

XXXX Return `true` when the selections `a` and `b` may share a component.

Two selections that each exclude finitely many components always share one in a space of
high enough dimension, so they are taken to overlap; a selection of some components
overlaps one that excludes some exactly when it selects a component that is not excluded.
"""
overlaps(::AbstractComponentSelection, ::AbstractComponentSelection) = true
overlaps(a::SomeComponents, b::SomeComponents) = !isempty(intersect(a.indices, b.indices))
overlaps(a::SomeComponents, b::AllComponentsExcept) = !issubset(a.indices, b.indices)
overlaps(a::AllComponentsExcept, b::SomeComponents) = overlaps(b, a)

# The normal and tangential parts never share a component; two normal selections share one
# when their components do. Anything else may share one with them.
overlaps(a::Normal, b::Normal) = overlaps(a.components, b.components)
overlaps(::Normal, ::Tangential) = false
overlaps(::Tangential, ::Normal) = false

# In a frame, component 1 is the normal one and components 2 and 3 the tangential ones.
# Within one frame components overlap when their indices do; across frames, the normal
# components always coincide, and so may the tangential ones (which tangents two frames
# give cannot be decided without the mesh, so they are taken to overlap).
function overlaps(a::FrameComponents, b::FrameComponents)
    if isequal(a.frame, b.frame)
        return overlaps(a.components, b.components)
    end
    both_normal = selects_normal(a) && selects_normal(b)
    both_tangential = selects_tangential(a) && selects_tangential(b)
    return both_normal || both_tangential
end

overlaps(a::FrameComponents, b::Normal) =
    selects_all(b.components) ? selects_normal(a) : true
overlaps(a::Normal, b::FrameComponents) = overlaps(b, a)
overlaps(a::FrameComponents, ::Tangential) = selects_tangential(a)
overlaps(a::Tangential, b::FrameComponents) = overlaps(b, a)


"""
    selects_normal(selection)

XXXX Return `true` when the [`FrameComponents`](@ref) `selection` selects component 1 of its
frame, the normal one.
"""
selects_normal(selection::FrameComponents) =
    overlaps(selection.components, FRAME_NORMAL)


"""
    selects_tangential(selection)

XXXX Return `true` when the [`FrameComponents`](@ref) `selection` selects component 2 or 3
of its frame, a tangential one.
"""
selects_tangential(selection::FrameComponents) =
    overlaps(selection.components, FRAME_TANGENTIAL)


# The normal and the tangential components of a frame, as selections of its components.
const FRAME_NORMAL = SomeComponents((1,))
const FRAME_TANGENTIAL = AllComponentsExcept((1,))


"""
    explicit_indices(selection)

XXXX Return the indices that `selection` names explicitly: those it selects, those it
excludes, or none for every component.
"""
explicit_indices(::AllComponents) = ()
explicit_indices(selection::Union{SomeComponents,AllComponentsExcept}) = selection.indices


"""
    selected_indices(selection, count)

XXXX Return the indices of the components that `selection` selects among `count`.
"""
selected_indices(::AllComponents, count::Integer) = collect(1:count)
selected_indices(selection::SomeComponents, ::Integer) = collect(selection.indices)
selected_indices(selection::AllComponentsExcept, count::Integer) =
    setdiff(1:count, selection.indices)


"""
    remove_components(selection, removed)

XXXX Return the selection that is left of `selection` once the components of `removed` are
taken away, or `nothing` when nothing is left. This is how a condition inherited from an
earlier phase is restricted when a later phase replaces some of its components.
"""
function remove_components(selection::AbstractComponentSelection, removed::AllComponents)
    # Removing every component leaves nothing, whatever was selected.
    return nothing
end

function remove_components(::AllComponents, removed::SomeComponents)
    remaining = AllComponentsExcept(removed.indices)
    return remaining
end

function remove_components(selection::AllComponentsExcept, removed::SomeComponents)
    # The excluded components grow by the removed ones.
    excluded = Tuple(sort!(union(collect(selection.indices), collect(removed.indices))))
    remaining = AllComponentsExcept(excluded)
    return remaining
end

function remove_components(selection::SomeComponents, removed::SomeComponents)
    # Only the selected components that are not removed remain.
    kept = Tuple(setdiff(selection.indices, removed.indices))
    if isempty(kept)
        return nothing
    else
        return SomeComponents(kept)
    end
end

function remove_components(selection::SomeComponents, removed::AllComponentsExcept)
    # Only the selected components that the removal leaves alone remain.
    kept = Tuple(intersect(selection.indices, removed.indices))
    if isempty(kept)
        return nothing
    else
        return SomeComponents(kept)
    end
end

function remove_components(selection::AllComponents, removed::AllComponentsExcept)
    # Removing every component but A from every component leaves exactly A.
    return remaining_selection(removed.indices)
end

function remove_components(selection::AllComponentsExcept, removed::AllComponentsExcept)
    # Removing every component but A from every component but B leaves A \ B.
    kept = Tuple(setdiff(removed.indices, selection.indices))
    return remaining_selection(kept)
end


# The normal and tangential parts of every component complement each other.
function remove_components(::AllComponents, removed::Normal)
    if selects_all(removed.components)
        return Tangential()
    else
        # Every component but some of the normal ones cannot be described symbolically, so
        # the selection is kept, and the conflict rule reports the overlap.
        return AllComponents()
    end
end

remove_components(::AllComponents, ::Tangential) = Normal()

function remove_components(selection::Normal, removed::Normal)
    remaining = remove_components(selection.components, removed.components)
    return remaining === nothing ? nothing : Normal(remaining)
end

remove_components(selection::Normal, ::Tangential) = selection
remove_components(selection::Tangential, ::Normal) = selection
remove_components(::Tangential, ::Tangential) = nothing

# Within one frame, components are removed by their indices; the normal and tangential
# selections are components 1 and 2 to 3 of any frame. What is left is kept in the frame,
# as a selection that may exclude components, since the number of components a frame has
# on a mesh is not known here.
function remove_components(selection::FrameComponents, removed::FrameComponents)
    if !isequal(selection.frame, removed.frame)
        return selection
    end
    return in_frame(selection, remove_components(selection.components, removed.components))
end

remove_components(selection::FrameComponents, ::Normal) =
    in_frame(selection, remove_components(selection.components, FRAME_NORMAL))
remove_components(selection::FrameComponents, ::Tangential) =
    in_frame(selection, remove_components(selection.components, FRAME_TANGENTIAL))

function remove_components(selection::Normal, removed::FrameComponents)
    if selects_all(selection.components) && selects_normal(removed)
        return nothing
    end
    return selection
end

function remove_components(selection::Tangential, removed::FrameComponents)
    remaining = remove_components(FRAME_TANGENTIAL, removed.components)
    return remaining === nothing ? nothing : selection
end


"""
    in_frame(selection, components)

XXXX Return the components `components` (or `nothing`) in the frame of the
[`FrameComponents`](@ref) `selection`.
"""
in_frame(::FrameComponents, ::Nothing) = nothing
in_frame(selection::FrameComponents, components::AbstractComponentSelection) =
    FrameComponents(selection.frame, components)

# Any other mixture of frames cannot be described symbolically, so the selection is kept
# whole, and the conflict rule reports the overlap.
remove_components(selection::AbstractComponentSelection, ::AbstractComponentSelection) =
    selection


"""
    remaining_selection(indices)

XXXX Return `SomeComponents(indices)`, or `nothing` when `indices` is empty.
"""
function remaining_selection(indices::Tuple)
    if isempty(indices)
        return nothing
    else
        return SomeComponents(indices)
    end
end


"""
    selection_label(selection)

XXXX Return a short description of `selection` for messages and reports, or an empty string
for every component.
"""
selection_label(::AllComponents) = ""
selection_label(selection::SomeComponents) =
    " [components $(join(string.(selection.indices), ", "))]"
selection_label(selection::AllComponentsExcept) =
    " [all components except $(join(string.(selection.indices), ", "))]"
selection_label(selection::Normal) = selects_all(selection.components) ?
    " [normal component]" :
    " [normal component, " * lstrip(selection_label(selection.components), [' ', '['])
selection_label(selection::FrameComponents) = selects_all(selection.components) ?
    " [every component in $(frame_label(selection.frame))]" :
    " [" * strip(selection_label(selection.components), [' ', '[', ']']) *
    " in $(frame_label(selection.frame))]"
selection_label(selection::Tangential) = selection.direction === nothing ?
    " [tangential components]" :
    " [tangential components, along $(selection.direction)]"
