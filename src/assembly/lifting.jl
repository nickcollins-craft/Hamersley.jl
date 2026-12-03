#=
YYYY
Lifting into three dimensions.

Ferrite evaluates a field on the mesh it is given: a vector field with as many components
as the field carries, and gradients with as many columns as the mesh has coordinates. Every
quantity that a field operator produces is lifted into three dimensions before anything
reads it, following the problem's dimensional reduction (see `core/reductions.jl`):

- a value is placed on the axes that the field lies along, with zeros elsewhere;
- a gradient is placed with its rows on the field's axes and its columns on the mesh's
  axes, with zeros elsewhere, since nothing varies along an axis the mesh does not carry;
- under axisymmetry the hoop terms that the turning cylindrical basis adds are included,
  which is the one place a lift needs the field's value and the point's position as well
  as its gradient;
- a divergence, a symmetric gradient and a deformation gradient are then taken of the
  lifted gradient, so that each is the three-dimensional quantity (``ε_{33} = 0`` in plane
  strain, ``F_{33} = 1``, ``∇ ⋅ u = ∂_r u_r + u_r / r + ∂_z u_z`` in axisymmetry).

The lift is linear in the field, so the variation of a lifted quantity is the lift of the
variation: the test side and the linearisation are lifted by the same functions as the
values, and a stress paired with a lifted variation only does work through the in-plane
components. The out-of-plane ``σ_{33}`` of a plane-strain law is computed, but works
against ``δε_{33} = 0``.

Under [`NoReduction`](@ref) every lift is the identity, which dispatch selects, so a
three-dimensional problem pays nothing for it.
=#


"""
    FieldLift{R,A}()

XXXX How the quantities of one field are lifted into three dimensions: under the
dimensional
reduction of type `R`, with the field's components lying along the physical axes `A` (the
empty tuple for a scalar field). Both are type parameters, so the lift of each field is
decided when a kernel is compiled, and costs nothing at a point beyond the embedding
itself.
"""
struct FieldLift{R<:AbstractDimensionalReduction,A} end

FieldLift(reduction::AbstractDimensionalReduction, axes::Tuple) =
    FieldLift{typeof(reduction),axes}()


"""
    field_lifts(problem)

XXXX Return a named tuple of the [`FieldLift`](@ref) of every field of `problem`, under its
dimensional reduction.
"""
function field_lifts(problem::Problem)
    reduction = dimensional_reduction(problem)
    names = Tuple(field_names(problem))
    lifts = Tuple(
        FieldLift(reduction, field_axes(field, reduction)) for field in problem.fields
    )
    return NamedTuple{names}(lifts)
end


lift_reduction(::FieldLift{R}) where {R} = R()


# ---------------------------------------------------------------------------------------- #
# ---------------------------------------- Samples --------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    CoefficientSample(values, point, coefficients)

XXXX A field interpolated at a quadrature point, from its coefficients on the cell. Its
value and gradient are only computed when a lift asks for them (only an axisymmetric lift
of a gradient needs the value as well).
"""
struct CoefficientSample{V,C}
    values::V
    point::Int
    coefficients::C
end


"""
    ShapeSample(values, point, index)

XXXX The shape function `index` of a field at a quadrature point, whose value and gradient
the
variations of field operators are built from.
"""
struct ShapeSample{V}
    values::V
    point::Int
    index::Int
end


sample_value(sample::CoefficientSample) =
    Ferrite.function_value(sample.values, sample.point, sample.coefficients)
sample_gradient(sample::CoefficientSample) =
    Ferrite.function_gradient(sample.values, sample.point, sample.coefficients)

sample_value(sample::ShapeSample) =
    Ferrite.shape_value(sample.values, sample.point, sample.index)
sample_gradient(sample::ShapeSample) =
    Ferrite.shape_gradient(sample.values, sample.point, sample.index)


# ---------------------------------------------------------------------------------------- #
# --------------------------------------- Embedding -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    axis_slot(axis, axes)

XXXX Return the position of the physical axis `axis` in `axes`, or `0` when `axes` does not
contain it. The axes are type parameters wherever this is called, so the search is folded
away when a kernel is compiled.
"""
@inline function axis_slot(axis::Int, axes::Tuple)
    for (slot, candidate) in enumerate(axes)
        if candidate == axis
            return slot
        end
    end
    return 0
end


"""
    embed_vector(v, Val(axes))

XXXX Return the three-dimensional vector whose components along `axes` are those of `v`,
in
order, and whose other components are zero.
"""
embed_vector(v::Vec{PHYSICAL_DIMENSION}, ::Val{(1, 2, 3)}) = v

function embed_vector(v::Vec, ::Val{axes}) where {axes}
    lifted = Vec{PHYSICAL_DIMENSION}(i -> embedded_entry(v, axis_slot(i, axes)))
    return lifted
end

@inline embedded_entry(v, slot::Int) = slot == 0 ? zero(eltype(v)) : v[slot]


"""
    embed_tensor(G, Val(rows), Val(columns))

XXXX Return the three-dimensional second-order tensor whose entry on the physical axes
``(i, j)`` is the entry of `G` in the row of `i` among `rows` and the column of `j` among
`columns`, and zero where either axis is missing. A gradient has its rows on the field's
axes and its columns on the mesh's, so `G` may be rectangular (a three-component field on
a plane mesh has a ``3 × 2`` gradient).
"""
embed_tensor(G::Tensor{2,PHYSICAL_DIMENSION}, ::Val{(1, 2, 3)}, ::Val{(1, 2, 3)}) = G

function embed_tensor(G, ::Val{rows}, ::Val{columns}) where {rows,columns}
    lifted = Tensor{2,PHYSICAL_DIMENSION}(
        (i, j) -> embedded_entry(G, axis_slot(i, rows), axis_slot(j, columns)),
    )
    return lifted
end

@inline embedded_entry(G, row::Int, column::Int) =
    (row == 0 || column == 0) ? zero(eltype(G)) : G[row, column]


# ---------------------------------------------------------------------------------------- #
# ---------------------------------------- Lifting --------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    lift_value(lift, v)

XXXX Return the value `v` of a field lifted into three dimensions: a scalar as it is, and a
vector placed on the axes the field lies along.
"""
lift_value(::FieldLift, v::Number) = v
lift_value(::FieldLift{R,A}, v::Vec) where {R,A} = embed_vector(v, Val(A))


"""
    lift_gradient(lift, G, sample, X)

XXXX Return the gradient `G` of a field (of the field sampled by `sample`) lifted into
three
dimensions at the reference position `X`.

The gradient of a scalar field is placed on the mesh's axes. The gradient of a vector
field has its rows placed on the field's axes and its columns on the mesh's, and then
receives the terms its reduction adds (see [`add_hoop_terms`](@ref)).
"""
lift_gradient(::FieldLift{R}, g::Vec, sample, X) where {R} =
    embed_vector(g, Val(mesh_axes(R())))

function lift_gradient(lift::FieldLift{R,A}, G, sample, X) where {R,A}
    # The derivatives the mesh carries, with zeros along the axes it does not.
    ∇u = embed_tensor(G, Val(A), Val(mesh_axes(R())))

    # The curvature of the coordinates may add terms of the field's value.
    lifted = add_hoop_terms(R(), lift, ∇u, sample, X)
    return lifted
end


@doc raw"""
    add_hoop_terms(reduction, lift, ∇u, sample, X)

XXXX Return the gradient ``∇u`` of a vector field with the terms that the coordinates of
`reduction` add to it at the reference position `X`: none for a Cartesian reduction, and
for [`Axisymmetric`](@ref), whose basis ``(e_r, e_θ, e_z)`` turns with ``θ``,

```math
(∇u)_{θθ} = \frac{u_r}{r}, \qquad (∇u)_{rθ} = -\frac{u_θ}{r} .
```

On the axis (``r = 0``) a body of revolution has ``u_r = u_θ = 0``, and the terms are taken
in their limits, ``u_r / r → ∂_r u_r`` and ``u_θ / r → ∂_r u_θ`` (a point of a facet on the
axis is the only place this is met, since cell quadrature points are interior).
"""
add_hoop_terms(::AbstractDimensionalReduction, lift, ∇u, sample, X) = ∇u

function add_hoop_terms(::Axisymmetric, lift::FieldLift, ∇u, sample, X)
    # The lifted value holds (u_r, u_θ, u_z) on the axes (1, 2, 3).
    u = lift_value(lift, sample_value(sample))
    u_r_over_r, u_θ_over_r = hoop_ratios(u, ∇u, X[1])

    # (∇u)_θθ = u_r/r and (∇u)_rθ = -u_θ/r, with the hoop direction on axis 2.
    hoop = Tensor{2,PHYSICAL_DIMENSION}(
        (i, j) -> hoop_entry(i, j, u_r_over_r, u_θ_over_r),
    )
    return ∇u + hoop
end


"""
    hoop_ratios(u, ∇u, r)

XXXX Return ``(u_r / r, u_θ / r)`` for the lifted value `u` and gradient `∇u` of a vector
field
at the radius `r`, or their limits ``(∂_r u_r, ∂_r u_θ)`` on the axis. (Each is assigned
once, here, rather than in the branches of the caller, so that the closure that builds the
hoop terms captures them without boxing, which would allocate at every point.)
"""
@inline function hoop_ratios(u, ∇u, r)
    # Protect against the division by r = 0 that a facet on the axis would otherwise give.
    if r > zero(r)
        return (u[1]/r, u[2]/r)
    else
        return (∇u[1, 1], ∇u[2, 1])
    end
end

@inline function hoop_entry(i::Int, j::Int, u_r_over_r, u_θ_over_r)
    if i == 2 && j == 2
        return u_r_over_r
    elseif i == 1 && j == 2
        return -u_θ_over_r
    else
        return zero(u_r_over_r)
    end
end


"""
    lift_normal(reduction, n)

XXXX Return the outward normal `n` of a facet of the mesh as a three-dimensional vector,
placed
on the mesh's axes (a facet of a reduced mesh stands for a surface that runs along every
axis the mesh does not carry, so its normal has no component along them), or `nothing`
at a cell's point, which has no normal.
"""
lift_normal(::AbstractDimensionalReduction, ::Nothing) = nothing
lift_normal(reduction::AbstractDimensionalReduction, n::Vec) =
    embed_vector(n, Val(mesh_axes(reduction)))


# ---------------------------------------------------------------------------------------- #
# --------------------------------------- Operators -------------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    lifted_operator(operator, lift, sample, X)

XXXX Return `operator` applied to the field sampled by `sample`, lifted into three
dimensions by
`lift` at the reference position `X`. The deformation gradient is returned without its
identity, which only its value carries (see [`operator_value`](@ref)), so that the same
function gives values, rates and variations.
"""
lifted_operator(::ValueOperator, lift::FieldLift, sample, X) =
    lift_value(lift, sample_value(sample))

lifted_operator(::GradientOperator, lift::FieldLift, sample, X) =
    lift_gradient(lift, sample_gradient(sample), sample, X)

lifted_operator(::DivergenceOperator, lift::FieldLift, sample, X) =
    tr(lifted_operator(GradientOperator(), lift, sample, X))

lifted_operator(::SymmetricGradientOperator, lift::FieldLift, sample, X) =
    symmetric(lifted_operator(GradientOperator(), lift, sample, X))

lifted_operator(::DeformationGradientOperator, lift::FieldLift, sample, X) =
    lifted_operator(GradientOperator(), lift, sample, X)
