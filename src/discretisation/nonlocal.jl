#=
YYYY
Neighbour lists for nonlocal averages.

A nonlocal average at a quadrature point is a weighted sum over the quadrature points within
its kernel's interaction radius:

```math
\\tilde{e}_i = \\sum_j w_{ij} \\, e_j, \\qquad
w_{ij} = \\frac{α(|X_i - X_j|) \\, V_j}{\\text{normalisation}_i},
```

with ``V_j`` the integration weight (volume) of point ``j``. The neighbours and weights
depend only on the reference geometry, the quadrature and the kernel, so they are
computed once, when the problem is compiled, and stored in compressed rows. They also
decide which pairs of cells interact, which the sparsity pattern of an exact nonlocal
tangent needs (see [`interacting_cells`](@ref)).

The search buckets the points into cubes whose side is the interaction radius, so that each
point is only compared with the points of its own and the adjacent cubes.
=#


"""
    NeighbourList(offsets, neighbours, weights)

XXXX The neighbours and weights of every point, in compressed rows: the neighbours of
point `i`
are `neighbours[offsets[i]:(offsets[i+1] - 1)]`, with the weights `weights` in the same
positions.

# Fields
- `offsets::Vector{Int}`: the start of each point's row, with one extra entry at the end.
- `neighbours::Vector{Int}`: the indices of the neighbours.
- `weights::Vector{Float64}`: the weights ``w_{ij}``.
"""
struct NeighbourList
    offsets::Vector{Int}
    neighbours::Vector{Int}
    weights::Vector{Float64}
end


"""
    neighbour_range(list, i)

XXXX Return the positions in `list.neighbours` and `list.weights` of the row of point `i`.
"""
neighbour_range(list::NeighbourList, i::Integer) = list.offsets[i]:(list.offsets[i+1]-1)


"""
    neighbour_list(points, volumes, kernel, boundary)

XXXX Return the [`NeighbourList`](@ref) of the points `points` (reference coordinates, as
`Tensors.Vec`s), with integration weights `volumes`, for the kernel `kernel`, normalised
according to `boundary` ([`Renormalised`](@ref) or [`Truncated`](@ref)).

The points are those over which the average runs. For a quantity built from a field
defined on part of the body they must be the points of the field's domain alone, so that
`Renormalised()` renormalises over that domain; choosing them is left to the caller, which
is not yet built.
"""
function neighbour_list(
    points::AbstractVector{<:Vec{d}},
    volumes::AbstractVector{<:Real},
    kernel::AbstractNonlocalKernel,
    boundary::AbstractBoundaryTreatment,
) where {d}
    # Every point needs an integration weight.
    if length(points) != length(volumes)
        throw(
            ArgumentError(
                "neighbour_list was given $(length(points)) points but " *
                    "$(length(volumes)) volumes",
            ),
        )
    end

    # We bucket the points into cubes of side R, so that only adjacent cubes are searched.
    R = interaction_radius(kernel)
    buckets = Dict{NTuple{d,Int},Vector{Int}}()
    for (i, X) in enumerate(points)
        push!(get!(buckets, bucket_key(X, R), Int[]), i)
    end

    # Each point's row holds every point within R that the kernel weights, itself included.
    offsets = Int[1]
    neighbours = Int[]
    weights = Float64[]
    for (i, X_i) in enumerate(points)
        row_start = length(neighbours) + 1
        for shift in CartesianIndices(ntuple(_ -> -1:1, d))
            key = bucket_key(X_i, R) .+ Tuple(shift)
            for j in get(buckets, key, Int[])
                α = kernel_value(kernel, norm(X_i - points[j]))
                if α > 0
                    push!(neighbours, j)
                    push!(weights, α*volumes[j])
                end
            end
        end

        # The row is normalised as the boundary treatment says.
        row = row_start:length(neighbours)
        normalisation = row_normalisation(boundary, kernel, weights[row], d)
        weights[row] ./= normalisation
        push!(offsets, length(neighbours) + 1)
    end
    return NeighbourList(offsets, neighbours, weights)
end


"""
    bucket_key(X, R)

XXXX Return the integer coordinates of the cube of side `R` that contains the point `X`.
"""
bucket_key(X::Vec{d}, R::Real) where {d} = ntuple(k -> floor(Int, X[k]/R), d)


"""
    row_normalisation(boundary, kernel, row_weights, dimension)

XXXX Return what the unnormalised weights `row_weights` of one point are divided by:
their sum
when the average is [`Renormalised`](@ref), so that constants are preserved up to the
boundary, and the integral of the kernel over the whole space when it is
[`Truncated`](@ref).
"""
row_normalisation(::Renormalised, ::AbstractNonlocalKernel, row_weights, dimension) =
    sum(row_weights)
row_normalisation(::Truncated, kernel::AbstractNonlocalKernel, row_weights, dimension) =
    kernel_integral(kernel, dimension)


"""
    average!(averaged, list, values)

XXXX Overwrite every entry of `averaged` with the weighted sum, over the neighbours in
`list`, of
`values`: ``\\tilde{e}_i = \\sum_j w_{ij} e_j``. The values may be numbers or tensors.
"""
function average!(averaged::AbstractVector, list::NeighbourList, values::AbstractVector)
    for i in eachindex(averaged)
        # We accumulate the weighted sum of the row, starting from the zero of the values.
        total = zero(first(values))
        for k in neighbour_range(list, i)
            total = total + list.weights[k]*values[list.neighbours[k]]
        end
        averaged[i] = total
    end
    return averaged
end


"""
    interacting_cells(list, cell_of_point)

XXXX Return the pairs of cells `(a, b)` such that some point of cell `a` has a neighbour in
cell `b`, given the cell `cell_of_point[i]` of every point. These are the blocks that an
exact nonlocal tangent adds to the sparsity pattern, beyond the cells' own.
"""
function interacting_cells(list::NeighbourList, cell_of_point::AbstractVector{<:Integer})
    pairs = Set{Tuple{Int,Int}}()
    for i in eachindex(cell_of_point)
        for k in neighbour_range(list, i)
            push!(pairs, (cell_of_point[i], cell_of_point[list.neighbours[k]]))
        end
    end
    return pairs
end
