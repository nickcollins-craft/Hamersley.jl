#=
YYYY
Traversal of the dataflow graph.

These helpers walk a vertex and everything beneath it. They are what the formulation
verification, the trace
derivation, the linearity inference and the coupling analysis are built on.
=#


"""
    collect_vertices(vertex)

XXXX Return a vector holding `vertex` and every vertex beneath it, in depth-first order.
"""
function collect_vertices(vertex::AbstractVertex)
    # We start from an empty vector and let the in-place version append to it recursively.
    vertices = AbstractVertex[]
    collect_vertices!(vertices, vertex)
    return vertices
end


"""
    collect_vertices!(vertices, vertex)

XXXX Append `vertex` and every vertex beneath it to `vertices`, in depth-first order.
"""
function collect_vertices!(vertices::Vector{AbstractVertex}, vertex::AbstractVertex)
    # The vertex itself comes before its children, which gives depth-first (pre-)order.
    push!(vertices, vertex)
    for child in subvertices(vertex)
        collect_vertices!(vertices, child)
    end
    return nothing
end


"""
    collect_constitutive(vertex)

XXXX Return the distinct [`ConstitutiveClosure`](@ref) bindings used anywhere beneath
`vertex`: through their outputs, or through the density an inertial force reads from them.
"""
function collect_constitutive(vertex::AbstractVertex)
    bindings = ConstitutiveClosure[]
    for subvertex in collect_vertices(vertex)
        # Several outputs of the same binding should only report it once.
        if subvertex isa ConstitutiveOutput
            push_unique!(bindings, subvertex.constitutive)
        elseif subvertex isa InertialForce && subvertex.density isa DensityParameter
            # A density parameter is not a vertex, but its binding is used all the same.
            push_unique!(bindings, subvertex.density.constitutive)
        end
    end
    return bindings
end


"""
    varied_fields(vertex)

XXXX Return the fields that the operators and kinematic vertices beneath `vertex` act on,
ignoring the motion fields of transforms (which enter the value but not the variation's
direction). These are the fields with respect to which `vertex` can be varied.
"""
function varied_fields(vertex::AbstractVertex)
    names = Symbol[]
    for subvertex in collect_vertices(vertex)
        if subvertex isa AbstractFieldOperator || subvertex isa AbstractKinematicVertex
            push_unique!(names, operand_field(subvertex))
        end
    end
    return names
end


"""
    referenced_fields(vertex)

XXXX Return every field name that `vertex` or any vertex beneath it refers to, whether
or not the
value depends on it (this is what the formulation verification checks for undeclared
fields).
"""
function referenced_fields(vertex::AbstractVertex)
    names = Symbol[]
    for subvertex in collect_vertices(vertex)
        # Operators and kinematic vertices name their field; transforms may name a motion.
        if subvertex isa AbstractFieldOperator || subvertex isa AbstractKinematicVertex
            push_unique!(names, operand_field(subvertex))
        elseif subvertex isa AbstractTransformVertex && subvertex.motion !== nothing
            push_unique!(names, subvertex.motion)
        end
    end
    return names
end


"""
    push_unique!(collection, item)

XXXX Append `item` to `collection` unless it is already there. Membership is tested
with `in`
(that is, `isequal`), which for the immutable vertices, traces and bindings of the graph
compares them by content.
"""
function push_unique!(collection::AbstractVector, item)
    # The collections here hold a handful of items, so a linear search is the clearest.
    if !(item in collection)
        push!(collection, item)
    end
    return nothing
end
