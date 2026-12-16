#=
YYYY
Output.

Results are written by evaluating (or projecting) fields and quadrature-point quantities
at output points, never by reshaping the solution vector node by node. That keeps output
correct for interpolations whose degrees of freedom are not nodal values.
=#


"""
    write_output(filename, compiled, solution, state)

XXXX Write the fields of `solution` and the quadrature-point quantities in `state` for
`compiled` to `filename` in VTK format.
"""
function write_output(filename::AbstractString, compiled::CompiledProblem, solution, state)
    # A field defined on part of the body (`Field`'s `on`) has no value off its domain, and
    # will be written there as `NaN` (which ParaView shows as missing), not as zero.
    not_yet_implemented("writing output")
    return nothing
end
