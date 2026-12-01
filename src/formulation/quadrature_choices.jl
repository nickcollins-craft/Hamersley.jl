#=
YYYY
Quadrature choices.

Quadrature belongs to a term, not to a cell: a mass term and a stiffness term on the same
cell need different rules (three points and one on a linear triangle), and so may two
boundary terms. Every term, and every natural condition (which passes it to its boundary
term), therefore says how it is integrated: automatically, at the degree read off its
integrand (see `quadrature_degrees.jl`), or at a degree the user gives. Hamersley speaks
of the polynomial degree a rule integrates exactly, and translates it to a Ferrite rule
per reference shape only at the end, since Ferrite's `order` is a degree on simplices but
a number of points per direction on hypercubes.
=#


"""
    AbstractQuadratureChoice

Supertype of the ways a term may choose its quadrature.
"""
abstract type AbstractQuadratureChoice end


"""
    AutomaticQuadrature()

XXXX Integrate a term at the degree of its integrand, read off the graph (see
[`automatic_degree`](@ref)). This is the default.
"""
struct AutomaticQuadrature <: AbstractQuadratureChoice end


"""
    QuadratureDegree(degree)

XXXX Integrate a term with the rule of each reference shape that is exact for polynomials of
degree `degree` (total degree on simplices, degree per direction on hypercubes). A degree
below the automatic one is reduced integration, which is honoured as given.

# Fields
- `degree::Int`: the degree, at least 0.
"""
struct QuadratureDegree <: AbstractQuadratureChoice
    degree::Int

    function QuadratureDegree(degree::Integer)
        if degree < 0
            throw(ArgumentError("a quadrature degree must be at least 0, got $degree"))
        end
        return new(Int(degree))
    end
end


"""
    quadrature_choice(choice)

XXXX Return `choice` as an [`AbstractQuadratureChoice`](@ref): an integer is shorthand for a
[`QuadratureDegree`](@ref), as plain numbers are for `Constant` values.
"""
quadrature_choice(choice::AbstractQuadratureChoice) = choice
quadrature_choice(degree::Integer) = QuadratureDegree(degree)

function quadrature_choice(choice)
    throw(
        ArgumentError(
            "quadrature must be a degree, got $(repr(choice)), please choose from: " *
                "AutomaticQuadrature(), QuadratureDegree(d), or an integer d",
        ),
    )
end


"""
    quadrature_label(choice)

XXXX Return a short description of `choice`, for messages and reports.
"""
quadrature_label(::AutomaticQuadrature) = "automatic"
quadrature_label(choice::QuadratureDegree) = "degree $(choice.degree)"
