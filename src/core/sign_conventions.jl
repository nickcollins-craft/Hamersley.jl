#=
YYYY
Sign conventions.

A problem declares whether tension or compression is positive. The choice is a choice of
normal: every normal quantity that the user gives or reads (a normal traction, a normal
flux, a normal displacement) is measured along the outward normal under `TensionPositive`,
and along the inward normal under `CompressionPositive`. Through ``t = σ N`` the same
choice makes stresses and strains positive in tension or in compression, so one setting
governs both the bulk and the boundary.

Only normal components flip. Vectors given on the global axes and tangential components
mean the same under both conventions, and quantities whose name fixes their sign (every
pressure) are compressive positive under both.

Internally nothing depends on the convention: the residual, the laws and the libraries
underneath are tension positive with outward normals. The convention is applied where user
input enters and where results leave, through [`normal_sign`](@ref), which is the only
place it becomes a number. The design is in `dev/boundary_conditions.md` (Sign
conventions), and the plan for building it in `dev/sign_conventions.md`.
=#


"""
    AbstractSignConvention

XXXX Supertype of the sign conventions a [`Problem`](@ref) may declare.
"""
abstract type AbstractSignConvention end


"""
    TensionPositive()

XXXX Tension is positive: normal quantities are measured along the outward normal ``N``. A
normal traction is positive when it pulls the face outwards, a normal flux when it leaves
the body, and stresses and strains are positive in tension. This is the convention of
continuum mechanics and of the internal representation, and the default of every
[`Problem`](@ref).
"""
struct TensionPositive <: AbstractSignConvention end


"""
    CompressionPositive()

XXXX Compression is positive: normal quantities are measured along the inward normal
``-N``. A normal traction is positive when it pushes the face inwards, a normal flux when
it enters the body, and stresses and strains are positive in compression, as is usual in
much of geomechanics. A pressure and a normal traction are then the same number.
"""
struct CompressionPositive <: AbstractSignConvention end


"""
    normal_sign(convention)

XXXX Return the sign ``s`` of the normal along which `convention` measures normal
quantities, relative to the outward normal ``N`` of the internal representation: ``+1``
for [`TensionPositive`](@ref) and ``-1`` for [`CompressionPositive`](@ref). A normal value
``v`` given by the user stands for ``s \\, v`` internally, and an internal stress ``σ`` is
reported as ``s \\, σ``.
"""
normal_sign(::TensionPositive) = 1
normal_sign(::CompressionPositive) = -1


"""
    convention_label(convention)

XXXX Return how messages refer to `convention`, as it is written in a problem.
"""
convention_label(convention::AbstractSignConvention) = "$(nameof(typeof(convention)))()"
