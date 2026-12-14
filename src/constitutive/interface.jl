#=
YYYY
The constitutive law interface.

A constitutive law in Hamersley is a map from a named tuple of tagged inputs (kinematic
quantities, field values, their rates), the internal state at the start of the step and the
step itself to a named tuple of tagged outputs and a new internal state. The law declares
*what* it consumes and produces through quantity tags; a `ConstitutiveClosure` vertex in the
formulation (see `expressions/closures.jl`) says *which* vertices feed each input.

Three design decisions are fixed here, ahead of the numerics:

1. A law returns the tangent of its *time-discrete* update, taken with respect to the
   current-step inputs only, with the state at the start of the step and the step itself
   held fixed. Typically this is the algorithmic (consistent) tangent, but a law may return
   a different one (for example a secant or stabilised tangent) when that gives better
   global behaviour. The framework uses whichever tangent the law returns, without checking
   it against the outputs; the outputs alone determine the residual, and so the solution.
2. A law declares, per output, which inputs it depends on. This is what the global sparsity
   pattern and the off-diagonal blocks of a multiphysics tangent are built from. The tangent
   a law returns may be sparser than this declaration, but not denser. An output the
   declaration leaves out therefore depends on every input (declaring too much costs only
   sparsity, while declaring too little would silently drop tangent entries); only an
   explicit empty tuple says that an output depends on no input.
3. A law whose tangent is symmetric says so, so that the corresponding block of the global
   system can be treated as symmetric. This holds for any law deriving from a potential
   ``Ψ`` (whose tangent is a Hessian), but also for a law returning a symmetrised tangent.

Rates of inputs (``\dot{ε}``, ``\dot{T}``) are inputs like any other. The factor that
relates a rate to the current unknowns belongs to the time integrator, never to the law. A
law does integrate its own internal variables over the step (usually by backward Euler, in a
return mapping), whatever integrator the fields use: that keeps the material library
independent of the global scheme.

A law holds its material parameters as plain values, so that its update reads like the
paper. Parameters that vary through the body (a graded modulus, a density that depends on
depth) are given on the binding instead (see [`ConstitutiveClosure`](@ref)): the law
declares the parameters that may vary ([`constitutive_law_parameters`](@ref)), and at each
point the framework evaluates them and hands `constitutive_update` a copy of the law holding the
values there ([`with_parameters`](@ref)). A parameter is never differentiated: it does not
depend on the unknowns, so it changes the tangent's value but not its structure.

A law also holds the density of its material, when it is given, but never reads it in its
update: the inertial force ``ρ_0 a`` is the same for every material, so the framework builds
it ([`inertia`](@ref)) from the law's [`density`](@ref). The stiffness and the mass then
keep their own quadrature rules and their own caching, and a quasi-static problem needs no
acceleration. A law whose density evolves with its state (a porosity that plasticity
stores, say) computes it as an output of its own, which it names by
[`density_output`](@ref), and the inertial force reads that output instead.
=#


"""
    AbstractConstitutiveLaw

Supertype of constitutive laws. A concrete constitutive law implements
[`constitutive_law_inputs`](@ref), [`constitutive_law_outputs`](@ref) and
[`constitutive_update`](@ref), and may refine [`output_dependencies`](@ref),
[`is_affine`](@ref), [`tangent_is_symmetric`](@ref) and [`initial_state`](@ref).
"""
abstract type AbstractConstitutiveLaw end


"""
    constitutive_law_name(constitutive_law)

XXXX Return a `Symbol` naming `constitutive_law`, for messages and reports.
"""
constitutive_law_name(constitutive_law::AbstractConstitutiveLaw) =
    nameof(typeof(constitutive_law))


"""
    constitutive_law_inputs(constitutive_law)

XXXX Return a named tuple mapping each input slot of `constitutive_law` to the quantity tag
it expects: a tag, which the bound vertex must carry exactly, or an abstract tag type (such
as `AbstractFieldValue{ScalarField}`), which accepts every tag of that type. See
[`tag_matches`](@ref).
"""
function constitutive_law_inputs end


"""
    constitutive_law_outputs(onstitutive_law)

XXXX Return a named tuple mapping each output of `constitutive_law` to the quantity tag it produces.
"""
function constitutive_law_outputs end


"""
    output_dependencies(constitutive_law)

XXXX Return a named tuple mapping each output of `constitutive_law` to a tuple of the input
slots it depends on. By default every output depends on every input; a constitutive_law
overrides this to expose structural zeros in its tangent.

An override need not mention every output: one it leaves out depends on every input, and
`()` declares an output that depends on no input. Consumers read the declaration through
[`declared_dependencies`](@ref), which applies that rule.
"""
function output_dependencies(constitutive_law::AbstractConstitutiveLaw)
    # Every output depends on every input unless the constitutive_law says otherwise.
    input_names = keys(constitutive_law_inputs(constitutive_law))
    output_names = keys(constitutive_law_outputs(constitutive_law))
    dependencies = NamedTuple{output_names}(map(_ -> input_names, output_names))
    return dependencies
end


"""
    declared_dependencies(constitutive_law, output_name)

XXXX Return a tuple of the input slots that the output `output_name` of `constitutive_law`
depends on.

An output that [`output_dependencies`](@ref) leaves out depends on every input, so that a
forgotten entry costs sparsity rather than correctness (the tangent a constitutive_law
returns may be sparser than its declaration, but never denser). Only an explicit empty tuple
declares an output that depends on no input.
"""
function declared_dependencies(
    constitutive_law::AbstractConstitutiveLaw,
    output_name::Symbol
)
    # An explicit declaration, even an empty one, is taken at its word.
    dependencies = output_dependencies(constitutive_law)
    if haskey(dependencies, output_name)
        return Tuple(dependencies[output_name])
    end

    # A missing one falls back to the conservative default: every input.
    all_inputs = Tuple(keys(constitutive_law_inputs(constitutive_law)))
    return all_inputs
end


"""
    is_affine(constitutive_law)

XXXX Return `true` when every output of `constitutive_law` is an affine function of its
current-step inputs whose slope (the tangent) depends only on the material parameters and
the time step, never on the inputs or the internal state. Constitutive Laws are assumed
nonlinear unless they say otherwise.

The old internal state may enter the constant part. Linear Maxwell viscoelasticity under
backward Euler,

```math
σ_{n+1} = \\frac{τ}{τ + Δt} \\left( σ_n + C : (ε_{n+1} - ε_n) \\right),
```

is affine: its slope ``τ C/(τ + Δt)`` changes only with ``Δt``, which the
[`FactorisationKey`](@ref) records. A constitutive law whose tangent depends on its state
(damage, ageing, or a state-dependent viscosity) is not, even though it is affine in its
inputs at any one state: a cached factorisation would go stale as the state evolves, and the
key does not see the state. Nonlinear viscosity (a Norton powerlaw, say) is not affine
either.
"""
is_affine(::AbstractConstitutiveLaw) = false


"""
    tangent_depends_on_step(constitutive_law)

XXXX Return `true` when the tangent of the affine constitutive law `constitutive_law` may
change with the step length (the slope ``τ C/(τ + Δt)`` of a Maxwell model under backward
Euler, say). A cached piece of the tangent holding such a constitutive law is rebuilt
whenever the step length changes. The default is `true`, so that a constitutivelaw that does
not say costs a reassembly and never a stale tangent. The factors of rates are taken out of
cached pieces, so a constitutive law whose slope does not depend on the step returns `false`
even when its inputs are rates (a density, a viscosity).
"""
tangent_depends_on_step(::AbstractConstitutiveLaw) = true


"""
    tangent_is_symmetric(constitutive_law)

XXXX Return `true` when the tangent that `constitutive_law` returns is symmetric, in the
sense that each block differentiating an output with respect to its work-conjugate input
(such as ``∂σ/∂ε`` or ``∂P/∂F``) has major symmetry. This holds for any constitutive law
deriving from a potential ``Ψ``, whose tangent is a Hessian, and for any constituvive law
returning a symmetrised tangent. Blocks between an output and a non-conjugate input are not
covered. Constitutive Laws are assumed to have non-symmetric tangents unless they say
otherwise.
"""
tangent_is_symmetric(::AbstractConstitutiveLaw) = false


"""
    initial_state(constitutive_law)

XXXX Return the initial internal state of `constitutive_law` at a quadrature point, or
`nothing` for constitutive laws without internal variables.
"""
initial_state(::AbstractConstitutiveLaw) = nothing


"""
    constitutive_law_parameters(constitutive_law)

XXXX Return a named tuple of the material parameters of `constitutive_law` that may vary
through the body, under their public (ASCII) names, with the values `constitutive_law`
holds: for example `(bulk_modulus = constitutive_law.K, shear_modulus =
constitutive_law.G)`. These are the names a binding may give a [`SpatiallyVarying`](@ref)
(or other) value for. By default a constitutive law declares none, so no parameter of it can
vary.
"""
constitutive_law_parameters(::AbstractConstitutiveLaw) = NamedTuple()


"""
    parameter_dependencies(constitutive_law)

XXXX Return a named tuple mapping each output of `constitutive_law` to a tuple of the names
of the parameters (see [`constitutive_law_parameters`](@ref)) that it depends on. The
automatic quadrature reads it, so that a parameter that varies through the body raises the
degree of only the outputs that it multiplies.

By default every output depends on every parameter except `density`, which no law reads in
its update: the inertial force reads it (see [`inertia`](@ref)), so that a density that
varies through the body raises the degree of the mass alone. A law whose own outputs read
its density (one that computes an evolving density from it, named by
[`density_output`](@ref)) adds a method.
"""
function parameter_dependencies(constitutive_law::AbstractConstitutiveLaw)
    # Every parameter other than the density feeds every output.
    names = Tuple(
        name for name in keys(constitutive_law_parameters(constitutive_law)) if
        name !== :density
    )
    output_names = keys(constitutive_law_outputs(constitutive_law))
    dependencies = NamedTuple{output_names}(map(_ -> names, output_names))
    return dependencies
end


"""
    declared_parameter_dependencies(constitutive_law, output_name)

XXXX Return a tuple of the names of the parameters that the output `output_name` of
`constitutive_law` depends on. An output that [`parameter_dependencies`](@ref) leaves out
depends on every parameter, as for [`declared_dependencies`](@ref): a forgotten entry then
costs a quadrature point or a reassembly, and never a wrong integral or a stale tangent.
"""
function declared_parameter_dependencies(
    constitutive_law::AbstractConstitutiveLaw,
    output_name::Symbol,
)
    # An explicit declaration, even an empty one, is taken at its word.
    dependencies = parameter_dependencies(constitutive_law)
    if haskey(dependencies, output_name)
        return Tuple(dependencies[output_name])
    end

    # A missing one falls back to the conservative default: every parameter.
    return Tuple(keys(constitutive_law_parameters(constitutive_law)))
end


"""
    density(constitutive_law)

XXXX Return the density per unit reference volume ``ρ_0`` that `constitutive_law` holds, or
`nothing` when it holds none. The law never reads it in its update; the inertial force does
(see [`inertia`](@ref)). Laws without a density need not add a method.
"""
density(::AbstractConstitutiveLaw) = nothing


"""
    density_output(constitutive_law)

XXXX Return the name of the output of `constitutive_law` that carries its current density
per unit reference volume (a scalar, tagged `ReferenceVolumeDensity(ScalarField())`), or
`nothing` when its density does not evolve. A law whose density follows its state or its
inputs (a porosity that plasticity stores, say) names the output here, and
[`inertia`](@ref) then reads it in place of the parameter [`density`](@ref). A law whose
density is a fixed parameter must not name one: the inertial force would then no longer be
affine, and the mass would be rebuilt at every iteration.
"""
density_output(::AbstractConstitutiveLaw) = nothing


"""
    with_parameters(constitutive_law, values)

XXXX Return a copy of `constitutive_law` with the parameters named in the named tuple
`values` replaced, and every other parameter as `constitutive_law` holds it. The values are
converted to the types of the ones they replace, so that the copy has the type of
`constitutive_law` and the kernels that evaluate it stay type-stable.

By default the copy is built with the constituive law's keyword constructor, called with the
names of [`constitutive_law_parameters`](@ref), which is the convention of the library's
constituive laws (`NeoHookean(; shear_modulus, first_lame_parameter)`). A constitutive law
whose constructor differs adds a method.
"""
function with_parameters(constitutive_law::AbstractConstitutiveLaw, values::NamedTuple)
    # We convert each value to the type of the parameter it replaces.
    current = constitutive_law_parameters(constitutive_law)
    converted = map(keys(values)) do name
        convert(typeof(current[name]), values[name])
    end
    merged = merge(current, NamedTuple{keys(values)}(converted))

    # The keyword constructor is the one the type's name refers to.
    constructor = Base.typename(typeof(constitutive_law)).wrapper
    return constructor(; merged...)
end


"""
    constitutive_law_state(constitutive_law)

XXXX Return a named tuple mapping each internal state variable of `constitutive_law` that
other vertices may read (through [`StateOf`](@ref)) to its quantity tag. By default a law
exposes none of its state; a law whose state is averaged by a nonlocal model (the plastic
strain of nonlocal plasticity, say) declares it here.
"""
constitutive_law_state(::AbstractConstitutiveLaw) = NamedTuple()


"""
    constitutive_update(constitutive_law, inputs, state_n, step)

XXXX Evaluate the time-discrete update of `constitutive_law` over `step`.

# Arguments
- `constitutive_law`: the constitutive law, holding its material parameters.
- `inputs`: a named tuple with one value per input slot of `constitutive_law`, at the end of
  the step (the current iterate).
- `state_n`: the converged internal state at the start of the step, ``t_n``. It is never the
  state of the previous iteration: a constitutive law is evaluated afresh from ``t_n`` at
  every iteration, so that its update is a function of the current inputs alone.
- `step`: the [`TimeStep`](@ref); a constitutive law reads its length as `step.Δt`, and its
  start as `step.t_n` when its parameters depend on time.

# Returns
A tuple `(outputs, tangents, state_new)`, where `outputs` has one value per output of the
law, `tangents` holds the derivative of each output with respect to each input it depends
on, and `state_new` is the updated internal state. The tangents are typically the
algorithmic (consistent) tangent of the update, but a constitutive law may return a
different one; the framework uses them as given.
"""
function constitutive_update(
    constitutive_law::AbstractConstitutiveLaw,
    inputs,
    state_n,
    step
)
    # The fallback leaves `step` untyped, so that a law's own method, typed or not, is never
    # ambiguous with it; the framework always passes a TimeStep.
    not_yet_implemented(
        "constitutive_update for $(constitutive_law_name(constitutive_law)) with a TimeStep"
    )
    return nothing
end
