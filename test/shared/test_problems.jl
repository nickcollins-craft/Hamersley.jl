#=
YYYY
Shared test problems.

Small formulations used across several test files: small-strain linear elasticity;
finite-strain thermo-mechanics with a spatial (Fourier) heat flux that is pulled back; and
thermo-viscoelasticity whose law reads rates and previous values, for the time
integration and history tests; elastoplasticity with inertia, for the quadrature and
integration group tests; and integral-type nonlocal plasticity, which averages its own
lagged state. It also holds `elastic_problem`, a single-field displacement problem built
from a chosen flux and test quantity, for the kernel and global assembly tests. The
displacement problems are written in plane strain, the reduction of the two-dimensional
grids most tests use, unless they are given another. Last, `partly_porous_problem` couples
a displacement defined everywhere to a pore pressure defined on the cell set `porous` of
`porous_grid` alone, for the tests of fields defined on part of the body.
=#


"""
    small_strain_elasticity(; linear = nothing, reduction = PlaneStrain())

XXXX Small-strain linear elasticity, ``∫ σ : δε \\, \\mathrm{d}v_0``, clamped on `left` and
loaded by a traction on `right`, on a plane mesh under `reduction`.
"""
function small_strain_elasticity(;
    linear=nothing,
    reduction=PlaneStrain(),
    sign_convention=TensionPositive(),
)
    u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
    elasticity = ConstitutiveClosure(
        IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0),
        (ε=InfinitesimalStrain(:u),),
    )
    momentum = Equation(
        :momentum,
        :u,
        Term(Variation(InfinitesimalStrain(:u)), output(elasticity, :σ), ReferenceVolume()),
    )
    problem = Problem(;
        fields=(u,),
        equations=(momentum,),
        boundary_conditions=(
            EssentialBC(:u; on=:left, value=(0.0, 0.0)),
            NaturalBC(:u; on=:right, quantity=ReferenceTraction(), value=(1.0, 0.0)),
        ),
        kinematics=SmallStrain(),
        reduction=reduction,
        sign_convention=sign_convention,
        linear=linear,
    )
    return problem
end


"""
    finite_strain_thermomechanics(; traction = ReferenceTraction())

XXXX Finite-strain thermo-mechanics: ``∫ P(F, T) : δF \\, \\mathrm{d}v_0`` for momentum, and
``∫ (J F^{-1} q) \\cdot ∇_0 δT \\, \\mathrm{d}v_0`` for heat, with ``q`` given by a spatial
Fourier law in ``∇_x T = F^{-T} ∇_0 T``.
"""
function finite_strain_thermomechanics(; traction=ReferenceTraction())
    u = Field(:u, VectorField(), Lagrange, 2; represents=Displacement())
    T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
    F = DeformationGradient(:u)

    # The mechanical law depends on both F and T, so momentum couples to temperature.
    mechanics = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :thermo_hyperelastic;
            inputs=(F=DeformationGradientTensor(), T=Temperature()),
            outputs=(P=FirstPiolaStress(),),
        ),
        (F=F, T=Value(:T)),
    )

    # The Fourier law is spatial, so its input is pushed forward and its output pulled back.
    fourier = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :fourier;
            inputs=(g=SpatialGradient(Temperature()),),
            outputs=(q=SpatialFlux(),),
        ),
        (g=PushForward(ReferenceGradient(:T)),),
    )

    problem = Problem(;
        fields=(u, T),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(
                    Variation(F),
                    output(mechanics, :P),
                    ReferenceVolume(),
                ),
            ),
            Equation(
                :heat,
                :T,
                Term(
                    Variation(ReferenceGradient(:T)),
                    PullBack(output(fourier, :q)),
                    ReferenceVolume(),
                ),
            ),
        ),
        boundary_conditions=(
            NaturalBC(:u; on=:right, quantity=traction, value=(1.0, 0.0)),
            EssentialBC(:T; on=:left, value=293.15),
        ),
        kinematics=FiniteStrain(motion=:u),
        reduction=PlaneStrain(),
    )
    return problem
end


"""
    thermoviscous_problem(inputs; time_integration = (;), kinematics = SmallStrain())

XXXX Thermo-viscoelasticity whose mechanical law reads the strain and the further inputs
`inputs` (a named tuple of vertices: rates and previous values of
`InfinitesimalStrain(:u)`, `Value(:T)` or `THERMAL_STRAIN`, a strain that depends on both
fields), each tagged as its vertex is. Heat is conducted by a Fourier law. Under
`FiniteStrain` the pairing of the momentum term is wrong, so such a problem is only used
for what does not depend on it.
"""
function thermoviscous_problem(
    inputs::NamedTuple;
    time_integration::NamedTuple=(;),
    kinematics::Hamersley.AbstractKinematicAssumption=SmallStrain(),
)
    u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
    T = Field(:T, ScalarField(), Lagrange, 1; represents=Temperature())
    ε = InfinitesimalStrain(:u)

    # Each further input enters the mechanical law carrying its own tag.
    input_tags = map(vertex -> Hamersley.quantity(vertex, (u, T)), inputs)
    mechanics = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :thermo_viscous;
            inputs=merge((ε=InfinitesimalStrainTensor(),), input_tags),
            outputs=(σ=CauchyStress(),),
        ),
        merge((ε=ε,), inputs),
    )
    fourier = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :fourier;
            inputs=(g=SpatialGradient(Temperature()),),
            outputs=(q=SpatialFlux(),),
        ),
        (g=PushForward(ReferenceGradient(:T)),),
    )

    problem = Problem(;
        fields=(u, T),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(Variation(ε), output(mechanics, :σ), ReferenceVolume()),
            ),
            Equation(
                :heat,
                :T,
                Term(
                    Variation(ReferenceGradient(:T)),
                    PullBack(output(fourier, :q)),
                    ReferenceVolume(),
                ),
            ),
        ),
        boundary_conditions=(
            EssentialBC(:u; on=:left, value=(0.0, 0.0)),
            EssentialBC(:T; on=:left, value=293.15),
        ),
        kinematics=kinematics,
        reduction=PlaneStrain(),
        time_integration=time_integration,
    )
    return problem
end


# A strain that depends on both the displacement and the temperature.
const THERMAL_STRAIN = output(
    ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :thermal_strain;
            inputs=(ε=InfinitesimalStrainTensor(), T=Temperature()),
            outputs=(ε_th=InfinitesimalStrainTensor(),),
        ),
        (ε=InfinitesimalStrain(:u), T=Value(:T)),
    ),
    :ε_th,
)


"""
    inertial_plasticity(; stiffness_quadrature = AutomaticQuadrature(), stateful = true)

XXXX Small-strain elastoplasticity with inertia, on linear elements: a plastic law with
state
(when `stateful`) giving the stress and a porosity, and an inertial force whose density
reads that porosity and the acceleration. The stiffness is integrated with
`stiffness_quadrature`, the inertia automatically.
"""
function inertial_plasticity(; stiffness_quadrature=AutomaticQuadrature(), stateful=true)
    u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
    ε = InfinitesimalStrain(:u)
    acceleration = Rate(Value(:u); order=2)
    plastic = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :plastic;
            inputs=(ε=InfinitesimalStrainTensor(),),
            outputs=(σ=CauchyStress(), n=FieldValue(ScalarField())),
            initial_state=stateful ? (ε_p=zeros(6), n=0.3) : nothing,
        ),
        (ε=ε,),
    )
    inertia = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            :inertia;
            inputs=(n=FieldValue(ScalarField()), a=Hamersley.quantity(acceleration, (u,))),
            outputs=(f=ReferenceVolumeDensity(VectorField()),),
        ),
        (n=output(plastic, :n), a=acceleration),
    )
    problem = Problem(;
        fields=(u,),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(
                    Variation(ε),
                    output(plastic, :σ),
                    ReferenceVolume();
                    quadrature=stiffness_quadrature,
                ),
                Term(Variation(Value(:u)), output(inertia, :f), ReferenceVolume()),
            ),
        ),
        boundary_conditions=(EssentialBC(:u; on=:left, value=(0.0, 0.0)),),
        kinematics=SmallStrain(),
        reduction=PlaneStrain(),
        time_integration=(u=Newmark(beta=1/4, gamma=1/2),),
    )
    return problem
end


# A scalar equivalent strain, the usual averaged quantity of nonlocal damage.
struct EquivalentStrain <: Hamersley.AbstractKinematicQuantity end
Hamersley.quantity_configuration(::EquivalentStrain) = ReferenceConfiguration()


"""
    nonlocal_plasticity(; state = StateOf(:plasticity, :κ; quantity = EquivalentStrain()),
                         state_quantities = (κ = EquivalentStrain(),),
                         initial_state = (κ = 0.0,), name = :plasticity, averaged = true)

XXXX Integral-type nonlocal plasticity: the yield function reads the average of the plastic
strain κ, which the same law's return mapping produces, through the lagged state.
"""
function nonlocal_plasticity(;
    state=StateOf(:plasticity, :κ; quantity=EquivalentStrain()),
    state_quantities=(κ=EquivalentStrain(),),
    initial_state=(κ=0.0,),
    name=:plasticity,
    averaged=true,
)
    u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
    ε = InfinitesimalStrain(:u)
    κ̃ = averaged ? NonlocalAverage(state; kernel=BellKernel(0.5)) : state
    plasticity = ConstitutiveClosure(
        PlaceholderConstitutiveLaw(
            name;
            inputs=(ε=InfinitesimalStrainTensor(), κ̃=EquivalentStrain()),
            outputs=(σ=CauchyStress(),),
            initial_state=initial_state,
            state_quantities=state_quantities,
        ),
        (ε=ε, κ̃=κ̃),
    )
    problem = Problem(;
        fields=(u,),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(Variation(ε), output(plasticity, :σ), ReferenceVolume()),
            ),
        ),
        boundary_conditions=(EssentialBC(:u; on=:left, value=(0.0, 0.0)),),
        kinematics=SmallStrain(),
        reduction=PlaneStrain(),
    )
    return problem
end


"""
    elastic_problem(; flux, test, extra_terms = (), boundary_conditions = (),
                    schedule = nothing, kinematics = SmallStrain(),
                    reduction = PlaneStrain(), time_integration = (;))

XXXX A single-field displacement problem on linear elements whose momentum equation pairs
`test` with `flux`, plus `extra_terms`. Its boundary conditions are `boundary_conditions`,
or the phases of `schedule` when one is given.
"""
function elastic_problem(;
    flux,
    test,
    extra_terms=(),
    boundary_conditions=(),
    schedule=nothing,
    kinematics=SmallStrain(),
    reduction=PlaneStrain(),
    sign_convention=TensionPositive(),
    time_integration=(;),
    order=1,
)
    u = Field(:u, VectorField(), Lagrange, order; represents=Displacement())
    return Problem(;
        fields=(u,),
        equations=(
            Equation(
                :momentum,
                :u,
                Term(Variation(test), flux, ReferenceVolume()),
                extra_terms...,
            ),
        ),
        boundary_conditions=schedule === nothing ? boundary_conditions : nothing,
        schedule=schedule,
        kinematics=kinematics,
        reduction=reduction,
        sign_convention=sign_convention,
        time_integration=time_integration,
    )
end


"""
    porous_grid(; cell = Ferrite.Quadrilateral)

XXXX A grid of 4 × 2 cells of type `cell` over ``[-1, 1]^2``, with the cell set `porous`
(the left half, ``X_1 ≤ 0``) and `inclusions` (the right half, ``X_1 ≥ 0``), alongside
Ferrite's facet sets `left`, `right`, `bottom` and `top`. The nodes on ``X_1 = 0`` are
shared by both halves.
"""
function porous_grid(; cell=Ferrite.Quadrilateral)
    grid = Ferrite.generate_grid(cell, (4, 2))
    Ferrite.addcellset!(grid, "porous", X -> X[1] ≤ 1e-12)
    Ferrite.addcellset!(grid, "inclusions", X -> X[1] ≥ -1e-12)
    return grid
end


"""
    partly_porous_problem(; pressure_on = :porous, storage_on = :porous,
                          coupling_on = :porous, kinematics = SmallStrain(),
                          boundary_conditions = ())

XXXX A Biot-type problem whose displacement `u` is defined everywhere and whose pore
pressure `p` is defined only on the cell set `pressure_on` (or everywhere, for
`nothing`). Momentum is linear elasticity everywhere plus the coupling
``∫ p \\, ∇ \\cdot δu \\, \\mathrm{d}v_0`` on `coupling_on`; the pressure equation pairs a
storage ``∫ p \\, δp \\, \\mathrm{d}v_0`` on `storage_on` with the coupling
``∫ (∇ \\cdot u) \\, δp \\, \\mathrm{d}v_0`` on `coupling_on`. Each `*_on` may be `nothing`
for a term written without `on`, so that the verification can be tested.
"""
function partly_porous_problem(;
    pressure_on=:porous,
    storage_on=:porous,
    coupling_on=:porous,
    kinematics=SmallStrain(),
    boundary_conditions=(),
)
    u = Field(:u, VectorField(), Lagrange, 1; represents=Displacement())
    p = Field(:p, ScalarField(), Lagrange, 1; represents=Pressure(), on=pressure_on)
    elasticity = ConstitutiveClosure(
        IsotropicLinearElasticity(bulk_modulus=1.0, shear_modulus=1.0),
        (ε=InfinitesimalStrain(:u),),
    )
    ε = InfinitesimalStrain(:u)
    momentum = Equation(
        :momentum,
        :u,
        Term(Variation(ε), output(elasticity, :σ), ReferenceVolume()),
        Term(Variation(Divergence(:u)), Value(:p), ReferenceVolume(); on=coupling_on),
    )
    pressure = Equation(
        :pressure,
        :p,
        Term(Variation(Value(:p)), Value(:p), ReferenceVolume(); on=storage_on),
        Term(Variation(Value(:p)), Divergence(:u), ReferenceVolume(); on=coupling_on),
    )
    return Problem(;
        fields=(u, p),
        equations=(momentum, pressure),
        boundary_conditions=boundary_conditions,
        kinematics=kinematics,
        reduction=PlaneStrain(),
    )
end
