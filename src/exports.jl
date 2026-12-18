#=
YYYY
The public interface of Hamersley.

Only names a user types to build and run a problem are exported. Internals (traversal
helpers, formulation verification rules, transformation tables) stay reachable as
`Hamersley.name`.
=#


# Errors.
export NotYetImplemented

# Configurations and measures.
export ReferenceConfiguration, CurrentConfiguration, IntermediateConfiguration
export ReferenceVolume, CurrentVolume, ReferenceBoundary, CurrentBoundary
export ReferenceInterface

# Kinematic assumptions, dimensional reductions and sign conventions.
export SmallStrain, FiniteStrain
export NoReduction, PlaneStrain, Axisymmetric, UniaxialStrain
export TensionPositive, CompressionPositive

# Field shapes.
export ScalarField, VectorField, SymmetricTensorField, TensorField

# Quantity tags.
export AbstractQuantity, AbstractFieldValue, AbstractMotion
export FieldValue, Temperature, Pressure, MicroRotation
export Displacement, Velocity, Acceleration
export MaterialGradient, SpatialGradient, MaterialDivergence, MaterialSecondGradient
export DeformationGradientTensor, GreenLagrangeStrainTensor, InfinitesimalStrainTensor
export JacobianDeterminant, CosseratStrainTensor, WrynessTensor
export CauchyStress, KirchhoffStress, FirstPiolaStress, SecondPiolaStress, HyperStress
export CosseratStress, CoupleStress
export MaterialFlux, SpatialFlux, ReferenceVolumeDensity, SpatialVolumeDensity
export ReferenceTraction, SpatialTraction, DoubleForce, EdgeForce
export ReferenceNormalFlux, SpatialNormalFlux, BoundaryPressure
export ReferencePressure, SpatialPressure
export RateOf

# Traces, regions and prescribed values.
export ValueTrace, NormalGradientTrace, NormalComponentTrace, TangentialComponentTrace
export EdgeValueTrace
export FacetSet, EdgeSet, VertexSet, Normal, Tangential, FrameComponents
export AutomaticFrame, ReferenceAxisFrame, CylindricalFrame, PrescribedFrame
export Constant, Prescribed, SpatiallyVarying, Tabulated, Robin, NormalTangential
export Hold, PrescribedRate

# Constitutive laws.
export PlaceholderConstitutiveLaw, IsotropicLinearElasticity, NeoHookean

# Fields and the graph. `Lagrange` is Ferrite's own family, re-exported for convenience.
export Field, Lagrange
export Value, ReferenceGradient, Divergence, SecondGradient, Variation, Rate, Previous
export DeformationGradient, GreenLagrangeStrain, InfinitesimalStrain, VolumeRatio
export KinematicRelation, KinematicMap
export NonlocalAverage, BellKernel, GaussianKernel, Renormalised, Truncated, StateOf
export PullBack, PushForward
export ConstitutiveClosure, output, inertia

# Formulation.
export Term, Equation, split_by_test_field, EssentialBC, NaturalBC, Problem
export PeriodicBC, MacroGradient
export AutomaticQuadrature, QuadratureDegree
export Phase, Schedule, AtTime, Never, Release
export verification, passed, explain

# Time integration and solution strategies.
export QuasiStatic, BackwardEuler, Newmark, TimeStep
export NewtonStrategy, CachedFactorisationStrategy, FullTangent, BlockDiagonalTangent
export NonlocalTangent, LocalTangent

# Compilation and meshing.
export compile, Meshing, read_mesh
