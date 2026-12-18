#=
YYYY
Hamersley: finite elements for higher-order and multiphysics solid mechanics, built on
Ferrite.

The package is organised in layers, each of which only uses the ones above it:

- `core/`: the vocabulary (configurations, kinematic assumptions, quantity tags, traces,
  regions and prescribed values);
- `constitutive/`: the constitutive law interface and the material library;
- `expressions/`: the dataflow graph of a formulation (fields, operators, kinematics,
  pull-backs, constitutive bindings);
- `formulation/`: weak terms, equations, boundary conditions, problems and the formulation
verification;
- `discretisation/`: interpolations, grids, degrees of freedom, quadrature and the
  neighbour lists of nonlocal averages;
- `state/` and `time/`: internal state and time integration;
- `compile/`: the single step from a formulation to type-stable element kernels;
- `assembly/` and `solvers/`: element kernels, global assembly and solution strategies;
- `io/`: output;
- `meshing/`: the `Meshing` submodule, the only place that loads Gmsh.

The architecture is described in full in `docs/src/architecture.md`.
=#


module Hamersley

using Ferrite: Ferrite, Lagrange
using LinearAlgebra
using SparseArrays
using Tensors

# The vocabulary: errors, configurations, kinematic assumptions, dimensional reductions,
# quantity tags, traces, regions and prescribed values.
include("core/errors.jl")
include("core/configurations.jl")
include("core/kinematic_assumptions.jl")
include("core/reductions.jl")
include("core/sign_conventions.jl")
include("core/field_shapes.jl")
include("core/quantities.jl")
include("core/traces.jl")
include("core/frames.jl")
include("core/regions.jl")
include("core/prescriptions.jl")

# Time steps and integrators: laws are told the step they integrate over, and problems
# assign integrators to their fields.
include("time/steps.jl")
include("time/integrators.jl")

# Constitutive laws only refer to quantity tags and time steps, so they come before the
# graph.
include("constitutive/interface.jl")
include("constitutive/placeholder.jl")
include("constitutive/local_solve.jl")
include("constitutive/library/isotropic_linear_elasticity.jl")
include("constitutive/library/neo_hookean.jl")

# The dataflow graph of a formulation.
include("expressions/fields.jl")
include("expressions/vertices.jl")
include("expressions/kinematics.jl")
include("expressions/transforms.jl")
include("expressions/kinematic_maps.jl")
include("expressions/nonlocal.jl")
include("expressions/closures.jl")
include("expressions/inertia.jl")
include("expressions/boundary_vertices.jl")
include("expressions/traversal.jl")

# Weak forms, problems and the formulation verification.
include("formulation/quadrature_choices.jl")
include("formulation/terms.jl")
include("formulation/equations.jl")
include("formulation/boundary_conditions.jl")
include("formulation/schedules.jl")
include("formulation/templates.jl")
include("formulation/problems.jl")
include("formulation/condition_terms.jl")
include("formulation/trace_derivation.jl")
include("formulation/quadrature_degrees.jl")
include("formulation/history.jl")
include("formulation/verification.jl")

# Discretisation.
include("discretisation/interpolations.jl")
include("discretisation/grids.jl")
include("discretisation/dofs.jl")
include("discretisation/constraints.jl")
include("discretisation/quadrature.jl")
include("discretisation/integration_groups.jl")
include("discretisation/nonlocal.jl")

# Internal state.
include("state/step_state.jl")
include("state/boundary_state.jl")

# Compilation, assembly and solution.
include("compile/linearity.jl")
include("compile/coupling.jl")
include("compile/compile.jl")
include("assembly/evaluation.jl")
include("assembly/lifting.jl")
include("assembly/kernels.jl")
include("assembly/schedule.jl")
include("assembly/assemble.jl")
include("solvers/newton.jl")
include("solvers/linear.jl")
include("io/output.jl")

# Meshing is a submodule, so that Gmsh is only ever loaded inside it.
include("meshing/Meshing.jl")
using .Meshing: read_mesh

include("exports.jl")

end
