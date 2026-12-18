#=
YYYY
The Hamersley test suite.

Code-quality checks (Aqua and JET) come first, then the structural tests, grouped in
folders that mirror the package's subsystems and run from the core vocabulary out to
global assembly. The problems and helpers that several files share are defined once, in
`shared/`, and included before any test file (so no test file depends on another).

End-to-end tests (full solves checked against analytical solutions or convergence rates)
will live in `end_to_end/`, once the first of them exists.
=#


using Hamersley
using Ferrite: Ferrite
using Test
using Aqua
using JET


include("shared/test_problems.jl")
include("shared/test_helpers.jl")


@testset "Hamersley.jl" begin
    @testset "Code quality (Aqua.jl)" begin
        Aqua.test_all(Hamersley)
    end
    @testset "Code linting (JET.jl)" begin
        JET.test_package(Hamersley; target_modules = (Hamersley,))
    end

    # The core vocabulary, the dataflow graph and the constitutive law interface.
    @testset "Core" begin
        include("core/core_tests.jl")
        include("core/expression_tests.jl")
        include("core/material_interface_tests.jl")
    end

    # Formulations and their verification: traces, boundary conditions, kinematic maps,
    # linearity and coupling, history, and the choice of quadrature.
    @testset "Formulation" begin
        include("formulation/formulation_tests.jl")
        include("formulation/trace_tests.jl")
        include("formulation/boundary_condition_tests.jl")
        include("formulation/kinematic_map_tests.jl")
        include("formulation/linearity_coupling_tests.jl")
        include("formulation/history_tests.jl")
        include("formulation/quadrature_tests.jl")
    end

    # Time integrators, the rate factors they supply, and time steps.
    @testset "Time" begin
        include("time/integrator_tests.jl")
    end

    # Discretisation on a grid: interpolations, nonlocal averages, integration groups,
    # fields defined on part of the body, and the degrees of freedom and state of a step.
    @testset "Discretisation" begin
        include("discretisation/interpolation_tests.jl")
        include("discretisation/nonlocal_tests.jl")
        include("discretisation/integration_group_tests.jl")
        include("discretisation/restricted_field_tests.jl")
        include("discretisation/constraint_tests.jl")
        include("discretisation/step_state_tests.jl")
    end

    # Element kernels, the global assembly that scatters them, and the dimensional
    # reductions that lift them into three dimensions.
    @testset "Assembly" begin
        include("assembly/kernel_tests.jl")
        include("assembly/assembly_tests.jl")
        include("assembly/reduction_tests.jl")
    end
end
