#=
YYYY
Shared test helpers.

Functions that several test files use: reading the messages of a verification report, and
setting up, assembling and differentiating the element kernels of a problem on a grid
(used by both the kernel and the global assembly tests).
=#

# ---------------------------------------------------------------------------------------- #
# --------------------------------- Verification reports --------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    has_issue(report, fragment)

XXXX Return `true` when some issue message in `report` contains `fragment`.
"""
has_issue(report, fragment) = any(contains(fragment), Hamersley.issue_messages(report))

# ---------------------------------------------------------------------------------------- #
# ------------------------------ Element kernels on a grid ------------------------------- #
# ---------------------------------------------------------------------------------------- #

"""
    KernelSetup(problem, grid; step = TimeStep(t_n = 0.0, dt = 0.1))

XXXX A problem on a grid with its degree-of-freedom handler, state and kernels, at the
start of
`step`.
"""
struct KernelSetup
    problem::Problem
    dofhandler::Ferrite.DofHandler
    state::Hamersley.StepState
    kernels::Vector
    step::TimeStep
end

function KernelSetup(problem, grid; step=TimeStep(t_n=0.0, dt=0.1))
    dofhandler = Hamersley.build_dofhandler(problem, grid)
    state = Hamersley.StepState(problem, grid; dofhandler=dofhandler)
    kernels = Hamersley.group_kernels(problem, state, dofhandler)
    Hamersley.begin_step!(state, step)
    return KernelSetup(problem, dofhandler, state, kernels, step)
end


"""
    assemble_dense(setup, mode)

XXXX Return the global residual and tangent (dense) of `setup` in its current iterate,
assembled
serially from the element kernels.
"""
function assemble_dense(setup::KernelSetup, mode)
    n = Ferrite.ndofs(setup.dofhandler)
    residual, tangent = zeros(n), zeros(n, n)
    for kernel in setup.kernels
        scratch = Hamersley.create_scratch(kernel)
        for entity in kernel.entities
            state, step = setup.state, setup.step
            Hamersley.element_kernel!(scratch, mode, kernel, entity, state, step)
            residual[scratch.dofs] .+= scratch.residual
            tangent[scratch.dofs, scratch.dofs] .+= scratch.tangent
        end
    end
    return residual, tangent
end


"""
    kernels_are_typed(setup)

XXXX Return `true` when every kernel of `setup` is inferred, and allocates nothing, on each
cell (or facet) of its class: the evaluation is specialised on the lowered graph.
"""
function kernels_are_typed(setup::KernelSetup)
    mode = Hamersley.ResidualAndTangent()
    for kernel in setup.kernels
        scratch = Hamersley.create_scratch(kernel)
        entity = first(kernel.entities)
        state, step = setup.state, setup.step
        Hamersley.element_kernel!(scratch, mode, kernel, entity, state, step)
        inferred = try
            @inferred Hamersley.element_kernel!(scratch, mode, kernel, entity, state, step)
            true
        catch
            false
        end
        bytes = @allocated Hamersley.element_kernel!(
            scratch,
            mode,
            kernel,
            entity,
            state,
            step,
        )
        if !inferred || bytes != 0
            @info "kernel not typed" kernel.labels inferred bytes
            return false
        end
    end
    return true
end


"""
    finite_difference_tangent(setup; h = 1e-6)

XXXX Return the tangent of `setup` at its current iterate by central differences of the
residual.
"""
function finite_difference_tangent(setup::KernelSetup; h=1e-6)
    solution = setup.state.iterate.solution
    n = length(solution)
    tangent = zeros(n, n)
    for k in 1:n
        original = solution[k]
        solution[k] = original + h
        plus, _ = assemble_dense(setup, Hamersley.ResidualOnly())
        solution[k] = original - h
        minus, _ = assemble_dense(setup, Hamersley.ResidualOnly())
        solution[k] = original
        tangent[:, k] = (plus - minus) / (2h)
    end
    return tangent
end


"""
    tangent_is_consistent(setup)

XXXX Return `true` when the assembled tangent of `setup` agrees with central
differences of its
residual.
"""
function tangent_is_consistent(setup::KernelSetup)
    _, tangent = assemble_dense(setup, Hamersley.ResidualAndTangent())
    difference = finite_difference_tangent(setup)
    return isapprox(tangent, difference; atol=1e-6 * max(1.0, maximum(abs, tangent)))
end
