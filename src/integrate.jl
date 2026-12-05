#*****************************************************************************#
# General integration functions for all integrators                           #
#*****************************************************************************#

"""
Parts of one integration step that are common to most if not all typical integrators.

Returns the `GeometricSolvers.SolverStatus` of the step, or `nothing` for an integrator without
a solver. A step whose status is `NONFINITE` or `SINGULAR` returns before
`copy_internal_variables!`, `enforce_periodicity!` and `compute_vectorfields!`, so its state is
not post-processed.
"""
function integrate!(solstep::SolutionStep, int::AbstractIntegrator)
    # compute initial guess
    initial_guess!(current(solstep), history(solstep), parameters(solstep), int)

    # integrate one initial condition for one time step; an integrator without a solver returns
    # no status
    result = integrate_step!(current(solstep), history(solstep), parameters(solstep), int)
    status = result isa GeometricSolvers.SolverStatus ? result : nothing

    # a step that ends the run is not post-processed: its state may hold an `Inf`, on which
    # `enforce_periodicity!` does not terminate
    isfatal(status) && return status

    # copy internal variables from cache to solution step
    copy_internal_variables!(solstep, cache(int))

    # take care of periodic solutions
    enforce_periodicity!(solstep)

    # update vector field for initial guess
    compute_vectorfields!(current(solstep), problem(int))

    return status
end

# A `NONFINITE` or `SINGULAR` status ends the run.
isfatal(::Nothing) = false

function isfatal(status::GeometricSolvers.SolverStatus)
    status.code == GeometricSolvers.NONFINITE || status.code == GeometricSolvers.SINGULAR
end

# `step_outcome(status, n, failures)` is what the time-stepping loop does with the `status` of step
# `n`, where `failures` counts the steps of the run so far whose solve did not converge. It returns
# `(stop, failures)`.
#
# A `NONFINITE` or `SINGULAR` status ends the run with one warning, before the step is copied into
# the solution. The warning says where the valid data ends, because nothing in the solution marks
# it: the entries from `n` on hold what the solution held before the run, the zeros `Solution`
# allocated or the data of an earlier run, which is indistinguishable from computed data. A
# `MAXITERS`, `STALLED` or `LINESEARCH_FAILED` status counts as a failure and warns at the
# failures 1, 2, 4, 8, … of the run, and the run goes on. A `SUCCESS` and the `nothing` of an
# integrator without a solver change nothing.
step_outcome(::Nothing, n, failures) = (false, failures)

function step_outcome(status::GeometricSolvers.SolverStatus, n, failures)
    code = status.code
    code == GeometricSolvers.SUCCESS && return (false, failures)
    if isfatal(status)
        @warn "Nonlinear solver failed at timestep n=$(n): GeometricSolvers returned $(code) " *
              "after $(status.iterations) iterations, with residual norm $(status.fnorm). " *
              "The solution is valid up to n=$(n-1); " *
              "entries from n=$(n) on were not updated by this run."
        return (true, failures)
    end
    failures += 1
    ispow2(failures) &&
        @warn "GeometricSolvers returned $(code) at timestep n=$(n) after " *
              "$(status.iterations) iterations, with residual norm $(status.fnorm) " *
              "(failure $(failures) of this run); the run goes on."
    return (false, failures)
end

function integrate!(sol::GeometricSolution, int::AbstractIntegrator,
        n₁::Int, n₂::Int, solstep, curstate)
    # the steps of this run whose solve did not converge
    failures = 0

    # loop over time steps
    for n in n₁:n₂
        # reset solution step
        reset!(solstep, timesteps(sol)[n])

        # integrate one step, and end the run before the copy on a step that failed
        stop, failures = step_outcome(integrate!(solstep, int), n, failures)
        stop && break

        # copy solution from solution step to solution
        copy!(sol, curstate, n)

        # check for NaNs
        if isnan(curstate)
            @warn "Solver encountered NaNs in solution at timestep n=$(n)."
            break
        end
    end
    return sol
end

"""
Solve for time steps n with n₁ ≤ n ≤ n₂.
```julia
integrate!(solution, integrator, n₁, n₂)
```
"""
function integrate!(
        sol::GeometricSolution, int::AbstractIntegrator, n₁::Int, n₂::Int; kwargs...)
    # check time steps range for consistency
    n₁ ≥ 1 || throw(ArgumentError("n₁ must be ≥ 1, got $n₁"))
    n₂ ≥ n₁ || throw(ArgumentError("n₂ must be ≥ n₁, got n₂=$n₂ < n₁=$n₁"))
    n₂ ≤ ntime(sol) ||
        throw(ArgumentError("n₂ must be ≤ ntime(sol)=$(ntime(sol)), got $n₂"))

    # copy initial condition from solution to solutionstep and initialize
    solstep = solutionstep(int, sol[n₁ - 1]; kwargs...)
    curstate = current(solstep)

    integrate!(sol, int, n₁, n₂, solstep, curstate)

    return sol
end

"""
Solve for all time steps n:
```julia
integrate!(solution, integrator)
```
"""
function integrate!(sol::GeometricSolution, int::AbstractIntegrator; kwargs...)
    integrate!(sol, int, 1, ntime(sol); kwargs...)
end

# Create solution and run integrator
# TODO: Needs to be refactored as this is type piracy.
function integrate(integrator::AbstractIntegrator; kwargs...)
    solution = Solution(problem(integrator))
    integrate!(solution, integrator; kwargs...)
end
