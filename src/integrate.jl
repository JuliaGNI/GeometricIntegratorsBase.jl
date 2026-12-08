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

    # a `NONFINITE` or `SINGULAR` step is not post-processed: its state may hold an `Inf`, on
    # which `enforce_periodicity!` does not terminate
    isfatal(status) && return status

    # copy internal variables from cache to solution step
    copy_internal_variables!(solstep, cache(int))

    # take care of periodic solutions
    enforce_periodicity!(solstep)

    # update vector field for initial guess
    compute_vectorfields!(current(solstep), problem(int))

    return status
end

# A `NONFINITE` or `SINGULAR` status ends the run at every value of `on_failure`.
isfatal(::Nothing) = false

function isfatal(status::GeometricSolvers.SolverStatus)
    status.code == GeometricSolvers.NONFINITE || status.code == GeometricSolvers.SINGULAR
end

# The text of a step that ends the run: the warning under `on_failure = :warn` for a `NONFINITE` or
# `SINGULAR` status, and the message of the `ErrorException` under `:error` for every failed status.
# It says where the valid data ends, because nothing in the solution marks it: the entries from `n`
# on hold what the solution held before the run, the zeros `Solution` allocated or the data of an
# earlier run, which is indistinguishable from computed data.
function failed_step_message(status::GeometricSolvers.SolverStatus, n)
    "Nonlinear solver failed at timestep n=$(n): GeometricSolvers returned $(status.code) " *
    "after $(status.iterations) iterations, with residual norm $(status.fnorm). " *
    "The solution is valid up to n=$(n-1); entries from n=$(n) on were not updated by this run."
end

# `step_outcome(status, n, failures, on_failure)` is what the time-stepping loop does with the
# `status` of step `n`, where `failures` counts the steps of the run so far whose status is
# `MAXITERS`, `STALLED` or `LINESEARCH_FAILED`. It returns `(stop, failures)`.
#
# A `SUCCESS` and the `nothing` of an integrator without a solver change nothing. Under
# `on_failure = :warn`, a `NONFINITE` or `SINGULAR` status ends the run with one warning, before the
# step is copied into the solution; a `MAXITERS`, `STALLED` or `LINESEARCH_FAILED` status counts as
# a failure and warns at the failures 1, 2, 4, 8, … of the run, and the run goes on. Under
# `on_failure = :error`, every failed status ends the run without a warning: the loop throws.
# A code outside these six, which no step solve returns, raises an `ErrorException` at every
# value of `on_failure`.
step_outcome(::Nothing, n, failures, on_failure) = (false, failures)

function step_outcome(status::GeometricSolvers.SolverStatus, n, failures, on_failure)
    code = status.code
    code == GeometricSolvers.SUCCESS && return (false, failures)
    if isfatal(status)
        on_failure === :warn && @warn failed_step_message(status, n)
        return (true, failures)
    end
    code == GeometricSolvers.MAXITERS || code == GeometricSolvers.STALLED ||
        code == GeometricSolvers.LINESEARCH_FAILED ||
        error("GeometricSolvers returned $(code) at timestep n=$(n), a code that no step " *
              "solve returns: `integrate_step!` must return the status of its nonlinear solve.")
    failures += 1
    on_failure === :error && return (true, failures)
    ispow2(failures) &&
        @warn "GeometricSolvers returned $(code) at timestep n=$(n) after " *
              "$(status.iterations) iterations, with residual norm $(status.fnorm) " *
              "(failure $(failures) of this run); the run goes on."
    return (false, failures)
end

# The return code of a failed status. `step_outcome` refuses every code but these five.
function failed_retcode(code::GeometricSolvers.ReturnCode)
    code == GeometricSolvers.NONFINITE && return GeometricSolutions.ReturnCode.Unstable
    code == GeometricSolvers.SINGULAR &&
        return GeometricSolutions.ReturnCode.InternalLinearSolveFailed
    code == GeometricSolvers.MAXITERS && return GeometricSolutions.ReturnCode.MaxIters
    code == GeometricSolvers.STALLED && return GeometricSolutions.ReturnCode.Stalled
    return GeometricSolutions.ReturnCode.InternalLineSearchFailed
end

# The real type `R` of the solution's `IntegrationStats{R}`.
statstype(sol::GeometricSolution) = statstype(getfield(sol, :stats))
statstype(::IntegrationStats{R}) where {R} = R

function check_on_failure(on_failure)
    on_failure === :warn || on_failure === :error ||
        throw(ArgumentError("on_failure = $(repr(on_failure)) is refused: " *
                            "it takes :warn or :error"))
    return nothing
end

# An integrator without a solver is one to which no method of `solver` applies, or whose solver
# is `nothing`: it returns no status that a record could hold.
function check_record(record, sol::GeometricSolution, int::AbstractIntegrator, n₁, n₂)
    record === nothing && return nothing
    R = statstype(sol)
    record isa AbstractVector{GeometricSolvers.SolverStatus{R}} ||
        throw(ArgumentError("record is refused: it takes nothing or an " *
                            "AbstractVector{GeometricSolvers.SolverStatus{$(R)}}, " *
                            "got a $(typeof(record))"))
    issubset(n₁:n₂, axes(record, 1)) ||
        throw(ArgumentError("record is refused: its axes $(axes(record, 1)) do not cover " *
                            "the steps $(n₁):$(n₂)"))
    (!applicable(solver, int) || solver(int) === nothing) &&
        throw(ArgumentError("record is refused: the integrator has no solver"))
    return nothing
end

# The loop sets `sol.retcode` to `Default` and `sol.stats` to empty stats at its entry, so that an
# exception out of a step (out of the integrator, or from `step_outcome` on a code that no step
# solve returns) leaves those and not the fields of an earlier call. It counts in locals and
# writes both fields once more, when it returns or throws under `on_failure = :error`. `naccept`
# counts the steps copied into the solution; the solver counts and `maxfnorm` count every status
# of the call, that of the step that ends the run included. The return code is that of the first
# failed status, except that a status that ends the run and the NaN check replace an earlier one
# that does not.
function integrate_steps!(sol::GeometricSolution, int::AbstractIntegrator,
        n₁::Int, n₂::Int, solstep, curstate, on_failure::Symbol, record)
    R = statstype(sol)
    sol.retcode = GeometricSolutions.ReturnCode.Default
    sol.stats = IntegrationStats{R}()

    retcode = GeometricSolutions.ReturnCode.Success
    naccept = nnonliniter = nnonlinconvfail = nmaxiters = nstalled = 0
    nlinesearchfail = nsingular = nnonfinite = nresidual = 0
    maxfnorm = zero(R)

    # the steps of this run whose status is `MAXITERS`, `STALLED` or `LINESEARCH_FAILED`
    failures = 0

    # the message of the `ErrorException` that ends the run under `on_failure = :error`
    msg = nothing

    # loop over time steps
    for n in n₁:n₂
        # reset solution step
        reset!(solstep, timesteps(sol)[n])

        # integrate one step, and end the run before the copy on a step that failed
        status = integrate!(solstep, int)
        stop, failures = step_outcome(status, n, failures, on_failure)

        if status !== nothing
            code = status.code
            nnonliniter += Int(status.iterations)
            nresidual += Int(status.f_calls)
            maxfnorm = max(maxfnorm, status.fnorm)
            if code != GeometricSolvers.SUCCESS
                nnonlinconvfail += 1
                nmaxiters += code == GeometricSolvers.MAXITERS
                nstalled += code == GeometricSolvers.STALLED
                nlinesearchfail += code == GeometricSolvers.LINESEARCH_FAILED
                nsingular += code == GeometricSolvers.SINGULAR
                nnonfinite += code == GeometricSolvers.NONFINITE
                if retcode === GeometricSolutions.ReturnCode.Success || isfatal(status)
                    retcode = failed_retcode(code)
                end
            end
            record === nothing || (record[n] = status)
        end

        if stop
            on_failure === :error && (msg = failed_step_message(status, n))
            break
        end

        # copy solution from solution step to solution
        copy!(sol, curstate, n)
        naccept += 1

        # check for NaNs
        if isnan(curstate)
            retcode = GeometricSolutions.ReturnCode.Unstable
            nanmsg = "Solver encountered NaNs in solution at timestep n=$(n)."
            on_failure === :error ? (msg = nanmsg) : @warn(nanmsg)
            break
        end
    end

    sol.retcode = retcode
    sol.stats = IntegrationStats{R}(
        naccept, nnonliniter, nnonlinconvfail, nmaxiters, nstalled,
        nlinesearchfail, nsingular, nnonfinite, nresidual, maxfnorm)
    msg === nothing || error(msg)
    return sol
end

"""
Solve for time steps n with n₁ ≤ n ≤ n₂.
```julia
integrate!(solution, integrator, n₁, n₂; on_failure = :warn, record = nothing, kwargs...)
```

The call writes the outcome of the run into the fields `retcode` and `stats` of `solution` once,
when it returns or when a failed step or a `NaN` makes it throw under `on_failure = :error`.
`solution.retcode` is `GeometricSolutions.ReturnCode.Success` when no step failed. Otherwise it
is the return code of the first failed step, except that a step that ends the run replaces an
earlier one that does not: `NONFINITE` gives `Unstable`, `SINGULAR` gives
`InternalLinearSolveFailed`, `MAXITERS` gives `MaxIters`, `STALLED` gives `Stalled`,
`LINESEARCH_FAILED` gives `InternalLineSearchFailed`, and a `NaN` in the state gives `Unstable`.
`solution.stats` is the `IntegrationStats` of this call: `naccept` counts the steps copied into
the solution, and the solver counts, the sums of `iterations` and `f_calls` and the largest
`fnorm` count every status of the call. `f_calls` is `0` for a solver that keeps no count of the
residual evaluations, such as `GeometricSolvers.Newton()` with a linear method that is not
matrix-free, and so is `nresidual` then.

`on_failure` is `:warn` or `:error`. With `:warn`, a step with the status `NONFINITE` or
`SINGULAR` ends the run with a warning; a `MAXITERS`, `STALLED` or `LINESEARCH_FAILED` status
warns at the failures 1, 2, 4, 8, … of the call, and the run goes on. A `NaN` in the state of a
copied step warns and ends the run. With `:error`, a status with one of these five codes sets
both fields and then throws an `ErrorException` before the step is copied into the solution, and
a `NaN` in the state of a copied step sets both fields and then throws one, with no warning; that
step stays in the solution and counts in `naccept`.

`record` is `nothing` or an `AbstractVector{GeometricSolvers.SolverStatus{R}}`, with `R` the real
type of the solution's data, whose axis covers `n₁:n₂`. The status of each step `n` is written at
`record[n]`, that of the step that ends the run included; no other entry is written. An
integrator without a solver takes no record.

A value of `on_failure` or `record` that this does not describe raises an `ArgumentError` before
the first step, and the call writes neither `retcode` nor `stats`. A step status with a code that
no step solve returns, such as `NOBRACKET`, raises an `ErrorException` before the step is copied.
This exception, and any other exception out of a step, leaves `retcode` at
`GeometricSolutions.ReturnCode.Default` and `stats` at empty stats, not the fields of an earlier
call. The other keywords go to `solutionstep`.
"""
function integrate!(sol::GeometricSolution, int::AbstractIntegrator, n₁::Int, n₂::Int;
        on_failure = :warn, record = nothing, kwargs...)
    # check time steps range for consistency
    n₁ ≥ 1 || throw(ArgumentError("n₁ must be ≥ 1, got $n₁"))
    n₂ ≥ n₁ || throw(ArgumentError("n₂ must be ≥ n₁, got n₂=$n₂ < n₁=$n₁"))
    n₂ ≤ ntime(sol) ||
        throw(ArgumentError("n₂ must be ≤ ntime(sol)=$(ntime(sol)), got $n₂"))

    check_on_failure(on_failure)
    check_record(record, sol, int, n₁, n₂)

    # copy initial condition from solution to solutionstep and initialize
    solstep = solutionstep(int, sol[n₁ - 1]; kwargs...)
    curstate = current(solstep)

    integrate_steps!(sol, int, n₁, n₂, solstep, curstate, on_failure, record)

    return sol
end

"""
Solve for all time steps n:
```julia
integrate!(solution, integrator; on_failure = :warn, record = nothing, kwargs...)
```

The keywords, and the fields `retcode` and `stats` that the call writes, are those of
`integrate!(solution, integrator, n₁, n₂)`.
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
