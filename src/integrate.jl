#*****************************************************************************#
# General integration functions for all integrators                           #
#*****************************************************************************#

"""
Parts of one integration step that are common to most if not all typical integrators.

Returns the `GeometricSolvers.SolverStatus` of the step, or `nothing` for an integrator without
a solver. A step whose status is `NONFINITE` or `SINGULAR` returns before
`copy_internal_variables!`, `enforce_periodicity!` and the vector-field update
(`_update_vectorfields!`), so its state is not post-processed. For a method whose
[`needs_vectorfields`](@ref) is `false`, that update sets the vector fields of the state to zero
and evaluates none.

An integrator has a solver when a method of `solver` applies to it and its solver is not
`nothing`. The step of such an integrator returns the `GeometricSolvers.SolverStatus` of its
solve; any other value raises an `ErrorException` before the post-processing, so that a failed
solve cannot go unreported. For an integrator without a solver, a `SolverStatus` is its status
and any other value is no status.
"""
function integrate!(solstep::SolutionStep, int::AbstractIntegrator)
    # compute initial guess
    initial_guess!(current(solstep), history(solstep), parameters(solstep), int)

    # integrate one initial condition for one time step
    result = integrate_step!(current(solstep), history(solstep), parameters(solstep), int)
    status = step_status(result, int)

    # a `NONFINITE` or `SINGULAR` step is not post-processed: its state may hold an `Inf`, on
    # which `enforce_periodicity!` does not terminate
    isfatal(status) && return status

    # copy internal variables from cache to solution step
    copy_internal_variables!(solstep, cache(int))

    # take care of periodic solutions
    enforce_periodicity!(solstep)

    # update vector field for initial guess, or clear what the step wrote into it
    _update_vectorfields!(current(solstep), problem(int), _needs_vectorfields(int))

    return status
end

# The status of a step from the value that `integrate_step!` returned.
step_status(result::GeometricSolvers.SolverStatus, ::AbstractIntegrator) = result

function step_status(result, int::AbstractIntegrator)
    hassolver(int) &&
        error("integrate_step! of $(stepname(int)) returned a " *
              "$(typeof(result)): a step with a solver returns the " *
              "GeometricSolvers.SolverStatus of its solve.")
    return nothing
end

# The name of the method of an integrator, or of its type where no method of `method` applies.
function stepname(int::AbstractIntegrator)
    applicable(method, int) ? nameof(typeof(method(int))) : nameof(typeof(int))
end

hassolver(int::AbstractIntegrator) = applicable(solver, int) && solver(int) !== nothing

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
# is `nothing`: it returns no status that a record could hold. The message calls the record `name`.
function check_record(record, sol::GeometricSolution, int::AbstractIntegrator, n₁, n₂,
        name = "record")
    record === nothing && return nothing
    R = statstype(sol)
    record isa AbstractVector{GeometricSolvers.SolverStatus{R}} ||
        throw(ArgumentError("$(name) is refused: it takes nothing or an " *
                            "AbstractVector{GeometricSolvers.SolverStatus{$(R)}}, " *
                            "got a $(typeof(record))"))
    issubset(n₁:n₂, axes(record, 1)) ||
        throw(ArgumentError("$(name) is refused: its axes $(axes(record, 1)) do not cover " *
                            "the steps $(n₁):$(n₂)"))
    hassolver(int) ||
        throw(ArgumentError("$(name) is refused: the integrator has no solver"))
    return nothing
end

# The return code and the counters after a step with `status`. The return code is that of the
# first failed status, except that a status that ends the run replaces an earlier one that does
# not. The solver counts and `maxfnorm` count every status, that of the step that ends the run
# included; `naccept` counts in `accept`.
count_status(retcode, stats::IntegrationStats, ::Nothing) = (retcode, stats)

function count_status(retcode, s::IntegrationStats{R},
        status::GeometricSolvers.SolverStatus) where {R}
    code = status.code
    failed = code != GeometricSolvers.SUCCESS
    if failed && (retcode === GeometricSolutions.ReturnCode.Success || isfatal(status))
        retcode = failed_retcode(code)
    end
    stats = IntegrationStats{R}(s.naccept,
        s.nnonliniter + Int(status.iterations),
        s.nnonlinconvfail + failed,
        s.nmaxiters + (code == GeometricSolvers.MAXITERS),
        s.nstalled + (code == GeometricSolvers.STALLED),
        s.nlinesearchfail + (code == GeometricSolvers.LINESEARCH_FAILED),
        s.nsingular + (code == GeometricSolvers.SINGULAR),
        s.nnonfinite + (code == GeometricSolvers.NONFINITE),
        s.nresidual + Int(status.f_calls),
        max(s.maxfnorm, status.fnorm))
    return (retcode, stats)
end

# The counters after a step copied into the solution.
function accept(s::IntegrationStats{R}) where {R}
    IntegrationStats{R}(s.naccept + 1, s.nnonliniter, s.nnonlinconvfail, s.nmaxiters,
        s.nstalled, s.nlinesearchfail, s.nsingular, s.nnonfinite, s.nresidual, s.maxfnorm)
end

"""
    IntegratorRun

One run of one integrator over the steps `n₁:n₂` into one solution. [`init`](@ref) returns a
new run, [`step!`](@ref) takes its next step and [`solve!`](@ref) takes its steps to the end.

Its properties:

* `solution`: the `GeometricSolution` that the run writes
* `integrator`: the integrator
* `n`: the last step taken, `n₁ - 1` before the first
* `retcode`: the return code of the steps taken so far, `GeometricSolutions.ReturnCode.Default`
  before the first
* `stats`: the `IntegrationStats` of the steps taken so far, empty before the first
* `done`: `true` once the run has ended

`retcode` and `stats` take the values that `integrate!` writes, updated after each step. The
solution holds `Default` and empty stats until the run ends; the step that ends it writes both
into the solution.

The type parameters hold the types of the solution, the integrator, the solution step, the
record and the callback, and the real type of the stats, so a run without a record and without
a callback costs nothing per step.

    IntegratorRun(solution, integrator, n₁, n₂; on_failure = :warn, record = nothing,
        callback = nothing, kwargs...)

builds a run as `init` does, for any `AbstractIntegrator`. A run with `n₁ == 1` of an
[`AbstractGeometricIntegrator`](@ref) calls `reset!(integrator)` once, after it checks its
arguments and builds the solution step, so that a run that throws on an argument or a keyword
resets no cache; a run with `n₁ > 1` continues the solution and calls no `reset!`, and neither
does a run of any other `AbstractIntegrator`.
"""
mutable struct IntegratorRun{
    SolT <: GeometricSolution, IntT <: AbstractIntegrator, StepT, RecT,
    CbT, R <: Real}
    const solution::SolT
    const integrator::IntT
    const solstep::StepT
    const record::RecT
    const callback::CbT
    const n₂::Int
    const on_failure::Symbol
    n::Int
    retcode::GeometricSolutions.ReturnCode.T
    stats::IntegrationStats{R}
    # the steps so far whose status is `MAXITERS`, `STALLED` or `LINESEARCH_FAILED`
    failures::Int
    done::Bool
    # `true` from the start of a step until its end, so that a step that throws leaves it set
    interrupted::Bool
end

function IntegratorRun(sol::GeometricSolution, int::AbstractIntegrator, n₁::Int, n₂::Int;
        on_failure = :warn, record = nothing, callback = nothing, kwargs...)
    # check time steps range for consistency
    n₁ ≥ 1 || throw(ArgumentError("n₁ must be ≥ 1, got $n₁"))
    n₂ ≥ n₁ || throw(ArgumentError("n₂ must be ≥ n₁, got n₂=$n₂ < n₁=$n₁"))
    n₂ ≤ ntime(sol) ||
        throw(ArgumentError("n₂ must be ≤ ntime(sol)=$(ntime(sol)), got $n₂"))

    check_on_failure(on_failure)
    check_record(record, sol, int, n₁, n₂)

    # an exception out of a step leaves these, not the fields of an earlier run
    R = statstype(sol)
    sol.retcode = GeometricSolutions.ReturnCode.Default
    sol.stats = IntegrationStats{R}()

    # copy initial condition from solution to solutionstep and initialize
    solstep = solutionstep(int, sol[n₁ - 1]; kwargs...)

    # a run from the first step starts from reset caches; a later first step continues the
    # solution and keeps the state that the caches carry from the step before; the reset comes
    # after `solutionstep`, which reads no cache, so that a keyword it rejects leaves the caches
    # as they are; `reset!` has methods for the integrators of this package's protocol only, so
    # any other integrator type runs without a reset
    n₁ == 1 && int isa AbstractGeometricIntegrator && reset!(int)

    new_run(sol, int, solstep, record, callback, n₁, n₂, on_failure)
end

# The constructor of the run calls this method with a `solstep` whose type is known only at run
# time (issue #111). The method names every type parameter of the run, so that the
# call does not compute them from the arguments at each run.
function new_run(sol::SolT, int::IntT, solstep::StepT, record::RecT, callback::CbT,
        n₁::Int, n₂::Int, on_failure::Symbol) where {SolT, IntT, StepT, RecT, CbT}
    R = statstype(sol)
    IntegratorRun{SolT, IntT, StepT, RecT, CbT, R}(sol, int, solstep, record, callback, n₂,
        on_failure, n₁ - 1, GeometricSolutions.ReturnCode.Default, IntegrationStats{R}(), 0,
        false, false)
end

"""
    step!(run::IntegratorRun)

Take the step `run.n + 1` of `run` and return its status: the `GeometricSolvers.SolverStatus`
of the step's solve, or `nothing` for an integrator without a solver.

The step integrates the solution step, acts on its status as `integrate!` describes, counts it
into `run.retcode` and `run.stats`, writes it into the record, copies the state into the
solution, calls the callback and checks the state for a `NaN`. A `NONFINITE` or `SINGULAR`
status ends the run before the copy, and so does every failed status under
`on_failure = :error`; the `NaN` check ends it after the copy, and the step `n₂` ends it. The
step that ends the run writes `retcode` and `stats` into the solution and sets `run.done`;
under `on_failure = :error` it then throws the `ErrorException` of `integrate!`.

`step!` on a run that has ended raises an `ArgumentError` and changes nothing. An exception out
of a step, from the integrator, the vector field or the callback, leaves the solution's
`retcode` at `Default` and its `stats` empty, and `step!` and `solve!` on that run then raise an
`ArgumentError`.
"""
function step!(run::IntegratorRun)
    check_interrupted(run)
    run.done && throw(ArgumentError("step! is refused: the run has ended at n=$(run.n)"))
    run.interrupted = true

    n = run.n += 1
    sol, solstep, on_failure = run.solution, run.solstep, run.on_failure
    run.retcode === GeometricSolutions.ReturnCode.Default &&
        (run.retcode = GeometricSolutions.ReturnCode.Success)

    # reset solution step
    reset!(solstep, timesteps(sol)[n])

    # integrate one step, and end the run before the copy on a step that failed
    status = integrate!(solstep, run.integrator)
    stop, run.failures = step_outcome(status, n, run.failures, on_failure)
    run.retcode, run.stats = count_status(run.retcode, run.stats, status)
    status === nothing || run.record === nothing || (run.record[n] = status)

    if stop
        return end_run!(run, status,
            on_failure === :error ? failed_step_message(status, n) : nothing)
    end

    # copy solution from solution step to solution
    copy!(sol, current(solstep), n)
    run.stats = accept(run.stats)

    run.callback === nothing || run.callback(run, n, status)

    # check for NaNs
    if isnan(current(solstep))
        run.retcode = GeometricSolutions.ReturnCode.Unstable
        nanmsg = "Solver encountered NaNs in solution at timestep n=$(n)."
        on_failure === :error || @warn nanmsg
        return end_run!(run, status, on_failure === :error ? nanmsg : nothing)
    end

    n == run.n₂ && return end_run!(run, status, nothing)

    run.interrupted = false
    return status
end

# A run that an exception interrupted takes no further step.
function check_interrupted(run::IntegratorRun)
    run.interrupted && throw(ArgumentError(
        "step! is refused: the run was interrupted by an exception at n=$(run.n)"))
    return nothing
end

# The end of a run: write `retcode` and `stats` into the solution, then throw `msg` where it is
# not `nothing`.
function end_run!(run::IntegratorRun, status, msg)
    run.solution.retcode = run.retcode
    run.solution.stats = run.stats
    run.done = true
    run.interrupted = false
    msg === nothing || error(msg)
    return status
end

"""
    solve!(run::IntegratorRun)

Take the steps `run.n + 1` to `n₂` of `run` with [`step!`](@ref), or until the run has ended,
and return its solution, which then holds the run's `retcode` and `stats`. A run stepped by hand
and then solved gives the solution of a run that `solve!` takes from its start. `solve!` on a run
that has ended returns the solution and changes nothing. `solve!` on a run that an exception
interrupted raises the `ArgumentError` of `step!`.
"""
function solve!(run::IntegratorRun)
    check_interrupted(run)
    for _ in (run.n + 1):run.n₂
        run.done && break
        step!(run)
    end
    return run.solution
end

"""
Solve for time steps n with n₁ ≤ n ≤ n₂.
```julia
integrate!(solution, integrator, n₁, n₂; on_failure = :warn, record = nothing,
    callback = nothing, kwargs...)
```

The call is `solve!` of the [`IntegratorRun`](@ref) of `solution` and `integrator` over the steps
`n₁:n₂`, and returns `solution`. It writes the outcome of the run into the fields `retcode` and
`stats` of `solution` once, when it returns or when a failed step or a `NaN` makes it throw under
`on_failure = :error`.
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

`callback` is `nothing` or a value that is called as `callback(run, n, status)` once for each
step `n` that the run copies into the solution, in the order of the steps, after the copy and
the counters of that step and before the `NaN` check: `run` is the `IntegratorRun`, with
`run.n == n` and `run.stats` counting step `n`, and `status` is the status of the step. A step
that ends the run before the copy calls no callback. The return value of the callback is
ignored.

A value of `on_failure` or `record` that this does not describe raises an `ArgumentError` before
the first step, and the call writes neither `retcode` nor `stats`. A step status with a code that
no step solve returns, such as `NOBRACKET`, raises an `ErrorException` before the step is copied.
This exception, and any other exception out of a step or out of the callback, leaves `retcode` at
`GeometricSolutions.ReturnCode.Default` and `stats` at empty stats, not the fields of an earlier
call. The other keywords go to `solutionstep`.
"""
function integrate!(sol::GeometricSolution, int::AbstractIntegrator, n₁::Int, n₂::Int;
        kwargs...)
    solve!(IntegratorRun(sol, int, n₁, n₂; kwargs...))
    return sol
end

"""
Solve for all time steps n:
```julia
integrate!(solution, integrator; on_failure = :warn, record = nothing, callback = nothing,
    kwargs...)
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
