
"""
AbstractGeometricIntegrator

The supertype of `GeometricIntegrator` and of the integrator types of other packages that
step a solution through `integrate!`, such as an integrator that wraps a `GeometricIntegrator`.
`init` takes any subtype of it that implements the functions that `init` and `integrate!` call
on an integrator: `problem`, `method`, `cache`, `initial_guess!` and `integrate_step!`, and
`solver` where it has a solver. `integrate(ensemble, method)` takes a subtype that is no
`GeometricIntegrator` only with a method of [`memberintegrator`](@ref) for it.
"""
abstract type AbstractGeometricIntegrator <: AbstractIntegrator end

"""
GeometricIntegrator

Collects all data structures needed by an integrator:

* `problem`: [`EquationProblem`](@extref GeometricEquations.EquationProblem) to solve
* `method`: integration method
* `caches`: temporary data structures needed by method
* `solver`: the `GeometricSolvers.NonlinearSolver` of a method that solves a nonlinear system,
  or `nothing`
* `iguess`: initial guess for implicit methods

Constructors:

```
GeometricIntegrator(problem::EquationProblem, method::GeometricMethod; solver = default_solver(method), initialguess = default_iguess(method), options...)
```

`solver` is `nothing` or a `GeometricSolvers.NonlinearMethod`; any other value is refused with an
`ArgumentError`. A method that solves a nonlinear system refuses `nothing`, and a method that
solves none refuses a `GeometricSolvers.NonlinearMethod`. The `options` are merged into
`default_options(method, problem)` and build the solver's `GeometricSolvers.Options`.
`default_options` is called only for a `GeometricSolvers.NonlinearMethod`, so a method without a
solver integrates a problem whose data type has no `eps`, such as `Rational{BigInt}`.

The solver is built at construction, typed by the parameters of a step,
`(sol, params, withoutsolver(int))`. The residual receives the integrator without its solver,
so the type of the solver does not contain itself.
"""
struct GeometricIntegrator{
    MT <: GeometricMethod,
    PT <: AbstractProblem,
    # `CacheDict`, not `CacheDict{PT, MT}`: with the dependent bound, inference on Julia 1.14
    # stalls in type intersection when it looks up this constructor with abstract argument
    # types, as for `integrate(::AbstractProblem, method)`.
    CT <: CacheDict,
    ST <: Union{Nothing, GeometricSolvers.NonlinearSolver},
    IT <: Union{InitialGuess, Extrapolation}
} <: AbstractGeometricIntegrator
    problem::PT
    method::MT
    caches::CT
    solver::ST
    iguess::IT
end

function GeometricIntegrator(
        problem::AbstractProblem,
        integratormethod::GeometricMethod,
        solvermethod,
        iguess::Union{InitialGuess, Extrapolation};
        method = initmethod(integratormethod, problem),
        caches = CacheDict(problem, method),
        options...
)
    view = GeometricIntegrator(problem, method, caches, nothing, iguess)
    p = step_parameters(solvermethod, view)
    # only a nonlinear solver reads the options, so the defaults are built only for one: they take
    # the `eps` of the data type, which an exact type such as `Rational{BigInt}` does not have
    solveroptions = solvermethod isa GeometricSolvers.NonlinearMethod ?
                    merge(default_options(method, problem), options) : options
    solver = initsolver(solvermethod, method, caches, p; solveroptions...)
    GeometricIntegrator(problem, method, caches, solver, iguess)
end

"""
```julia
step_parameters(solvermethod, view::GeometricIntegrator)
```

Return the prototype of the parameters that a step passes to the solver: for a
`GeometricSolvers.NonlinearMethod`, `(sol, params, view)` with the current state and the
parameters of a solution step of `problem(view)`, of exactly the types that `integrate!` passes
at each step; for any other `solvermethod`, `nothing`, and no solution step is built. `view` is
the integrator without its solver, as [`withoutsolver`](@ref) gives it.

The constructor of `GeometricIntegrator` calls it once, and the solver is typed by its value: a
step that passes parameters of another type is refused by GeometricSolvers. A method that passes
parameters with an extra element, such as a stage index, defines a method of `step_parameters`
for its own integrator type that appends a value of that element's type. Its `integrate_step!`
then calls `GeometricSolvers.solve!(solver(int), nlsolution(int), (sol, params,
withoutsolver(int), extra))` itself, because [`solve_step!`](@ref) passes three elements.
"""
function step_parameters(::GeometricSolvers.NonlinearMethod, view::GeometricIntegrator)
    solstep = step_solution(problem(view))
    return (current(solstep), parameters(solstep), view)
end

step_parameters(solvermethod, ::GeometricIntegrator) = nothing

# The solution step whose state a step of an integrator on `problem` receives. A sub-integrator on
# a `SubstepProblem` steps the solution of its parent problem, and GeometricEquations defines no
# `initialstate` for a `SubstepProblem`.
step_solution(problem::GeometricProblem) = SolutionStep(problem)
step_solution(problem::SubstepProblem) = SolutionStep(parent(problem))

function GeometricIntegrator(
        problem::AbstractProblem,
        integratormethod::GeometricMethod;
        method = initmethod(integratormethod, problem),
        solver = default_solver(method),
        initialguess = default_iguess(method),
        kwargs...
)
    GeometricIntegrator(problem, method, solver, initialguess; kwargs...)
end

GeometricIntegrator(::AbstractProblem, ::Nothing, args...; kwargs...) = missing

problem(int::GeometricIntegrator) = int.problem
method(int::GeometricIntegrator) = int.method
caches(int::GeometricIntegrator) = int.caches
solver(int::GeometricIntegrator) = int.solver
iguess(int::GeometricIntegrator) = int.iguess
initialguess(int::GeometricIntegrator) = int.iguess

reset!(::AbstractGeometricIntegrator) = nothing

"""
    reset!(int::GeometricIntegrator)

Reset every cache of `int`: the cache of the working type and the cache of every other data
type, through `reset!(cache)` on each. A run whose first step is 1, an [`IntegratorRun`](@ref)
with `n₁ == 1`, calls `reset!(int)` once before its first step, so that a cache method of
`reset!` that clears the state a step carries to the next step makes each such run start from
the same state; a run whose first step is after 1 continues the solution and calls no `reset!`.
Each member of an ensemble is a run from the first step on the caches that the members, or with
`threads = true` the members of one task, share.

The method of `reset!` for any other [`AbstractGeometricIntegrator`](@ref) does nothing. An
integrator type that holds another integrator, or a cache outside its `caches`, adds a method
that resets them. A cache type without a method of `reset!` takes the method for `Cache`, which
does nothing. A run of an `AbstractIntegrator` that is no `AbstractGeometricIntegrator` calls no
`reset!`.
"""
reset!(int::GeometricIntegrator) = reset!(caches(int))

cache(int::GeometricIntegrator, DT) = caches(int)[DT]
cache(int::GeometricIntegrator) = cache(int, datatype(problem(int)))
hasnullvector(int::GeometricIntegrator) = hasnullvector(method(int))
implicit_update(int::GeometricIntegrator) = implicit_update(method(int))
nconstraints(int::GeometricIntegrator) = nconstraints(problem(int))
Base.ndims(int::GeometricIntegrator) = ndims(problem(int))
nlsolution(int::GeometricIntegrator) = nlsolution(cache(int))
nullvector(int::GeometricIntegrator) = nullvector(method(int))
tableau(int::GeometricIntegrator) = tableau(method(int))

equations(int::GeometricIntegrator) = functions(problem(int))
timestep(int::GeometricIntegrator) = timestep(problem(int))

initial_guess!(sol, history, params, ::GeometricIntegrator) = nothing

"""
```julia
init(solution, integrator::AbstractGeometricIntegrator, n₁ = 1, n₂ = ntime(solution);
    on_failure = :warn, record = nothing, callback = nothing, kwargs...)
init(integrator::AbstractGeometricIntegrator; on_failure = :warn, record = nothing,
    callback = nothing, kwargs...)
init(problem, method::GeometricMethod; on_failure = :warn, record = nothing,
    callback = nothing, kwargs...)
```

Return a new [`IntegratorRun`](@ref) of `integrator` over the steps `n₁:n₂` into `solution`,
before its first step: `n == n₁ - 1`, `done == false`, `retcode` is
`GeometricSolutions.ReturnCode.Default` and `stats` is empty. `init(integrator)` builds a new
solution of `problem(integrator)`, and `init(problem, method)` builds a `GeometricIntegrator`
of `method` for `problem` with the keywords `kwargs`.

`on_failure`, `record` and `callback` are those of `integrate!`. `init` checks the range, and
the values of `on_failure` and `record`, and raises the `ArgumentError` of `integrate!` before it
writes anything; it then sets the solution's `retcode` to `Default` and its `stats` to empty
stats, builds the solution step with the other keywords, and calls `reset!(integrator)` for
`n₁ == 1`. It takes no step.

`init` on an `EnsembleProblem` raises an `ArgumentError`: an ensemble has no single run, and
`integrate(ensemble, method)` integrates its members.
"""
function init(sol::GeometricSolution, int::AbstractGeometricIntegrator, n₁::Int = 1,
        n₂::Int = ntime(sol); kwargs...)
    IntegratorRun(sol, int, n₁, n₂; kwargs...)
end

function init(int::AbstractGeometricIntegrator; kwargs...)
    init(Solution(problem(int)), int; kwargs...)
end

function init(problem::AbstractProblem, method::GeometricMethod;
        on_failure = :warn, record = nothing, callback = nothing, kwargs...)
    init(GeometricIntegrator(problem, method; kwargs...); on_failure, record, callback)
end

function init(::EnsembleProblem, ::GeometricMethod; kwargs...)
    throw(ArgumentError("init is refused: an ensemble has no single run; " *
                        "integrate(ensemble, method) integrates its members"))
end

"""
```julia
integrate(problem, method; on_failure = :warn, record = nothing, callback = nothing, kwargs...)
integrate(ensemble::EnsembleProblem, method; on_failure = :warn, record = nothing,
    threads = false, kwargs...)
integrate(integrator; on_failure = :warn, record = nothing, callback = nothing, kwargs...)
```

Build a `GeometricIntegrator` of `method` for `problem` with the keywords `kwargs`, integrate
every time step, and return the solution: `solve!(init(problem, method; …))`. `on_failure`,
`record` and `callback` are those of `integrate!`, which writes the fields `retcode` and `stats`
of the solution. `integrate(integrator)` builds a solution of the integrator's problem and
passes all its keywords to `integrate!`.

An ensemble builds one integrator, or one per task with `threads = true`, from its first member
and the keywords `kwargs`, and integrates each member into its own solution with the view of that
integrator that [`memberintegrator`](@ref) returns: the view of a `GeometricIntegrator` shares the
caches and the solver, and carries the member's problem, so the step's parameters, the initial
guess, the extrapolations and the vector fields are the member's. Each solution holds
its own `retcode` and `stats`. With `on_failure = :warn`, each member warns as `integrate!` does:
a `NONFINITE` or `SINGULAR` status or a `NaN` ends only that member's run, the next member runs,
and the warnings back off per member; with `:error`, the first failure throws.

The `record` of an ensemble is `nothing` or an `AbstractVector` with one entry per member, in the
order of the members, whose axis is `1:n` for `n` members. The entry `record[i]` is `nothing` or
a vector that follows the rules of the `record` of `integrate!`, and the run of member `i` writes
it:
```julia
record = [Vector{GeometricSolvers.SolverStatus{Float64}}(undef, ntime(member))
          for member in ensemble]
integrate(ensemble, method; record)
```
Any other container or axis, an entry that `integrate!` refuses, and one vector for two members
raise an `ArgumentError` before the first step of any member, and no record is written. Two
distinct views of the same memory are not detected: each member needs a vector with storage of
its own. A method without a solver takes only `nothing` entries. With `on_failure = :error`, the
records hold the statuses up to the failed step, that step included, and those of the later
members are not written; with `threads = true`, that holds for the members of each task.

With `threads = false`, the default, the members run one after another in the calling task. With
`threads = true`, `min(Threads.nthreads(), n)` tasks run them at the same time, each one a
contiguous chunk of the members in their order. Julia needs more than one thread for a gain:
start it with `julia --threads=auto` or a number of threads. Each task has an integrator of its
own, so `threads = true` refuses the keyword `caches`. That refusal, and the one of a `threads`
that is not `true` or `false`, is an `ArgumentError` before the first step.

!!! warning "Functions that run in several tasks"
    With `threads = true`, several tasks call the functions of the problem,
    [`memberintegrator`](@ref), and the integrator setup hooks (`initmethod`, `CacheDict`,
    `default_solver`, `default_iguess`, `step_parameters`, `default_options`, `initsolver`), and
    use the same `method`, `solver` and `initialguess` objects of the call, at the same time.
    None of them may write to shared data. The preconditioner `P` of `GMRES(; preconditioner = P)`
    does: the tasks share it, and a solve writes to it.

With `threads = true`, the solution, the `retcode`, the `stats` and the record of each member equal
those of the serial run, unless a solve starts from the state that an earlier solve left, as with
`initialguess = NoInitialGuess()`, which is the generic `default_iguess`, or with
`solver = Newton(; reuse = k, keep_factor = true)`. A run carries that state from one member to
the next, the threaded one only within a task. The solutions then agree within the solver's
tolerance as long as no member fails and each solve converges to the same root from either state,
and the `stats` may differ. With `NoInitialGuess()`, a step equation with several roots can give
another solution, and a `NaN` that a failed member leaves can make the next members of the serial
run, or of the task, fail too. The order of the warnings of different members is not fixed. A task
stops at its first member that throws, in the vector field or by `on_failure = :error`. The call
waits until every task has ended, and then throws the exception of the failed member with the
lowest number; its cause in the exception stack is the `TaskFailedException` with the backtrace of
the task. An `InterruptException` in the calling task ends that wait, and the other tasks run on
to their end.

An ensemble takes no callback, and its members share one problem type and the axes of the
initial state; anything else raises an `ArgumentError` before the first step of any member. The
members — or, with `threads = true`, the members of each task — share one integrator built from
the first member: `initmethod`, `CacheDict`, `default_solver` and, for a solver, `default_options`
run once, or once per task with `threads = true`, and always for the first member. So none of them
may depend on member data, such as a parameter or an initial state: the method that `initmethod`
returns, its caches, and the solver with its options are built from the first member for every
member.
"""
function integrate(problem::AbstractProblem, method::GeometricMethod; kwargs...)
    solve!(init(problem, method; kwargs...))
end

function integrate(problems::EnsembleProblem, integratormethod::GeometricMethod;
        on_failure = :warn, record = nothing, callback = nothing, threads = false, kwargs...)
    check_on_failure(on_failure)
    callback === nothing ||
        throw(ArgumentError("callback is refused: an ensemble takes no callback"))
    threads isa Bool ||
        throw(ArgumentError("threads = $(repr(threads)) is refused: it takes true or false"))
    threads && haskey(kwargs, :caches) &&
        throw(ArgumentError("caches is refused: with threads = true each task of an ensemble " *
                            "builds its own caches"))
    # each member's problem is built once: `EnsembleProblem` builds it at each access
    members = collect(problems)
    check_members(members)

    solutions = Solution(problems)
    build() = GeometricIntegrator(first(members), integratormethod; kwargs...)
    int = build()
    check_member_records(record, solutions, int)

    if threads
        ntasks = min(Threads.nthreads(), length(members))
        integrate_tasks!(solutions, members, int, build, ntasks; on_failure, record)
    else
        integrate_members!(solutions, members, int, eachindex(members); on_failure, record)
    end

    return solutions
end

# Integrates the members `indices` one after another on the views of `int`, up to the first one
# that throws.
function integrate_members!(solutions, members, int, indices; on_failure, record)
    for i in indices
        solve!(init(solutions[i], memberintegrator(int, members[i]); on_failure,
            record = record === nothing ? nothing : record[i]))
    end
    return nothing
end

# Integrates the members in `ntasks` tasks, `1 ≤ ntasks ≤ length(members)`, each on a contiguous
# chunk of nearly equal length. The first task uses `int`, and each other task an integrator of its
# own from `build()`. Every task ends before the exception of the first failed one is thrown. The
# chunks are in the order of the members and each stops at its first failure, so that exception is
# the one of the failed member with the lowest number.
function integrate_tasks!(solutions, members, int, build, ntasks; on_failure, record)
    n = length(members)
    tasks = map(1:ntasks) do k
        chunk = ((k - 1) * n ÷ ntasks + 1):(k * n ÷ ntasks)
        Threads.@spawn integrate_members!(
            solutions, members, k == 1 ? int : build(), chunk; on_failure, record)
    end
    foreach(task -> wait(task; throw = false), tasks)
    failed = findfirst(istaskfailed, tasks)
    failed === nothing && return nothing
    # a `throw` inside the `catch` keeps the `TaskFailedException`, which shows the backtrace of
    # the task, as the cause of the member's own exception
    try
        wait(tasks[failed])
    catch
        throw(last(current_exceptions(tasks[failed])).exception)
    end
end

# The record of an ensemble is `nothing` or a vector with an entry per member, each one the record
# of a single run. Two members with one vector are refused, because the later run would overwrite
# the statuses of the earlier one.
check_member_records(::Nothing, solutions, int) = nothing

function check_member_records(records, solutions, int)
    n = length(solutions)
    records isa AbstractVector && axes(records, 1) == 1:n ||
        throw(ArgumentError("record is refused: an ensemble takes nothing or an " *
                            "AbstractVector with one record per member, whose axis is 1:$(n), " *
                            "got a $(summary(records))"))
    member = IdDict{Any, Int}()
    for (i, solution) in enumerate(solutions)
        record = records[i]
        check_record(record, solution, int, 1, ntime(solution), "record[$(i)]")
        record === nothing && continue
        j = get!(member, record, i)
        j == i ||
            throw(ArgumentError("record[$(i)] is refused: it is the same vector as " *
                                "record[$(j)], and each member needs its own"))
    end
    return nothing
end

"""
    memberintegrator(int, member)

The integrator of one member of an ensemble: the view of `int`, the integrator that
`integrate(ensemble, method)` builds from the first member, that integrates the problem `member`.
The ensemble calls it once per member, in the order of the members, after it checks the members,
and integrates the member with the integrator that it returns. With `threads = true`, the ensemble
builds one integrator per task, `int` is that of the member's task, several tasks call
`memberintegrator` at the same time, and the order of the calls is that of the members only within
a task.

The method for a `GeometricIntegrator` returns a `GeometricIntegrator` with the problem `member`
and the method, the caches, the solver and the initial guess of `int`, shared and not copied.
A package whose integrator type is no `GeometricIntegrator`, such as an integrator that wraps a
sub-integrator, adds a method for its type:
`GeometricIntegratorsBase.memberintegrator(int::MyIntegrator, member) = …`. A method whose
member view differs from the default adds a method for `GeometricIntegrator{<:MyMethod}`; the
default leaves `member` untyped, so that method is the more specific one. An integrator type
without a method raises a `MethodError` of `memberintegrator`.
"""
function memberintegrator(int::GeometricIntegrator, member)
    GeometricIntegrator(member, method(int), caches(int), solver(int), iguess(int))
end

# The members of an ensemble, or of one of its tasks, share one integrator, and so its caches and
# the type of its solver, and every integrator is built from the first member: each member has the
# first member's problem type and the axes of its initial state.
function check_members(members::AbstractVector)
    member₁ = first(members)
    axes₁ = map(axes, initial_conditions(member₁))
    for (i, member) in enumerate(members)
        typeof(member) === typeof(member₁) ||
            throw(ArgumentError("the members of an ensemble share one integrator: member " *
                                "$(i) has the problem type $(typeof(member)), member 1 " *
                                "$(typeof(member₁))"))
        map(axes, initial_conditions(member)) == axes₁ ||
            throw(ArgumentError("the members of an ensemble share one integrator: the " *
                                "initial state of member $(i) has the axes " *
                                "$(map(axes, initial_conditions(member))), that of member 1 " *
                                "$(axes₁)"))
    end
    return nothing
end

"""
Performs one integration step of an integrator.

The generic step of an integrator with a solver calls `solve_step!`, then
`update!(sol, params, nlsolution(int), int)`, and returns the status of the solve. A method
that defines its own `integrate_step!` and solves returns the `GeometricSolvers.SolverStatus`
of `solve_step!`: for an integrator with a solver, `integrate!` raises an `ErrorException` on any
other return value, so that a failed solve cannot go unreported.
"""
function integrate_step! end

# The generic step. An integrator with a solver solves and updates. An integrator without one
# implements no `integrate_step!` for the problem at hand, and so does not support it. Without
# this rejection the failure surfaces as whatever exception the first unimplemented piece of the
# machinery happens to raise — a `MethodError` from deep inside the time stepping loop, or, where
# a method's `initial_guess!` is not constrained to the problem types it implements, a
# `FieldError` from the cache — none of which say what is wrong. Methods that do use a nonlinear
# solver are caught earlier, by the same check in `initsolver`, so the wording here is that of
# `src/solvers.jl` verbatim: the rejection reads the same for every method, whether or not it
# solves.
function integrate_step!(sol, history, params, int::GeometricIntegrator)
    solver(int) === nothing && throw(ArgumentError(string(
        nameof(typeof(method(int))), " does not support problems of type ",
        nameof(typeof(equation(problem(int)))), ".")))
    status = solve_step!(int, sol, params)
    update!(sol, params, nlsolution(int), int)
    return status
end

"""
    internal_variables(::GeometricIntegrator)

Return a `NamedTuple` containing the internal variables of an integrator to
store in a [`SolutionStep`](@ref). The default method returns an empty
`NamedTuple()`. Note that `solutionstep` dispatches on
`internal_variables(method(int), problem(int))`.
"""
internal_variables(::GeometricIntegrator) = NamedTuple()
internal_variables(::Nothing) = NamedTuple()
