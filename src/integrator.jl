
"""
GeometricIntegrator

Collects all data structures needed by an integrator:

* `problem`: [`EquationProblem`](@ref) to solve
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
} <: AbstractIntegrator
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
    solver = initsolver(solvermethod, method, caches, p;
        merge(default_options(method, problem), options)...)
    GeometricIntegrator(problem, method, caches, solver, iguess)
end

# The prototype of the parameters of a step, `(sol, params, withoutsolver(int))`, of exactly the
# types that `integrate!` passes at each step. Only a GeometricSolvers solver is typed by it, so
# for any other `solvermethod` no solution step is built.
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
integrate(problem, method; on_failure = :warn, record = nothing, kwargs...)
integrate(ensemble::EnsembleProblem, method; on_failure = :warn, kwargs...)
integrate(integrator; on_failure = :warn, record = nothing, kwargs...)
```

Build a `GeometricIntegrator` of `method` for `problem` with the keywords `kwargs`, integrate
every time step, and return the solution. `on_failure` and `record` are those of `integrate!`,
which writes the fields `retcode` and `stats` of the solution. `integrate(integrator)` builds a
solution of the integrator's problem and passes all its keywords to `integrate!`.

An ensemble builds one integrator per member and integrates each member into its own solution,
which holds its own `retcode` and `stats`. With `on_failure = :warn`, each member warns as
`integrate!` does: a `NONFINITE` or `SINGULAR` status or a `NaN` ends only that member's run, the
next member runs, and the warnings back off per member; with `:error`, the first failure throws.
An ensemble takes no record.
"""
function integrate(problem::AbstractProblem, method::GeometricMethod;
        on_failure = :warn, record = nothing, kwargs...)
    integrator = GeometricIntegrator(problem, method; kwargs...)
    integrate(integrator; on_failure, record)
end

function integrate(problems::EnsembleProblem, method::GeometricMethod;
        on_failure = :warn, record = nothing, kwargs...)
    check_on_failure(on_failure)
    record === nothing ||
        throw(ArgumentError("record is refused: an ensemble takes no record"))

    solutions = Solution(problems)

    for (problem, solution) in zip(problems, solutions)
        integrator = GeometricIntegrator(problem, method; kwargs...)
        integrate!(solution, integrator; on_failure)
    end

    return solutions
end

"""
Performs one integration step of an integrator.

The generic step of an integrator with a solver calls `solve_step!`, then
`update!(sol, params, nlsolution(int), int)`, and returns the status of the solve. A method
that defines its own `integrate_step!` and solves returns the `GeometricSolvers.SolverStatus`
of `solve_step!`: `integrate!` reads any other return value as no status, so a failed solve
would then go unreported.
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
```julia
internal_variables(::Integrator) = NamedTuple()
```
Returns a `NamedTuple` containing all internal variables of an integrator that
shall be stored in an [`SolutionStep`](@ref). If there is no method for a
specific integrator implemented an empty `NamedTuple()` is returned.
"""
internal_variables(::GeometricIntegrator) = NamedTuple()
internal_variables(::Nothing) = NamedTuple()
