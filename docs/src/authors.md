```@meta
CurrentModule = GeometricIntegratorsBase
```

# Writing an Integrator

This page is for the author of an integration method in a package that builds on
GeometricIntegratorsBase. It lists the functions that a method implements, the contract of the
status of a step, the iteration interface of a run, and the conformance test that checks a method
against the protocol. The integrators of this package, such as `ImplicitEuler` in
`src/integrators/implicit_euler.jl`, serve as examples.

## The protocol

A method is a type below `GeometricMethod`, in the family of the problems that it integrates:
`ODEMethod`, `PODEMethod`, `HODEMethod`, `IODEMethod`, `LODEMethod`, `SODEMethod`, one of the
DAE families or `DELEMethod`. An integrator is a `GeometricIntegrator` with the fields `problem`,
`method`, `caches`, `solver` and `iguess`. A method adds methods of these functions for its own
type, as it needs them. Each function of the table but `residual!` and `update!` has a generic
method in this package.

| function | what a method gives |
|:--|:--|
| `default_solver(method)` | the nonlinear solver method, such as `GeometricSolvers.Newton()`; the generic method gives `nothing`, for a method that solves no nonlinear system |
| `default_options(method, problem)` | the options of the solver; the caller's options are merged into them |
| `initsolver(solver, method, caches, p; options...)` | the solver, built once at construction; a method overrides it only where the solver depends on the element type of the problem or on an option |
| `solversize(method, problem)` | the size of the nonlinear system, which scales the default `f_abstol` |
| `Cache{ST}(problem, method)` and `CacheType(ST, problem, method)` | the cache of the data type `ST`, and its type |
| `nlsolution(cache)` | the vector of the unknowns of the nonlinear system in the cache |
| `default_iguess(method)` | the initial guess or extrapolation that the integrator holds in its field `iguess`, such as `HermiteExtrapolation()`; the generic method gives `NoInitialGuess()` |
| `initial_guess!(sol, history, params, int)` | the start of the nonlinear solve in `nlsolution(int)`, from the history of the step and `iguess(int)`, before each step; the generic method does nothing |
| `residual!(b, x, sol, params, int)` | the residual of the nonlinear system at `x` |
| `update!(sol, params, x, int)` | the new solution from the solution `x` of the nonlinear system |
| `integrate_step!(sol, history, params, int)` | one step; the generic step calls `solve_step!(int, sol, params)` and then `update!` |
| `step_parameters(solver, view)` | the prototype of the parameters of a step, for a method that passes an extra element such as a stage index |
| `initmethod(method, problem)` | the method that integrates `problem`, where the caller's method stands for another one |
| `internal_variables(method, problem)` | the internal variables that a step stores in the solution step |

A method whose step is a solve and an update defines `residual!` and `update!`, and no
`integrate_step!`. A method whose step does more, such as an explicit stage before the solve,
defines `integrate_step!` and calls [`solve_step!`](@ref) in it. A method without a solver
defines `integrate_step!` and leaves `default_solver` at `nothing`.

The residual receives the integrator without its solver, [`withoutsolver(int)`](@ref
withoutsolver), as the last of the parameters `(sol, params, withoutsolver(int))`, so that the
type of the solver does not contain itself. Every `residual!`, `components!` and `update!` that
dispatches on `GeometricIntegrator{<:M, <:P}` accepts the view unchanged.

```@docs
GeometricMethod
ProjectionMethod
GeometricIntegrator
CacheDict
default_extrapolation
needs_vectorfields
ispoissonmethod
ismetriplecticmethod
internal_variables(::GeometricIntegrator)
GeometricIntegratorsBase.GeometricBase.interface_violations(::GeometricMethod)
```

### The solver of a method

`default_solver(method)` takes the method alone: a solver that depends on the method only is its
answer. [`default_options`](@ref) takes the method and the problem. A solver that depends on the
element type of the problem or on an option is built by a method of [`initsolver`](@ref) for the
author's own method type. `initsolver` is public and not exported, so the method is written as
`GeometricIntegratorsBase.initsolver(…) = …`, and it types `solver` as well as `method`, for
example as `solver::GeometricSolvers.NonlinearMethod`.

### Refused problems

A method that does not implement a problem type refuses it: `integrate(prob, method)` raises an
`ArgumentError` whose message names the equation of the problem and the method, the method as the
caller passes it or as `initmethod(method, prob)` returns it. The generic `initsolver` raises
this refusal for a method with a solver that has no cache for the problem, and the generic
`integrate_step!` for a method without a solver that defines no `integrate_step!` for it. Where
`initmethod(method, prob)` itself throws, its exception is the refusal, and the message names the
method as the caller passes it. The conformance test checks this rule under the name `:refused`.

## The status of a step

The step of an integrator with a solver returns the `GeometricSolvers.SolverStatus` of its solve:
the generic `integrate_step!` returns that of `solve_step!`, and a method that defines its own
`integrate_step!` returns it too. For an integrator with a solver, any other return value raises
an `ErrorException`, so that a failed solve cannot go unreported. For an integrator without a
solver, a returned `SolverStatus` is the status of the step and any other value is no status, and
`step!` then returns `nothing`.

The loop of `integrate!` acts on the status of each step. A `NONFINITE` or `SINGULAR` status ends
the run, before the step is copied into the solution. A `MAXITERS`, `STALLED` or
`LINESEARCH_FAILED` status warns at the failures 1, 2, 4, 8, … of a run under
`on_failure = :warn`, and the run goes on. Under `on_failure = :error`, a step with any of these
five codes ends the run with an `ErrorException`. The fields `retcode` and `stats` of the
solution hold the outcome of the run.

```@docs
integrate_step!
step_parameters
integrate
integrate!
```

## The iteration interface

A run can be taken step by step. `init(problem, method)` returns an [`IntegratorRun`](@ref)
before its first step, `step!(run)` takes one step and returns its status, and `solve!(run)`
takes the remaining steps and returns the solution. `integrate(problem, method)` is
`solve!(init(problem, method))`. An integrator type of another package, such as a wrapper of a
`GeometricIntegrator`, subtypes `AbstractGeometricIntegrator` and implements the functions that
`init` and `integrate!` call on an integrator: `problem`, `method`, `cache`, `initial_guess!` and
`integrate_step!`, and `solver` where it has a solver. `init(solution, integrator)` and
`init(integrator)` then build its run.

`integrate(ensemble, method)` builds one integrator from the first member of the ensemble, and
integrates each member with the view that `memberintegrator(int, member)` returns. The method for a
`GeometricIntegrator` shares the method, the caches, the solver and the initial guess of the
integrator, and carries the member's problem. An integrator type that is no `GeometricIntegrator`,
such as an integrator that wraps a sub-integrator, adds a method of `memberintegrator` for its type;
without one, an ensemble raises a `MethodError` of `memberintegrator`. With `threads = true`, the
ensemble builds one integrator per task, each from the first member, and calls `memberintegrator`
from several tasks at the same time, so a method of it must not write to shared data. The order of
the calls is that of the members only within a task.

A run of an `AbstractGeometricIntegrator` whose first step is 1 calls `reset!(int)` once, after
it checks its arguments and builds the solution step, before its first step, so that a run that
throws on an argument or a keyword resets no cache; a run whose first step is after 1 continues
the solution and calls no `reset!`. The method for a `GeometricIntegrator` calls `reset!(cache)`
on each of its caches, so a cache that carries a state from one step to the next, such as a
value of the previous step, adds a method of `reset!` for its type that clears that state, and
each run from the first step, each member of an ensemble included, then starts from the same
state. An integrator type that holds another integrator, or a cache outside its `caches`, adds a
method of `reset!` that resets them; the method for any other `AbstractGeometricIntegrator` does
nothing. A run of an `AbstractIntegrator` that is no `AbstractGeometricIntegrator` calls no
`reset!`.

```@docs
AbstractGeometricIntegrator
IntegratorRun
init(::GeometricSolution, ::AbstractGeometricIntegrator, ::Int, ::Int)
step!(::IntegratorRun)
solve!(::IntegratorRun)
memberintegrator
reset!(::GeometricIntegrator)
```

## Solution steps

```@autodocs
Modules = [GeometricIntegratorsBase]
Pages   = ["solutionstep.jl"]
Order   = [:type, :function]
```

## The conformance test

The submodule `GeometricIntegratorsBase.Conformance` checks a method against the protocol on the
author's problems: [`conformance_violations`](@ref
GeometricIntegratorsBase.Conformance.conformance_violations) returns the violations, and
[`test_conformance`](@ref GeometricIntegratorsBase.Conformance.test_conformance) runs one `@test`
per check and problem. The checks are the interface of the method, the refusal of each problem of
`unsupported`, the solution and the status of each problem of `supported`, a `Float32` problem
among `supported`, and, where `convergence` is given, the order of convergence.

In the tests of a package that defines a method `MyMethod` of order 2 for ODEs, with its own
functions `ode(T; timestep)`, which builds an `ODEProblem` of the data type `T` with a default
time step or the given one, `pode(T)`, which builds a `PODEProblem`, and `exact_solution(prob)`,
which returns the exact solution of a problem:

```julia
using Test
using GeometricIntegratorsBase.Conformance: conformance_violations, test_conformance

@testset "MyMethod" begin
    test_conformance(MyMethod(), [ode(Float64), ode(Float32)];
        unsupported = [pode(Float64)],
        convergence = (; order = 2, problem = Δt -> ode(Float64; timestep = Δt),
            reference = exact_solution))
end

# the violations as data, empty for a conforming method
conformance_violations(MyMethod(), [ode(Float64), ode(Float32)]; unsupported = [pode(Float64)])
```

```@autodocs
Modules = [GeometricIntegratorsBase.Conformance]
```

## The old names

GeometricIntegratorsBase 0.8.0 removes these eight names of 0.7. The options of the
solver that 0.8 removes, and their replacements, are in the table of the removed options in the
[Release Notes](@ref).

| old name | new name |
|:--|:--|
| `solve_with_status!` | `solve_step!(int, sol, params)`, which returns the `GeometricSolvers.SolverStatus` of the step |
| `check_solver_status` | none: `integrate_step!` returns the status, and the loop of `integrate!` acts on it with `on_failure` |
| `NonlinearSolverException` | none: a failed step is a status; under `on_failure = :error`, `integrate!` throws an `ErrorException` |
| `issolvermethod` | none: `solver` is `nothing` or a `GeometricSolvers.NonlinearMethod`, and any other value is refused with an `ArgumentError` |
| `default_linesearch` | the globalization of the solver that `default_solver` returns, such as `GeometricSolvers.Newton(; globalization = GeometricSolvers.Backtracking())` |
| `DEFAULT_F_STALL_WINDOW` | none: the option `max_stalls` of GeometricSolvers |
| `solverstate` | none: the field `solver` holds the `GeometricSolvers.NonlinearSolver` that `initsolver` builds |
| `NoSolver` | `nothing`, as the solver of a method that solves no nonlinear system |
