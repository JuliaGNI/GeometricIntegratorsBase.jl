# Release Notes

All notable changes to GeometricIntegratorsBase.jl.

This package is pre-1.0, so *every* minor release is potentially breaking in the sense of
[SemVer](https://semver.org) for `0.x` versions. The sections below name what actually changed,
so that a compat-only bump can be told apart from an interface change.


## 0.9.0

### Breaking Changes

* **The new exports conflict with a package that defines the same names and re-exports this
  package.** The names are `AbstractSplittingMethod`, `AbstractCompositionMethod`, `Splitting`,
  `SplittingCache`, `Composition`, `CompositionIntegrator`, `ExactSolution`, `LieA`, `LieB`,
  `Strang` and `Marchuk`. Such a package must import them from here instead: otherwise the two
  exports conflict, and the name is undefined for its users. GeometricIntegrators 0.22.1 is such a
  package. No public name of 0.8.7 is removed.

### New Features

* **Splittings and compositions of explicit methods integrate data of dual numbers.** So
  `ForwardDiff.derivative` and its nested calls differentiate a solution by the initial state. The
  weights take the value type of the dual numbers, because they do not depend on the data.
* **Add the public function `weighttype(T)`.** It returns the floating-point type of the weights of a
  splitting for data of the real element type `T`. An integrator that calls
  `coefficients(splitting, r, T)` itself passes `weighttype(datatype(problem))`, because
  `coefficients` refuses a dual type. The function is not exported.
* **`Composition(method, splitting)` integrates problems with one vector field.** On an `ODEProblem`,
  a `PODEProblem`, a `HODEProblem` and every other deterministic `EquationProblem` that `method`
  integrates, except a `DELEProblem`, a step takes one step of `method` per weight of `splitting`,
  each from the end of the one before. A symmetric method of order 2 with the weights
  `a, 1 - 2a, a`, `a = 1 / (2 - 2^(1/3))`, has order 4, also where the equation depends on time. On
  these problems, `solvers` and `initialguesses` are tuples with one entry, which reaches the
  innermost method of nested compositions. A `DELEProblem`, a tuple of methods, `ExactSolution` and
  times of a type that is no `AbstractFloat` raise an `ArgumentError` at construction. On any other
  problem, a composition does not cover a method that computes its step from the states of the
  history, and does not refuse it.
* **Splittings evaluate no vector field at the states of the solution.** `needs_vectorfields` is
  `false` for every `AbstractSplittingMethod`, for `Splitting` and for `ExactSolution`, and for a
  `Composition` whose methods all have it. Their solutions do not change, and variables such as `q̇`
  of the solution step are zero.
* **Add the splitting and composition infrastructure of GeometricIntegrators.** The package now
  defines and exports `AbstractSplittingMethod`, `AbstractCompositionMethod`, `Splitting`,
  `SplittingCache`, `Composition`, `CompositionIntegrator`, `ExactSolution` and the elementary
  splittings `LieA`, `LieB`, `Strang` and `Marchuk`, with no added dependency, so that a package can
  build a splitting integrator without GeometricIntegrators.
* **Splitting methods extend `GeometricBase.coefficients`.** `coefficients(splitting, r, T)` returns
  the piece indices and the weights of the stages for `r` pieces, in the floating-point type `T` and
  without stages of zero weight. An invalid `r` or `T` raises an `ArgumentError`.
* **Add the public functions `compress_stages` and `merge_status`.** `compress_stages` merges
  adjacent stages of one piece, for integrators that solve each piece exactly, and `Splitting`
  applies it, so `Strang` on two pieces takes 3 stages and not 4. `merge_status` folds the solver
  statuses of an integrator that solves more than once per step.
* **`CompositionIntegrator` runs ensembles, resets its sub-integrators and takes a `record`.** It
  has methods of `memberintegrator` and `reset!`, and it accepts a `record` where a sub-integrator
  has a solver.
* **Add the public function `needs_vectorfields(method)`, `true` by default.** A method that needs no
  vector field at the states of the solution step returns `false`. `solutionstep` and `integrate!`
  then evaluate none there, and set variables such as `q̇` of the solution to zero. The function is
  not exported. `GeometricBase.interface_violations(::GeometricMethod)` checks it for throwing and
  for a `Bool` return value.

### Changed

* **`ExplicitEuler`, `SymplecticEulerA` and `SymplecticEulerB` start without a backward
  extrapolation.** `default_extrapolation` returns `NoExtrapolation()` for them, which saves the
  vector-field evaluations of the extrapolation before the first step. These methods read no
  history, so their solutions do not change.


## 0.8.7

### New Features

* **Export `ispoissonmethod` and `ismetriplecticmethod` method traits.** Both traits default to
  `false` for `GeometricMethod` instances and types, allowing downstream integrators to declare
  support for `PoissonODEProblem` and `MetriplecticODEProblem` without type piracy.
* **Extend ODE extrapolations to `PoissonODEProblem`, `MetriplecticODEProblem`, and
  `SODEProblem`.** `EulerExtrapolation` (including the 6-argument `extrapolate!`),
  `MidpointExtrapolation`, `HermiteExtrapolation`, and `NormalizedHermiteExtrapolation` now accept
  these single-variable problem types without widening `ProblemODE`, and 4-argument
  `EulerExtrapolation` `extrapolate!` accepts both scalar `.t` (such as `State`) and
  `TimeVariable` `.t` (such as `SolutionStep`).
* **Guard vector-field and extrapolation initial-guess evaluations on `hasinitialguess(problem)`.**
  Problems without an initial-guess vector field now zero-fill vector-field buffers during
  `solutionstep`, `initialize!`, and `integrate!` (while `DELEProblem` keeps its finite-difference
  `compute_vectorfields!`), and ODE-family problems (`AbstractProblemODE`, `SODEProblem`,
  `PoissonODEProblem`, and `MetriplecticODEProblem`) fall back to constant extrapolation with no
  warning during extrapolation calls.

### Compatibility

* **Raise the `[compat]` bound on `GeometricEquations` to `"0.21.11"`.** This provides
  `PoissonODEProblem`, `MetriplecticODEProblem`, and `hasinitialguess`.


## 0.8.6

### New Features

* **Add `AbstractDiscreteGradient` and `discrete_gradient!` for discrete-gradient integrators.**
  `GeometricIntegratorsBase` now defines and exports the abstract supertype
  `AbstractDiscreteGradient` and the generic function `discrete_gradient!`, with no added package
  dependencies, so downstream packages can share one discrete-gradient interface and extend it with
  concrete discrete-gradient rules.

### Documentation

* The "Dependencies" pages ("Equations", "Problems" and "Solutions") link to the published
  manuals of GeometricEquations and GeometricSolutions via `DocumenterInterLinks` (`@extref`)
  instead of rendering their docstrings with `@docs` and `@autodocs` blocks (closes K1). The
  manual build adds GeometricSolutions to `InterLinks`, removes both upstream packages from
  `modules`, and drops the unused `GeometricSolutions` dependency from `docs/Project.toml`, so
  the GeometricIntegratorsBase manual no longer parses or duplicates upstream docstrings and
  remains decoupled from docstring changes upstream. Docstrings in this package that reference
  `GeometricEquations` types use `@extref` links accordingly. No API, signature or runtime
  behaviour changes.
* **Render the core integrator and `SolutionStep` docstrings in the "Writing an Integrator" page
  and enforce missing-docstring checks.** The manual now includes `GeometricMethod`,
  `ProjectionMethod`, `GeometricIntegrator`, `CacheDict`, `default_extrapolation`,
  `internal_variables(::GeometricIntegrator)`,
  `GeometricBase.interface_violations(::GeometricMethod)`, and `SolutionStep` with its methods,
  resolving all missing-docstring warnings and publishing those bindings in `objects.inv` for
  downstream `DocumenterInterLinks` (`@extref`) links. The manual build adds `GeometricBase` to
  `InterLinks` for `@extref GeometricBase.State` links and drops `warnonly = [:missing_docs]`,
  while the `SolutionStep`, `current`, `previous`, `GeometricBase.reset!`, and `internal_variables`
  docstrings match the current implementation; no API, signature, or runtime behaviour changes.


## 0.8.5

### Compatibility

* GeometricSolutions compat widens from `"0.7.4"` to `"0.7.4, 0.8"`. The one breaking change of
  GeometricSolutions 0.8, the removal of the type parameter `N` of `TimeSeries`, does not reach this
  package: it reads the number of steps through `ntime` and names no `TimeSeries` type anywhere. A
  compat-only change; no behaviour, signature or result changes.
* The lower bound of CommonSolve rises from 0.2.4 to 0.2.9, the first release that declares `init`,
  `step!` and `solve!` public. The package imports the three names, and its ExplicitImports test
  refuses every non-public import outside its list of exceptions, so the test failed at the old
  bound. No behaviour, signature or result changes.

### New Features

* `integrate(ensemble, method; record = [r₁, r₂, …])` writes the status of each step of each member
  of an `EnsembleProblem`: `record` holds one entry per member, in the order of the members, and
  each entry is `nothing` or a vector that follows the rules of the `record` of a single run. A
  container of another form, such as one flat vector of statuses, an entry that a single run
  refuses, and one vector for two members raise an `ArgumentError` before the first step of any
  member, and the message for an entry names it, such as `record[3]`. Until now an ensemble
  refused every `record`, so the status of a single step of a member was lost. An ensemble still
  takes no `callback`.
* `integrate(ensemble, method; threads = true)` runs the members of an `EnsembleProblem` on several
  threads, in `min(Threads.nthreads(), n)` tasks for `n` members, each with an integrator of its
  own; the default, `threads = false`, runs them one after another as before. With the methods
  of this package and their default options, each member gets the solution, the `retcode`, the
  `stats` and the record of the serial run. When a member throws, the call waits for every task and
  then throws the exception of the failed member with the lowest number. The functions of the
  problem run in several tasks at the same time and must not write to shared data.
  `threads = true` refuses the keyword `caches`.

### Documentation

* The page "Output during a Run" documents the `callback` of `integrate` and `integrate!`: what it
  receives and when a run calls it. Its example is a progress bar, written as a callback of a few
  lines that needs no further package.

### Tests

* Add `test/quality/explicit_imports.jl` running `ExplicitImports.test_explicit_imports` in the
  `core` group, remove eight stale explicit imports from `src/GeometricIntegratorsBase.jl` (and the
  unused `Unicode` dependency from `Project.toml`), and import `initialtime` directly from
  `GeometricBase` in `test/extrapolation/extrapolation.jl`.
* Replace the per-file allocation helpers with a shared `min_allocated` function barrier in
  `test/helpers/allocations.jl` that warms up once and returns the minimum byte count across 5
  readings by default (positional `n` supported for explicit sample counts). All 9 pre-existing
  allocation assertions across `test/cache.jl`, `test/integrate.jl`, `test/integrator.jl`,
  `test/solutionstep.jl` and `test/solvers.jl` now read through `min_allocated`, alongside unit
  tests for `min_allocated` in `test/cache.jl`, positive allocation controls in each file, and a
  zero-allocation check on single-variable `update!` in `test/solutionstep.jl`.


## 0.8.4

### Fixes

* `MidpointExtrapolation` extrapolates correctly from an initial time away from `t = 0`. The
  state-level `extrapolate!(newsol, oldsol, problem, extrap)`, which `initialize!` calls, and
  `solutionstep!` for a PODE split an extrapolation into steps of at most `extrap.Δt` (default 1).
  Their loop compared the absolute times `t + Δt` and `newsol.t` in place of the distances from
  the start, so an extrapolation by a short step from `t₀ = 1.05` back to `1.045` took unit steps
  through `0.05` and `-0.95`. For the harmonic oscillator, the error of that step was `7·10⁻⁹`
  with the default `s = 5` and `0.25` with `s = 0`, and from `t₀ = 10` it was `2·10⁴` and `60`;
  a forward step from a negative `t₀` failed the same way. The loop now
  compares `|t + Δt - t₀|` with `|newsol.t - t₀|`. `integrate` calls `initialize!` only at the
  initial time of the problem, so a problem that starts at `t = 0` was not affected. The new
  `test/extrapolation/midpoint.jl` extrapolates the harmonic oscillator from `t₀ = 1.05`, `10` and
  `-1.05` by `h = 0.005`, through `initialize!` for an ODE and a PODE and through `solutionstep!`
  for a PODE forward and backward, and checks the error against a bound derived from the order
  and the rounding of the method, for `s = 0` and `s = 5`.


## 0.8.3

### New Features

* A run of an `AbstractGeometricIntegrator` whose first step is 1 starts from reset caches:
  `IntegratorRun`, and so `init`, `integrate!(sol, int)`, `integrate(int)`,
  `integrate(problem, method)` and each member of `integrate(ensemble, method)`, calls
  `reset!(int)` once after it checks its arguments and builds the solution step, before its
  first step, so that a run that throws on an argument or a keyword resets no cache. A run whose
  first step is after 1, such as `integrate!(sol, int, 6, n)`, continues the solution and calls no
  `reset!`, and a run of an `AbstractIntegrator` that is no `AbstractGeometricIntegrator` calls
  none either. `reset!(int::GeometricIntegrator)` calls `reset!` on the cache of the working
  type and on the cache of every other data type of its `CacheDict`, and `reset!` of any other
  `AbstractGeometricIntegrator` does nothing. A cache that carries a state from one step to the
  next adds a method of `reset!` for its type, so that a second run on one integrator, and each
  member of an ensemble on the shared caches, starts from the same state as the first run. An
  integrator type that holds another integrator adds a method that resets it. Each one-argument
  method of `reset!` for a cache now runs at the start of such a run.


## 0.8.2

### New Features

* The public, unexported hook `memberintegrator(int, member)` builds the integrator of one member
  of an ensemble from the integrator `int` that `integrate(ensemble, method)` builds from the
  first member. The ensemble calls it once per member, after it checks the members. Its method
  for a `GeometricIntegrator` is the view that the ensemble built before: the member's problem with
  the method, the caches, the solver and the initial guess of `int`, shared. A package whose
  integrator type is no `GeometricIntegrator`, such as an integrator that wraps a sub-integrator,
  adds a method for its type, so that its ensemble keeps the extra fields; an integrator type
  without a method raises a `MethodError` of `memberintegrator`.
* `solutionstep(int, sol; kwargs...)`, which builds the `SolutionStep` of the integrator `int`
  from one entry `sol` of a solution, such as `sol[n]`, is declared `public`, not exported. A
  package that runs the step loop itself calls it as `GeometricIntegratorsBase.solutionstep` as
  part of the public API.

### Changed

* `integrate(ensemble, method)` of an integrator type that is not a `GeometricIntegrator` raises a
  `MethodError` of `memberintegrator` until that type defines a `memberintegrator` method (New
  Features). In 0.8.1 such an ensemble ran, but silently dropped the fields of the wrapper, as each
  member ran as a plain `GeometricIntegrator`.


## 0.8.1

### New Features

* The abstract type `AbstractGeometricIntegrator <: AbstractIntegrator`, the new supertype of
  `GeometricIntegrator`. `init(solution, integrator)` and `init(integrator)` take any subtype of
  it, not only a `GeometricIntegrator`: an integrator type of another package, such as a wrapper
  of a `GeometricIntegrator`, that subtypes `AbstractGeometricIntegrator` needs no `init` methods
  of its own. The supertype is owned here, so these methods are no type piracy on CommonSolve's
  `init` and GeometricBase's `AbstractIntegrator`.

### Documentation

* The page "Writing an Integrator" documents the protocol of a method for its author: the
  functions that a method implements, `initsolver` as the hook for a solver that depends on the
  element type of the problem or on an option, the refusal of an unsupported problem, the status
  of a step, the iteration interface `init`, `step!` and `solve!`, and the conformance test of
  the submodule `Conformance`, whose docstrings the manual now renders. It renders the docstrings
  of `integrate` and `integrate!` (`KNOWN_ISSUES.md` K20, removed), and holds the table of the
  eight names that 0.8.0 removes from the protocol, each with its replacement.


## 0.8.0

### Breaking Changes

* GeometricSolvers is the only nonlinear solver. It is a dependency, and SimpleSolvers is no
  longer one; the package extension `GeometricIntegratorsBaseGeometricSolversExt` is removed. The
  `default_solver` of `ImplicitEuler`, `ImplicitMidpoint` and `CrankNicolson` is
  `GeometricSolvers.Newton()`, and the default of every other method is `nothing`. The `solver` of
  `GeometricIntegrator` is `nothing` or a `GeometricSolvers.NonlinearMethod`; any other value,
  such as a SimpleSolvers method, a linear method, a type or `GeometricBase.NoSolver()`, raises an
  `ArgumentError`. A method that solves a nonlinear system refuses `nothing`, and a method that
  solves none refuses a GeometricSolvers method. The contract of `GeometricMethod` accepts
  `nothing` or a `GeometricSolvers.NonlinearMethod` from `default_solver`. The compat bound of
  GeometricSolvers is 0.1.5, the first release whose default Jacobian takes a `BigFloat` iterate:
  a `BigFloat` problem, which SimpleSolvers' `Newton()` integrated, integrates with the default
  solver of these three methods, where GeometricSolvers 0.1.4 threw `UndefRefError` in the
  Jacobian (`KNOWN_ISSUES.md` K16, removed).
* `GeometricIntegrator` has the five type parameters `MT, PT, CT, ST, IT` and the fields
  `problem, method, caches, solver, iguess`. The field `solverstate` and its type parameter are
  removed. `ST` is `Nothing` or the concrete type of the `GeometricSolvers.NonlinearSolver`, which
  is built when the integrator is built, typed by the parameters of a step.
* A failed step is a status, not an exception. `integrate!(solstep, int)` returns the
  `GeometricSolvers.SolverStatus` of the step, or `nothing` for an integrator without a solver. A
  step with the status `NONFINITE` or `SINGULAR` returns it before the copy of the internal
  variables, the wrapping of periodic variables and the update of the vector fields, so the state
  of a failed step never reaches `enforce_periodicity!`. The loop of `integrate!` ends the run on
  these two, with one warning that names the time step and says that the solution is valid up to
  the step before and that the entries from this step on were not updated by this run; it warns on
  `MAXITERS`, `STALLED` and `LINESEARCH_FAILED` at the failures 1, 2, 4, 8, … of one run, and goes
  on.
  `NonlinearSolverException`, `check_solver_status`, `solve_with_status!` and the extension's
  back-off are removed. The loop of `integrate!` acts on the status of every step, where
  `check_solver_status` returned it unused (`KNOWN_ISSUES.md` K5): the warnings name the time step
  and back off per run, where the extension's warnings backed off per solver and named no time
  step.
* `issolvermethod`, `default_linesearch`, `DEFAULT_F_STALL_WINDOW` and the export of `NoSolver`
  are removed. `cache`, `method` and `initialize!` are functions of this package, no longer
  SimpleSolvers' functions.
* `default_options` gives `min_iterations = 1`, the sized `f_abstol` and `f_reltol = 0` (a zero
  of the problem's data type); `f_stall_window` is no longer one of them. At GeometricSolvers'
  default `f_reltol = √eps`, the test relative to the initial residual could end a solve long
  before `f_abstol` did, and the integrators of GeometricIntegrators stopped Newton near a
  residual norm of 1e-12 and missed their accuracy bounds; with `f_reltol = 0`, `f_abstol` alone
  ends a solve. A caller's `f_reltol` still wins. The options build `GeometricSolvers.Options`,
  and a key that GeometricSolvers shares (`f_abstol`, `f_reltol`, `x_abstol`, `x_reltol`,
  `min_iterations`, `max_iterations`, `max_stalls`) passes unchanged. Each option of SimpleSolvers
  0.14 that GeometricSolvers does not share raises an `ArgumentError` that names its replacement:

  | option | replacement |
  |:--|:--|
  | `linesearch` | `solver = Newton(; globalization = Backtracking())` or another globalization |
  | `linesearch_max_iterations` | the `maxiter` of `Backtracking(; maxiter)` |
  | `linear_solver_method` | `solver = Newton(; linsolve = LUFactorization())` or another linear method |
  | `jacobian` | `solver = Newton(; jacobian = AutoForwardDiff())` or another ADTypes back end |
  | `regularization_factor` | `solver = Newton(; globalization = LevenbergMarquardt())`, the closest counterpart |
  | `f_stall_window`, `f_stall_factor` | `max_stalls`, the number of consecutive stalled steps after which GeometricSolvers stops |
  | `dogleg_radius_initial` | `solver = Newton(; globalization = DogLeg(; radius))` |
  | `dogleg_radius_shrink`, `dogleg_radius_expand`, `dogleg_radius_max`, `verbosity`, `warn_iterations`, `show_trace`, `store_trace`, `extended_trace`, `show_every`, `x_suctol`, `f_suctol`, `f_mindec`, `f_abstol_break`, `allow_f_increases`, `nan_max_iterations`, `nan_factor` | no counterpart in GeometricSolvers |

  A key that neither package has raises the `MethodError` of `GeometricSolvers.Options`. Options
  are ignored when the solver is `nothing`.
* `ImplicitEuler` and `ImplicitMidpoint` define no `integrate_step!`; the generic step solves and
  updates. `CrankNicolson` keeps its ODE and PODE steps, which evaluate the vector field at the
  old time before the solve.
* `integrate!(sol, int, n₁, n₂)`, `integrate!(sol, int)`, `integrate(int)` and
  `integrate(problem, method)` are `solve!` of an `IntegratorRun` (New Features): the body of
  `step!` is the one time-step loop of the package. The semantics of `on_failure`, `record`,
  `retcode` and `stats` do not change. The method `integrate!(sol, int, n₁, n₂, solstep,
  curstate)`, the loop that took a solution step built by its caller, is removed: such a caller
  builds the run with `init(sol, int, n₁, n₂)` and calls `solve!` or `step!` on it.
* `integrate!(solstep, int)` raises an `ErrorException` when the `integrate_step!` of an
  integrator with a solver returns anything but a `GeometricSolvers.SolverStatus`, before the
  post-processing of the step and at every value of `on_failure`. It read such a value as no
  status, so a step that did not return the status of its solve lost a failure without a
  warning. An integrator has a solver when a method of `solver` applies to it and its solver is
  not `nothing`; for an integrator without one, any value but a `SolverStatus` is still no status.
* `integrate(ensemble::EnsembleProblem, method)` builds one `GeometricIntegrator`, from the first
  member and the keywords, in place of one per member, and integrates each member with a view of
  it, `GeometricIntegrator(member, method(int), caches(int), solver(int), iguess(int))`. The view
  shares the caches and the solver and carries the member's problem, so, for a method whose
  method, caches and solver hold no member data, each member's solution equals that of
  `integrate(member, method)` with the same keywords, and each member saves the construction of
  an integrator. The members share the problem type and the axes of the initial
  state of the first member: a member of another problem type, as `EnsembleProblem` builds from
  parameters of two types and `ODEEnsemble` from initial states of two element types, or with
  initial states of other axes, raises an `ArgumentError` that starts
  `the members of an ensemble share one integrator: ` before the first step of any member. An
  ensemble refuses `callback` with an `ArgumentError`, as it refuses `record`. `initmethod`,
  `CacheDict`, `default_solver` and, for a solver, `default_options` run once, for the first
  member, where they ran once per member: a method whose `initmethod` stores member data, such
  as a parameter, in the method it returns, whose caches keep member data, or whose
  `default_solver` or `default_options` reads member data, integrates every
  member with the first member's data. No method of this package does so; the docstring of
  `integrate` states the restriction.
* `CacheDict` has the type parameters `PT, MT, CT` and the fields `problem`, `method`, `cache` and
  `caches`. The cache of `datatype(problem)` is built at construction and held in the field
  `cache`, of its concrete type: `cache(int)` and `cache(int, datatype(problem(int)))` read it
  with no lookup, inferred as that type. The cache of every other data type, such as the dual
  type of the default Jacobian, is built at its first lookup and held in `caches`, a
  `Dict{DataType, Cache}` keyed by the type alone, in place of a `Dict{UInt64, Cache}` keyed by the
  thread and the type: a run on a second thread adds no cache. `updateall!` updates the field and
  every entry of `caches` (`KNOWN_ISSUES.md` K10, rewritten).

### New Features

* `withoutsolver(int)` is the integrator `int` with the solver `nothing`, the same
  `GeometricIntegrator` type with the solver type `Nothing`. The residual of a step receives the
  parameters `(sol, params, withoutsolver(int))`, so the type of the solver does not contain
  itself, and every residual that dispatches on `GeometricIntegrator{<:M, <:P}` accepts the view
  unchanged.
* `solve_step!(int, sol, params)` solves the nonlinear system of one step with `solver(int)` and
  returns its `GeometricSolvers.SolverStatus`. The generic `integrate_step!` of an integrator with
  a solver calls it and then `update!(sol, params, nlsolution(int), int)`, and a method whose step
  does more calls it in its own `integrate_step!`. Both names are `public` and not exported.
* The status of a step is inferred as `GeometricSolvers.SolverStatus{T}`, with `T` the real type of
  the problem, in place of the extension's dynamic call through a `RefValue{Any}`.
* A run tells how it ended. Each call of `integrate!` writes its outcome into the fields `retcode`
  and `stats` of the solution once, when it returns or when a failed step or a `NaN` makes it throw
  under `on_failure = :error`, and allocates nothing per step for it. `retcode` is
  `GeometricSolutions.ReturnCode.Success` when no step failed, else the code of the first failed
  step, `NONFINITE` → `Unstable`, `SINGULAR` → `InternalLinearSolveFailed`, `MAXITERS` → `MaxIters`,
  `STALLED` → `Stalled`, `LINESEARCH_FAILED` → `InternalLineSearchFailed`; a step that ends the run,
  and a `NaN` in the state (`Unstable`), replace an earlier code. `stats` is the `IntegrationStats`
  of the call: the steps copied into the solution, the iterations and residual evaluations of the
  solves, the failed solves in all and per code, and the largest residual norm. `nresidual` is the
  sum of the `f_calls` of the solver statuses, and `f_calls` is `0` for a solver that keeps no count
  of its residual evaluations, so `nresidual` is `0` then: the default `GeometricSolvers.Newton()`,
  whose linear method is not matrix-free, keeps none, and
  `integrate(ODEProblem(...), ImplicitMidpoint())` gives `nnonliniter = 10` and `nresidual = 0`
  (GeometricSolvers 0.1.5). A method without a solver gives zero solver counts, and `Success` unless
  a `NaN` in the state ends the run. A solution that no run has written holds `Default`.
  `stats.nnonlinconvfail` counts every failed solve, also those that the warnings at the failures 1,
  2, 4, 8, … leave out (`KNOWN_ISSUES.md` K6, removed).
* `on_failure = :warn | :error` is a keyword of `integrate!` and `integrate`, for a problem, an
  integrator and an `EnsembleProblem`. `:warn`, the default, warns and ends or continues the run as
  the entry on a failed step above says. `:error` makes a step with one of the five codes above set
  `retcode` and `stats` and then throw an `ErrorException` with the text of a step that ends the
  run, before the step is copied into the solution; a `NaN` in the state of a copied step sets both
  fields and then throws an `ErrorException` with the text of the warning that `:warn` would give,
  and gives no warning itself; that step stays in the solution and counts in `naccept`. Any other
  value raises an `ArgumentError` before the first step and writes neither field. An ensemble
  integrates each member into its own solution with its own `retcode` and `stats`; under `:warn` it
  goes on past a failed member, and under `:error` the first failure throws.
* `record` is a keyword of `integrate!` and `integrate` that takes `nothing`, the default, or an
  `AbstractVector{GeometricSolvers.SolverStatus{R}}`, `R` the real type of the solution's data,
  whose axis covers the time steps of the call. Each step `n` writes its status at `record[n]`.
  A record of another type, with too short an axis, for an integrator without a solver, or for an
  ensemble raises an `ArgumentError` before the first step.
* A step status with a code that no step solve returns, such as `NOBRACKET`, which only an
  interval solve returns, raises an `ErrorException` before the step is copied, at every value of
  `on_failure`. A call of `integrate!` sets `retcode` to `Default` and `stats` to empty stats
  before its first step, so this exception, and any other exception out of a step, leaves those
  and not the fields of an earlier call into the same solution.
* SciML's iteration interface: `init`, `step!` and `solve!` of CommonSolve, extended for the
  types of this package, and `IntegratorRun`, the mutable state of one run of one integrator over
  the steps `n₁:n₂` into one solution. The four names are `public` and not exported; the `init`
  and `solve!` that GeometricSolvers imports are the same functions. `init(problem, method)`,
  `init(integrator)` and `init(solution, integrator, n₁ = 1, n₂ = ntime(solution))` run the
  checks of `integrate!` before anything is written, set the solution's `retcode` to `Default`
  and its `stats` to empty stats, build the solution step, and return a run with `n == n₁ - 1`
  and `done == false`. `step!(run)` takes step `run.n + 1` and returns its status, `nothing` for
  an integrator without a solver; the run's `retcode` and `stats` hold the outcome of the steps
  taken so far, and the solution receives both from the step that ends the run. `step!` on a run
  that has ended raises an `ArgumentError` that starts
  `step! is refused: the run has ended at n=`; `step!` and `solve!` on a run that an exception
  interrupted raise one that starts `step! is refused: the run was interrupted by an exception at
  n=`, also where the exception came at the last step. `solve!(run)` takes the remaining steps and
  returns the solution: a run stepped by hand and then solved gives the solution of a plain
  `solve!`, and `solve!` on a run that has ended changes nothing. `init` on an `EnsembleProblem`
  raises an `ArgumentError`: an ensemble has no single run, and `integrate` integrates it.
* `callback` is a keyword of `init`, `integrate!` and `integrate` for a problem or an integrator,
  `nothing` by default. A value is called as `callback(run, n, status)` once for each step `n`
  that the run copies into the solution, after the copy and the counters and before the `NaN`
  check; its return value is ignored, and an exception out of it interrupts the run. Its type is
  a type parameter of the run, so `callback = nothing` costs nothing per step.
* `step_parameters(solvermethod, view)` is `public`. A method of it for an integrator type of
  its own types the solver by parameters with an extra element, such as a stage index; the
  constructor of `GeometricIntegrator` calls it once, and a run and an ensemble call it no more.
  Its docstring states this contract.
* The submodule `GeometricIntegratorsBase.Conformance`, `public` and not exported, is the
  conformance test of a method for its author, on the author's problems. It exports
  `conformance_violations(method, supported; unsupported = (), convergence = nothing)`, which
  returns a `Vector` of `(; check, problem, detail)`, empty for a conforming method, and
  `test_conformance` with the same arguments, which runs one `@testset` named after the method
  with one `@test` per check and problem and returns it. The checks are `:interface` (the entries
  of `GeometricBase.interface_violations(method)`), `:refused` (each unsupported problem raises an
  `ArgumentError` that names the equation and the method, as the caller passes it or as
  `initmethod(method, prob)` returns it; an exception out of `initmethod` is the refusal, and
  then only the caller's name counts), `:solution` (each supported problem
  integrates to `ReturnCode.Success` with a finite `q`, and `p` where the solution has it, of the
  element type `datatype(prob)`), `:status` (`step!(init(prob, method))` returns a
  `GeometricSolvers.SolverStatus{datatype(prob)}` with a solver and `nothing` without one),
  `:float32` (a supported problem is a `Float32` problem), and `:order`, only where `convergence =
  (; order, problem, reference, timesteps = (0.1, 0.05, 0.025), atol = 0.2)` is given (each ratio
  `errᵢ / errᵢ₊₁` of the errors of consecutive timesteps lies within `atol` of
  `(Δtᵢ / Δtᵢ₊₁)^order`, which is `2^order` for the default timesteps). An exception in a check
  is a violation of that check that names its type; an `InterruptException` is thrown again. An
  empty `supported`, a `convergence` that is no `NamedTuple`, and one that lacks `order`,
  `problem` or `reference`, has another key or fewer than two timesteps, raise an
  `ArgumentError` before any problem is integrated. The common tests of the methods of this
  package run `test_conformance`, with `Float32` problems.
* `initsolver(solver, method, caches, p; options...)` is `public`, not exported, and has a
  docstring. It is the hook for a solver that depends on the element type of the problem or on an
  option: a package adds a method of `GeometricIntegratorsBase.initsolver` for its own method type.
  Its methods are unchanged.

### Compatibility

* CommonSolve is a dependency, with the compat bound 0.2.4, the first release that defines
  `step!` beside `init` and `solve!`.
* `Test` is a dependency, for the submodule `Conformance`.
* The version in `Project.toml` is 0.8.0, so that a package that resolves `main` of this
  package through a `[sources]` entry before the release meets a compat bound of 0.8.
* The compat bound of GeometricSolutions rises to 0.7.4, the first release whose
  `GeometricSolution` holds the fields `retcode` and `stats`, and that of GeometricEquations to
  0.21.9, which GeometricSolutions 0.7.4 requires. GeometricSolutions 0.6 is no longer supported.
  Before 0.7.1, the time series of a `BigFloat` problem threw
  `TypeError: in Type, in parameter, expected Int64, got a value of type BigInt` when its solution
  was built, because its range has a `BigInt` length; 0.7.1 counts the time steps as an `Int`.

### Fixes

* Inference of `integrate(problem, method)` for an abstract problem type finishes on Julia 1.14
  and 1.15-DEV. The type parameter `CT` of `GeometricIntegrator` is bounded by `CacheDict` in
  place of `CacheDict{PT, MT}`. With the dependent bound, the method lookup for the default
  constructor stalled in type intersection whenever a second constructor method matched the
  call, as the conversion of a method for partitioned problems in GeometricIntegrators does, so
  a call that is not fully inferred hung. Julia 1.13 is not affected. The constructors build `CT`
  as `CacheDict(problem, method)`, so the bound does not change the concrete type of an
  integrator; only a `GeometricIntegrator{MT, PT, CT}` written with a `CT` that is not a
  `CacheDict{PT, MT}` is accepted where it was refused. A test in `test/integrator.jl` checks
  that `CT` is bounded by `CacheDict`.
* `enforce_periodicity!` treats each solution variable in a call of its own. It looped over
  variables of different types, so a step of a problem whose variables differ in type, such as
  an IODE with its algebraic `v`, allocated 160 bytes there, and a step of a periodic IDAE 2368
  bytes, at every time step; it now allocates nothing there. Tests in `test/solutionstep.jl`
  check that it allocates nothing on the solution step of each problem type and on the wrap of a
  periodic ODE and IDAE, and the per-step test of `test/integrate.jl` runs a PODE, an HODE, an
  IODE and an LODE besides the ODE.
* A method without a solver integrates a problem whose data type has no `eps`, such as
  `Rational{BigInt}`, and each step is exact. `GeometricIntegrator` built `default_options`, which
  takes `eps(datatype(problem))`, also for `solver = nothing`, whose options are ignored, so
  `ExplicitEuler` on a `Rational{BigInt}` problem raised a `MethodError` before the first step. It
  builds the defaults only for a solver. A test in `test/integrators/explicit_euler.jl` integrates
  ten exact steps of a linear problem.

### Documentation

* The manual builds with GeometricSolutions 0.7.4. Its `GeometricSolution` docstring links to
  `ReturnCode`, a submodule of GeometricSolutions, and the `@autodocs` block of
  `docs/src/deps/solutions.md` does not recurse into submodules, so the link had no target and
  `makedocs` stopped with `Cannot resolve @ref` (`:cross_references`). The solutions page renders
  `GeometricSolutions.ReturnCode` in a `@docs` block of its own. The break came with the
  registration of GeometricSolutions 0.7.4, not with a commit here: it is an instance of
  `KNOWN_ISSUES.md` K1, which stays open.


## 0.7.6

Released from a backport branch of 0.7.5; its two changes are also part of 0.8.0.

### Fixes

* Inference of `integrate(problem, method)` for an abstract problem type finishes on Julia 1.14
  and 1.15-DEV. The type parameter `CT` of `GeometricIntegrator` is bounded by `CacheDict` in
  place of `CacheDict{PT, MT}`. With the dependent bound, the method lookup for the default
  constructor stalled in type intersection whenever a second constructor method matched the
  call, as the conversion of a method for partitioned problems in GeometricIntegrators does, so
  a call that is not fully inferred hung. Julia 1.13 is not affected. The constructors build `CT`
  as `CacheDict{PT, MT}` as before, so the concrete type of an integrator does not change; only a
  `GeometricIntegrator{MT, PT, CT}` written with a `CT` that is not a `CacheDict{PT, MT}` is
  accepted where it was refused. A test in `test/integrator.jl` checks that `CT` is bounded by
  `CacheDict`.

### Changed

* The Solutions page of the manual documents the submodule `GeometricSolutions.ReturnCode` in its
  own `@docs` block, as on `main`. A GeometricSolutions docstring links to it, and without the
  block the docs build stopped on the unresolved `@ref`.


## 0.7.5

### New Features

* The step solve `solve_with_status!` and the exception `NonlinearSolverException` are `public`
  names of GeometricIntegratorsBase, and neither is exported. A package that implements
  `integrate_step!` calls `GeometricIntegratorsBase.solve_with_status!` and catches
  `GeometricIntegratorsBase.NonlinearSolverException` without naming SimpleSolvers. Both are
  SimpleSolvers' own objects, so a caller that names `SimpleSolvers.solve_with_status!` calls the
  same function, and with GeometricSolvers loaded the extension's method is a method of it.

### Fixes

* With a GeometricSolvers method, `solve_with_status!` infers the concrete
  `GeometricSolvers.SolverStatus{R}`, with `R` the real type of the iterate, in place of the
  abstract `SolverStatus`. The extension holds the built solver as a `RefValue{Any}`, so the
  status was inferred only as abstract, and each step of a consumer paid for dynamic dispatch and
  allocations; the extension now asserts the type of the status. Results do not change.


## 0.7.4

### New Features

* The contract of `GeometricMethod` accepts a GeometricSolvers method as the `default_solver` of
  a method. With GeometricSolvers loaded, `interface_violations` gives no `:type` entry for a
  `default_solver` that answers a `GeometricSolvers.NonlinearMethod`, such as `Newton()` or
  `Fallback(Anderson(4), Newton())`, and `GeometricIntegrator(problem, method)` solves each step
  with it. A value that is neither such a method nor a `GeometricBase.SolverMethod` keeps its
  `:type` entry. The `default_solver` of `ImplicitEuler`, `ImplicitMidpoint` and `CrankNicolson`
  stays SimpleSolvers' `Newton()`.


## 0.7.3

### New Features

* A package extension, `GeometricIntegratorsBaseGeometricSolversExt`, solves the nonlinear system
  of a time step with a method of GeometricSolvers. With GeometricSolvers loaded,
  `GeometricIntegrator(problem, method; solver = GeometricSolvers.Newton())` selects it; any
  subtype of `GeometricSolvers.NonlinearMethod` is accepted, and the tests run `Newton()` and
  `Fallback(Anderson(4), Newton())`. The GeometricSolvers solver is built at the first step and
  reused at every later one. The SimpleSolvers path is unchanged, and `default_solver` stays
  SimpleSolvers' `Newton()`. The constructor of `GeometricIntegrator` no longer restricts its
  solver method to a `SolverMethod`, so an object that is no method raises its `MethodError` from
  `initsolver`.
* The options map one to one onto `GeometricSolvers.Options`: `f_abstol` and `min_iterations`
  pass unchanged, the default `f_stall_window` is dropped and any other value raises an
  `ArgumentError`, and every other key passes on, so a key that only SimpleSolvers knows raises a
  `MethodError`. An `f_abstol` that is not a non-negative number, such as a negative value, `NaN`
  or `missing`, raises an `ArgumentError` when the integrator is built; the SimpleSolvers path
  still accepts any value. An option that neither the caller nor `default_options` sets keeps the
  default of GeometricSolvers, so `max_iterations` is 100 on this path.
  `SimpleSolvers.config(solver(int))` returns the `Options`.
* A failed step is reported by its code. `NONFINITE` and `SINGULAR` throw a
  `NonlinearSolverException`, which `integrate!` catches, so the solution stays valid up to the
  step before. `STALLED`, `MAXITERS` and `LINESEARCH_FAILED` warn at the occurrences 1, 2, 4,
  8, … of any of them in one solver, and return the status, which `check_solver_status`
  receives through its fallback.

### Compatibility

* GeometricSolvers is a weak dependency, with compat `"0.1.1"`, the first release with
  `NonlinearMethod`.

* The `julia` floor rises from `"1.12"` to `"1.13"`, the first Julia that GeometricSolvers
  supports. Every other `[compat]` floor of the package, its tests and its docs already admits
  Julia 1.13 in the General registry, so no other floor moves.


## 0.7.2

### New Features

* `GeometricBase.interface_violations` has a method for `GeometricMethod`, so a package that
  implements methods tests each one with `@test isempty(GeometricBase.interface_violations(m))`.
  It returns the entries of the method for `AbstractMethod` first, with `include_missing` passed
  on, and then checks the defaults that take no problem: a `:throws` entry for each of
  `initmethod`, `nullvector`, `tableau` and the four `default_…` functions that throws; a `:type`
  entry where `initmethod` answers other than a `GeometricMethod`, `default_solver` other than a
  `GeometricBase.SolverMethod`, `default_iguess` neither an `InitialGuess` nor an `Extrapolation`,
  `default_projection` other than a `ProjectionMethod`, or `default_extrapolation` other than an
  `Extrapolation`; and a `:value` entry where a method under one of the twelve families, such as
  `ODEMethod`, does not answer `true` for that family's trait, such as `isodemethod`, or a
  `:throws` entry where that trait throws. The traits of the other families have no rule,
  because a method such as `ImplicitMidpoint` is implemented for more kinds of problem than its
  family. The methods of this package give no entry.

### Compatibility

* GeometricBase compat rises from `"0.15.0"` to `"0.15.4"`, the first release that holds
  `interface_violations`.


## 0.7.1

### Compatibility

* GeometricSolutions compat widens from `"0.6.6"` to `"0.6.6, 0.7"`. The one breaking change of
  GeometricSolutions 0.7, a fifth type parameter `tsType` of `EnsembleSolution`, does not reach
  this package: it builds an `EnsembleSolution` only through its constructor and names no
  `EnsembleSolution` type parameter anywhere. A compat-only change; no behaviour, signature or
  result changes.


## 0.7.0

### Breaking Changes

* `SymplecticEulerA` and `SymplecticEulerB` exchange their meaning, to follow the letters of
  Leimkuhler and Reich, *Simulating Hamiltonian Dynamics* (2004), Eqs. (4.6)-(4.9), the only source
  of these letters. `SymplecticEulerA` now moves `q` first and evaluates at `(q_{n+1}, p_n)`;
  `SymplecticEulerB` moves `p` first and evaluates at `(q_n, p_{n+1})`. Both names stay, so a
  caller's code runs without an error and computes the adjoint method: exchange the two names to
  keep a result.

### Compatibility

* The OffsetArrays floor rises from `"1"` to `"1.14"`. On Julia 1.12, OffsetArrays 1.0.0 overwrites `Base.fill`
  and fails to precompile with "Method overwriting is not permitted during Module precompilation",
  so the package does not precompile at the old floor. Every release measured from 1.0.0 to 1.13.0
  fails the same way, and 1.14.0 is the first that precompiles.
  A compat-only change; no behaviour, signature or result changes.
* The test dependency Aqua has the floor `"0.8.14"` (from `"0.8"`). Aqua 0.8.14 is the first
  release that reads the method table of Julia 1.12; on Aqua 0.8.0 to 0.8.13 the piracy check
  stops with a `FieldError` for `Core.TypeName.mt`.
* With these floors, the downgrade CI job, which resolves `Project.toml` and `test/Project.toml`
  together at their lower bounds, passes the test suite.


## 0.6.10

### Changed

* CI uploads coverage from the `Julia 1 - ubuntu-latest` job instead of `Julia min`, and a test
  job saves the Julia cache only when it succeeds.
* **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no
  API changes: a caller on Julia 1.11 can no longer install this version.
  The interface test `test/integration/interface.jl` no longer skips the auto-generated `eval` and
  `include` of a module: before Julia 1.12 `parentmodule` reported the module itself for both, so
  on 1.11 every dependency collided with this package on those two names; on 1.12 the scan finds no
  collision without the skip (measured). `docs/src/releasenotes.md` keeps its released notes
  untouched, including "Requires Julia 1.10 and SimpleSolvers 0.7.5.", which is a statement about
  that release.


## 0.6.9

### Compatibility

* The floors of GeometricEquations and GeometricSolutions exclude the versions on which the
  suite fails and which the old floors `"0.21"` and `"0.6.3"` admitted: on
  GeometricSolutions 0.6.3 `compute_invariant_error` has no method for a `ScalarDataSeries` time
  argument, and on 0.6.4 the accuracy and convergence tests of `test/integrators/common.jl`
  measure a `NaN` error. GeometricEquations 0.21.0 does not resolve with the test dependency
  Parameters 0.13. A compat-only change; no behaviour, signature or result changes. Fixes K9
  (#53).
* The floors rise to Julia 1.11, GeometricBase 0.15.0, GeometricEquations 0.21.5,
  GeometricSolutions 0.6.6 and SimpleSolvers 0.14.1, because GeometricBase 0.15 declares its stubs
  public and requires Julia 1.11.

### Tests

* Test suite reorganized to enable code quality checks and cleaner test discovery. Files renamed to
  mirror `src/` structure (e.g. `test/cache_tests.jl` → `test/cache.jl`; `test/solver_tests.jl` →
  `test/solvers.jl`), and the whole-package interface test goes to `test/integration/interface.jl`.
  Tests now use the
  GROUPS convention (`core`/`slow`) via `ARGS` and `@safetestset` (one per file).
  `integrators/common.jl` takes about 62 s and runs in the `slow` group; all other files run in
  `core`. Test problems moved from `test/examples/` to `test/helpers/` with each test file
  including only what it uses.

  New code-quality test `test/quality/aqua.jl` runs `Aqua.test_all` with three checks marked broken:
  issue #39 (undefined export `initialguess!`), #40 (stale dependency `SafeTestsets`), #41 (piracy
  of `integrate`/`integrate!`). Aqua and Random added to test dependencies; `[extras]` removed from
  `Project.toml`. The empty `initialguess_tests.jl` and `projection_tests.jl` are deleted, and the
  profiling script `test/profile.jl`, which holds no test, moves to `scripts/profile.jl`.
  `solutionstep` test now uses a fixed seed.

* Four assertions in `test/method.jl` and `test/solvers.jl` test a predicate directly —
  `@test issymplectic(ImplicitMidpoint())`, `@test !default_linesearch().expand` — not
  `== true` or `== false`. They are stricter, as a non-`Bool` result now fails. Nothing under
  `src/` changes.

* `test/Project.toml` no longer has `[compat]` entries for `GeometricEquations` (`"0.21.4"`) and
  `GeometricSolutions` (`"0.6.5"`). Both are dependencies of the package, so the root
  `Project.toml` alone bounds them; a `test/` or `docs/` environment gives no `[compat]` entry
  for a dependency of the root. The test environment now resolves within the root's bounds and no
  narrower.


## 0.6.8

### Changed

- Every tracked source file is now Unicode NFC-normalised. Seven files stored `ṗ` (192 times), `ẋ`
  (163), `ḡ` (4), `ū` (4) and `ṫ` (3) as a base letter plus a combining mark, inherited from macOS
  rather than chosen.

  Nothing about the compiled code changes: Julia's parser normalises identifiers to NFC, so the
  symbols were already precomposed and dispatch, field names and method resolution are untouched.
  The only string literals affected are the two docstrings in `src/extrapolation/hermite.jl`, which
  mention `ẋ` and are rendered rather than compared; the package has no doctests. What changes is
  that the source now matches what a keyboard, an editor search, a `grep` pattern or an automated
  replacement produces — in an NFD file a pattern typed in NFC matches nothing at all, silently.

  The diff is mechanical and can be checked as such: every changed file is exactly the NFC
  normalisation of its predecessor. Note that this is not the same as having no combining marks —
  `q̇`, `v̄` and `f̄` have no precomposed codepoint and remain two codepoints, and `ṗ̄` composes only
  its first mark.

## 0.6.7

### Fixes

* The method properties this package defines are now the *same functions* the rest of the
  ecosystem asks. `isexplicit`, `isimplicit`, `issymmetric`, `issymplectic`, `isenergypreserving`,
  `isstifflyaccurate` and `reference` are declared by `GeometricBase` and are not exported by it,
  so `using GeometricBase` never brought them into scope here and every definition in `src/` was
  creating a second generic function of the same name instead of adding a method to
  `GeometricBase`'s. They are now imported explicitly. No definition site changed, and none of the
  answers this package gives changed either.

  What a caller could observe: **the same question had two answers depending on which module it
  was asked through.** `GeometricBase.issymplectic(ImplicitMidpoint())` was `missing` while
  `GeometricIntegratorsBase.issymplectic(ImplicitMidpoint())` was `true`, and code that asked
  `GeometricBase` — the package that declares the property — got the fallback. Measured on
  `ImplicitMidpoint`, four properties now answer through `GeometricBase` that previously did not:
  `isexplicit`, `isimplicit`, `issymmetric`, `issymplectic`. Across the stack the effect is larger:
  with `GeometricIntegrators` loaded, `GeometricBase.isexplicit` carries 40 methods where it
  previously had only its own `missing` fallback. `GeometricBase.reference` goes from 47 methods to
  48, not from 1 — `RungeKutta` imports it and attaches its tableau references to it already, so
  the only thing missing from it was this package's own `GeometricMethod` fallback.

  What a downstream package must now avoid: defining a method on both `GeometricBase.isexplicit`
  and `GeometricIntegratorsBase.isexplicit` for the same type. Those names were two independent
  generics before this change and are one function afterwards, so the second definition silently
  overwrites the first instead of standing beside it. Nothing in the ecosystem does this —
  `GeometricIntegrators` takes `reference` from `GeometricBase` and the predicates from here, and
  never both for one name.

  Two things this does **not** fix, both pre-existing and neither caused by the shadowing:

  - `GeometricBase.isAbstractMethod` still returns `false` for the methods in this package. It
    requires all ten properties to be non-`missing`, and `isenergypreserving`,
    `isstifflyaccurate`, `order`, `name`, `description` and `reference` are simply not defined for
    them. Sharing the generics was necessary for that predicate to be reachable at all; it is not
    sufficient.
  - `print_reference` still prints nothing for the Runge-Kutta method families. It now reads
    `GeometricBase.reference` rather than a private generic, so it prints for any method that
    defines that — which the new test asserts — but `RungeKutta`'s reference strings are attached
    to its *tableau* types, and nothing in the ecosystem defines `GeometricBase.reference` on a
    method wrapper. `GeometricIntegrators` prints references for those families through its own
    `print_reference`, which is a separate generic from this package's; unifying the two is out of
    scope here.

  `cache`, `method` and `initialize!` (`SimpleSolvers`) and `problem` (`GeometricEquations`) were
  re-defined too, and are now imported as well. `problem` is the one case where the upstream name
  *is* exported: a definition here wins over a name that `using` only made visible, so it was
  shadowed for a different reason than the other ten. None of the four was broken for anyone —
  every call site in this package passes this package's own types — but they were one downstream
  definition away from the same failure.

### Tests

* `test/interface_tests.jl` asserts that no name this package owns collides with a function of the
  same name owned by one of its dependencies. It derives the dependency list from the loaded
  modules rather than a hardcoded list, so a new dependency is covered without editing the test,
  and it reports *every* dependency that owns a colliding name rather than the first one it
  happens to find — a name can collide with two at once, and `issymmetric` does, so a reader who
  acted on the first hit could import the wrong generic and fix nothing. It covers types as well as
  functions and macros, 112 bindings against nine dependencies, because a colliding name is a
  collision whatever kind of thing it names; submodule contents and package extensions are outside
  it, which the test records, and this package has neither. The existing method-property assertions
  in `test/method_tests.jl` could not have caught any of this: they used the bare exported names,
  which pass whichever function those names point at.


## 0.6.6

### Documentation

* The manual builds again. It had been failing since 0.6.5 — including the `v0.6.5` tag, so the
  published manual for that release was never rendered — with six `Cannot resolve @ref` errors and
  `makedocs encountered an error [:cross_references]`.

  Nothing in this package caused it. `docs/src/deps/problems.md` renders the GeometricEquations
  docstrings for `SDEProblem`, `PSDEProblem` and `SPSDEProblem`, and GeometricEquations 0.21.3
  added the stochastic-process types `WienerProcess` and `GridProcess` and rewrote all three of
  those docstrings to reference them. Neither type was rendered anywhere in this manual, so the
  three docstrings × two references had no anchor to point at. Upstream's own manual is green with
  the identical docstrings because it does render them. `[compat]` allows `"0.21"` for
  GeometricEquations, so the break arrived with a registration rather than with any commit here.

  Both types are now documented under *Stochastic Processes* on the problems page. They have to be
  added as a pair — the `WienerProcess` docstring itself references `GridProcess`. Why only the
  instance was fixed and not the failure class is under *Open Issues*.


## 0.6.5

### New Features

* `default_extrapolation(method)`, dispatched on the method and exported, with the previous
  `MidpointExtrapolation(default_extrapolation_stages)` as its default. `solutionstep` now takes
  its `extrap` default from it rather than from the zero-argument `default_extrapolation()`, which
  is unchanged, still available, and now exported alongside it.

  `SolutionStep` carries states at `t₋₁, t₋₂, …` that no initial condition supplies, and
  `initialize!` manufactures them by running the problem *backwards* from `t₀`. For a
  deterministic problem this is well defined and midpoint extrapolation does it accurately. For a
  **stochastic** problem it is not defined at all — the past of a sample path is not a function of
  its present, and running an SDE backwards is not the inverse of running it forwards — and the
  fixed default made `integrate` fail outright on an SDE problem, with a `MethodError` about a
  missing `_extrapolate!` rather than anything a caller could act on. A family of methods can now
  return `NoExtrapolation()` instead, which copies the initial state into the history slots.

  Purely additive: every existing method keeps the extrapolation it had, and a caller passing
  `extrap` explicitly is unaffected.


## 0.6.4

Written up retrospectively — the release itself predates this file.

### Compatibility

* Allow `SimpleSolvers` 0.13 (#33). A compat-only release: `Project.toml` was the sole file
  touched, and no behaviour, signature or result changed.


## 0.6.3

### Breaking Changes

* Requires SimpleSolvers 0.12.1. 0.12 is breaking for a caller of this package in one way that
  matters: a `NonlinearSolver` no longer emits line-search warnings from inside its iteration, so a
  rejected line search reaches its caller through the returned status and nobody at all if the
  caller drops it. That is what the change below is for. The other two breaks of 0.12 —
  `NonlinearSolverStatus` gaining a field, and a `LinesearchMethod` implementing
  `solve_with_status` rather than `solve` — do not reach this package, which constructs neither.

  Nothing measurable moves. 0.12's other behavioural change, `Bisection` bisecting toward a minimum
  rather than toward whichever root the value bracket held, does not apply here either:
  `default_linesearch` is `Backtracking` and every method in this package solves with `Newton()`.
  The full suite passes unedited, including the two assertions that would have caught a change in
  what a solve says — `test/integrators/common_tests.jl`, which requires a converged solve to be
  *silent*, and `test/integrator_tests.jl`, which pins the exact wording of the failure warning.

### New Features

* Every nonlinear solve now goes through `solve_with_status!` rather than `solve!`, and the
  `SimpleSolvers.NonlinearSolverStatus` it returns is handed to a new `check_solver_status`. This
  is the seven `integrate_step!` methods of `ImplicitEuler`, `ImplicitMidpoint` and
  `CrankNicolson`, and it replaces the pair of commented-out stubs (`# println(status(solver))`,
  `# println(meets_stopping_criteria(status(solver)))`) that had sat under the solve since before
  the status existed in its current form.

  `solve_with_status!` is used in its state-taking form, added in SimpleSolvers 0.12.1 at this
  package's request. The other two forms build a `NonlinearSolverState` per call, which in a
  time-stepping loop is one allocation per step and would also have detached the status from
  `solverstate(int)` — the object a caller reads a solve through afterwards, as
  GeometricIntegrators' SPARK tests do.

  **The migration costs nothing.** That is worth stating because it was not true of the first cut:
  `solve_with_status!` was `solve!` followed by `status(s, state)`, and `solve!` had *already* built
  a status internally to hand to its own warning path and then discarded it — so reading the outcome
  cost a second `NonlinearSolverStatus`, i.e. five `l2norm` passes per solve, per step. The review of
  the upstream pull request caught it, and 0.12.1 ships both entry points sharing one body that
  returns the status the loop built. So the status is now genuinely free: it is the value
  SimpleSolvers computes for its own report either way, handed back instead of thrown away.

* `check_solver_status(status, int)` is **silent by default, deliberately**, and the docstring says
  why at length: SimpleSolvers reports a solve that did not converge itself, once per solve and
  with a back-off (occurrences 1, 2, 4, 8, …) that exists precisely because a time-stepping loop is
  the case that floods. Warning here as well would say the same thing twice per step. What the
  function buys is that the status is never silently dropped and that there is *one* place to
  change the policy for all of them — overriding it is how a downstream family of methods becomes
  strict about non-convergence, in the same way that overriding `default_options` is how it changes
  solver options in one place. It is exported for that reason.

* The line-search tally is covered by `test/solver_tests.jl`. It is the one thing the migration
  exists for and the one thing nothing asserted: the suite pinned the wording of the
  non-convergence warning and required a converged solve to be silent, but a *rejected line search*
  — the diagnostic 0.12 stopped logging from inside the iteration — was checked by nothing, which
  is why widening the compat entry alone passed CI green. The new assertion drives a solve onto an
  ascent direction with a sign-flipped Jacobian and requires the rejection to be readable off the
  status that reaches `check_solver_status`.

  It asks `dominant_linesearch_outcome(status, false)` rather than `linesearch_failures(status) > 0`
  because the latter is vacuous here: a converged solve reaches the merit's round-off floor on its
  last step, `LINESEARCH_FLOOR` counts as a failure, and the bare count is therefore positive for a
  solve where nothing went wrong. The converged solve is asserted the same question alongside it,
  so the two readings differ for the reason claimed.


## 0.6.2

### Breaking Changes

* `ExplicitEuler` and `ImplicitEuler` dispatch on `ProblemODE` rather than `AbstractProblemODE`.
  The latter includes `DAEProblem`, so `integrate(daeproblem(), ExplicitEuler())` used to return
  a solution that silently ignored the constraint. `DAEProblem` is the only type removed.
* A fallback `integrate_step!` throws the `ArgumentError` of `initsolver` verbatim, so every
  unsupported method/problem combination is now rejected in the same words. Previously the
  rejection surfaced as whatever exception the first unimplemented piece of the machinery
  happened to raise — a `MethodError` for the symplectic Euler methods, a `FieldError` for
  `ImplicitEuler` on a `PDAEProblem`, an `ArgumentError` for the implicit ODE methods.

  Shipped as a patch rather than as 0.7.0; this was a maintainer's call recorded in the commit.

### New Features

* `ImplicitMidpoint` and `CrankNicolson` for `PODEProblem` and `HODEProblem`, through the same
  structs and the same traits mechanism that already carried their IODE/LODE support. For
  q̇ = v(t,q,p), ṗ = f(t,q,p) the solver solution vector holds both stage vector fields, so the
  nonlinear system is twice the size of the one for an ordinary differential equation.
* A new `ProblemPODE` union alongside `ProblemODE` and `ProblemIODE`, so that `PDAEProblem` and
  `HDAEProblem` keep being rejected rather than integrated as if their constraint were absent.
  `symplectic_euler.jl` is switched to it as well.

### Tests

* The test suite is reorganised: test problems to `test/examples/`, per-method test files to
  `test/integrators/`, mirroring `src/integrators/`. `euler_tests.jl` becomes
  `explicit_euler_tests.jl`.
* The five method files repeated the same tests almost verbatim. They now live in
  `test/integrators/common_tests.jl`, driven by a table of every method with the problem types
  it implements, the order it converges at and the accuracy it reaches. Coverage grows from 373
  to 558 assertions: unsupported-problem rejection now covers 51 method/problem combinations
  instead of 19.
* Both partitioned test problems were linear *and* separable, so the off-diagonal blocks of the
  residual Jacobian vanished and the two halves of the solver solution vector were never
  actually coupled. A nonlinear, non-separable partitioned problem and its equivalent first
  order system are added, so the equivalence tests pin the coupled residual down.


## 0.6.1

### Documentation

* `default_options` gains a docstring covering the merge semantics and the reasoning behind each
  of its defaults, and `src/solvers.jl` is rendered in the manual on a new Solvers page. Every
  `@autodocs` block here is `Pages`-filtered and `solvers.jl` was in none of them, so a dangling
  reference in these docstrings used to fail GeometricIntegrators' documentation build rather
  than this one.


## 0.6.0

### Breaking Changes

* Requires SimpleSolvers 0.11. Nothing this package used was removed — the one breaking change
  upstream is `Backtracking` losing its `α₀` key, the `DEFAULT_ARMIJO_α₀` constant and the
  positional constructor, none of which appear here.
* SimpleSolvers 0.11 tests `all(isfinite, direction)` where 0.10 tested only `isnan`, so an
  *overflowed* direction — which used to pass every guard and stall silently, `Inf * nan_factor`
  being `Inf` — now raises `NonlinearSolverException`. The time-stepping loop catches it, warns
  naming the timestep, and breaks, as the adjacent `isnan` check does. The `break` precedes the
  `copy!`, so the solution holds valid data up to `n-1`; the warning says where the valid data
  ends, since the entries past it are zeros rather than anything a caller can recognise. Only
  that one exception type is caught; anything else is rethrown.

### New Features

* `f_stall_window = 50` in `default_options`, SimpleSolvers 0.11's criterion for the case
  `max_stalls` cannot see: the residual sitting on a floor above `f_abstol` while the iterate
  keeps moving, so that no criterion fires and the solve spends `max_iterations` — 1000 by
  default — on every single time step. 50 is conservative: at `f_stall_factor = 0.5` it gives up
  only on a linear rate ρ > 2^(-1/50) ≈ 0.986, and it stays above
  `SimpleSolvers.F_STALL_REPORT_MINIMUM`. It is justified for `Newton()`; a fixed-point
  iteration converging at a rate that close to the limit would now be cut off, which is recorded
  as a limitation. Options are merged, so a caller overrides it with one keyword.
* `default_linesearch(::Type{T}, method)` for `T <: Real`, alongside the untyped hook that
  GeometricIntegrators calls for DIRK. `Backtracking()` is always `Backtracking{Float64}`, so a
  `Float32` integration made the `Linesearch` constructor do a `change_precision` the caller
  could have avoided. `Real` rather than `AbstractFloat`, so that `ForwardDiff.Dual` does not
  silently fall through to the untyped hook.

The `Backtracking` expansion phase added in SimpleSolvers 0.11 is deliberately *not* enabled: it
costs a full residual evaluation on a direction whose scale is wrong and gains nothing on one
whose scale is right, a Newton step already sitting at its model minimum.


## 0.5.3

### Breaking Changes

* `ImplicitMidpoint` and `CrankNicolson` dispatch on unions of the unconstrained problem types.
  The problem unions of GeometricEquations also cover the constrained variants, so dispatching
  on `AbstractProblemIODE` let `IDAEProblem`s and `LDAEProblem`s through, and they were
  integrated as if the constraint were absent — multipliers left at zero, ϕ, u and g never
  evaluated. The same held for `DAEProblem`s on the ODE side.

### New Features

* IODE/LODE versions of `ImplicitMidpoint` and `CrankNicolson`. The `isiodemethod` and
  `islodemethod` traits are set accordingly, which cannot follow from the supertype.

### Fixes

* Problem types a method does not implement at all used to run into the generic `NoCache`
  fallback and propagate a `missing` solution vector into the solver constructor, failing with
  an error that gave no hint as to why. `initsolver` now checks for this and names both the
  method and the problem type.


## 0.5.2

### New Features

* `SymplecticEulerA` and `SymplecticEulerB`, partitioned methods for separable Hamiltonians
  H(t,q,p) = T(t,p) + V(t,q). Under that assumption the otherwise implicit scheme decouples into
  two explicit substeps, so neither a nonlinear solver nor an initial guess is required. Both
  cover PODE and HODE problems.
* `ImplicitMidpoint` and `CrankNicolson` for `AbstractProblemODE`, following `ImplicitEuler` in
  structure. The nonlinear unknown is the stage vector field in both cases. The Crank-Nicolson
  cache holds v(t̄, q̄) at working precision, so that it survives the automatic differentiation
  of the residual, where it is a constant.

  All three reproduce the corresponding tableau-driven methods of GeometricIntegrators:
  symplectic Euler A/B bit for bit on PODE, HODE and non-autonomous problems, implicit midpoint
  and Crank-Nicolson to round-off.

* All method implementations are collected in a flat `src/integrators/` directory.

### Fixes

* `ExplicitEuler` evaluated the vector field at the *end* of the step. On entry to
  `integrate_step!`, `sol.t` already holds tₙ₊₁ while `sol.q` still holds qₙ, so
  `v(sol.t, sol.q)` gave v(tₙ₊₁, qₙ). The scheme stays first order consistent, which is why no
  test caught it, and the harmonic oscillator is autonomous, so those results are unchanged — but
  on a non-autonomous problem the method was simply not explicit Euler.
* `compute_energy_error` in the harmonic oscillator test problem referenced `DataSeries.nt`, a
  field that no longer exists, so any call threw. Two further bugs were hidden behind it:
  `axes(q, 2)` returns `OneTo(1)` for a one-dimensional `DataSeries`, so the loop covered a
  single index rather than all time steps, and `q[:, i]` extracts one component across all times
  instead of the state at time `i`. It now delegates to the `compute_invariant` and
  `compute_relative_error` utilities of GeometricSolutions.

### Tests

* None of the committed test problems was non-autonomous, so nothing exercised the time
  arguments of the integrators: swapping t̄ for `sol.t` in any of them left the entire suite
  green. `test/nonautonomous.jl` adds q̇ = cos(t) q, whose exact solution is known, and the
  separable Hamiltonian H(t,q,p) = p²/2 + (1+t) q²/2 as PODE and HODE.


## 0.5.1

### Fixes

* Restore a minimum `f_abstol` of `8eps(T)`. With `max(8, solversize(method, problem))` the
  tolerance now resolves to 1.8e-15 … 3.6e-15 for the methods here, above their residual floors.


## 0.5.0

### Breaking Changes

* `solversize` and `default_options` take their arguments in a uniform `(method, problem)` order,
  so that all methods dispatch the same way and callers no longer have to remember a per-function
  convention. The `ImplicitEuler` specialization of `solversize` and the generic fallback in
  `method.jl` are flipped accordingly, and `initmethod`'s two-argument fallback is widened to
  `::GeometricProblem` for consistency.
* `default_options` sizes `f_abstol` from `solversize(method, problem)`, which is what the new
  argument order is for.

### Fixes

* `maximum(2, ...)` threw a `MethodError`, treating `2` as a function passed to `maximum(f, itr)`;
  corrected to `max(2, ...)`.


## 0.4.3

### Breaking Changes

* Requires SimpleSolvers 0.10, which removes the root cause of the solver and line-search warning
  floods downstream packages had built log-suppression scaffolding around: a line search now
  shares its solver's `Options` (so `verbosity = 0` reaches it), converged-at-floor solves are
  silent, and a stalled solve stops after `max_stalls` instead of spinning to `max_iterations`.
* **`default_options` is merged with the caller's options rather than replaced wholesale.**
  Passing *any* option used to discard the entire default set — a documented trap downstream, and
  one that changes results rather than just performance, since silently losing `min_iterations = 1`
  controls whether a step is taken at all now that SimpleSolvers tests its stopping criteria
  before the first step.
* `f_abstol` is dropped from `default_options`. It is an *absolute* bound on ‖F(x)‖, so it has to
  sit above the round-off floor of the residual — which is the cancellation level of the terms
  `residual!` sums, not a property of the solver. `8eps() ≈ 1.78e-15` is below that floor for
  essentially every non-trivial problem, so the criterion was unreachable and Newton ran to its
  iteration limit. `f_reltol` does not rescue this: it is anchored at the *initial* residual, so
  the Hermite-extrapolation initial guess used throughout these integrators — good enough that
  Newton converges in one iteration — makes the relative gate tighter, not looser.

  (Partly reverted in 0.5.0/0.5.1, which reintroduce a *size-scaled* `f_abstol` with an `8eps(T)`
  floor rather than a flat one.)

### Tests

* The tolerances this made unnecessary are cleaned up: the below-floor and no-longer-load-bearing
  `f_abstol`/`max_iterations` values are dropped, the now-redundant `min_iterations = 1`
  restatements removed, and converged solves assert silence via `@test_nowarn`, which is usable
  as a regression tripwire again now that a converging solve is silent.


## 0.4.2

### New Features

* `NormalizedHermiteExtrapolation`, a version of the Hermite extrapolation normalised to the
  interval [0,1]. Instead of the sample times t₀ and t₁ and the time tᵢ to extrapolate to, it
  takes a normalised time cᵢ with tᵢ = t₁ + cᵢ Δt, so that cᵢ = -1 reproduces the first and
  cᵢ = 0 the second sample; all derivative values are with respect to the normalised time. Both
  versions share a single kernel; `HermiteExtrapolation` is unchanged in signature, behaviour and
  allocations.

### Fixes

* `NormalizedHermiteExtrapolation`'s `solutionstep!` methods took Δt from `timestep(problem)`
  while taking t₁ from the history. Whenever the spacing of the history differs from the nominal
  timestep the resulting polynomial was silently wrong, and the `t₀ == t₁` guard of
  `HermiteExtrapolation` was lost. Δt = t₁ - t₀ is now taken from the history, so that both
  versions agree unconditionally.


## 0.4.1

* Removes PProf and ProfileView from the explicit test dependencies.


## 0.4.0

### Breaking Changes

* `SolutionStep`'s `reset!` method takes a time rather than a timestep.


## 0.3.3

### Fixes

* Fix in midpoint extrapolation.


## 0.3.2

* Use the default linesearch as prescribed by SimpleSolvers, rather than naming one here.


## 0.3.1

### Breaking Changes

* Requires SimpleSolvers 0.9.


## 0.3.0

### Breaking Changes

* The dimension type parameter is removed from `Cache`, and the cache constructors are
  generalised.
* The type parameter order of `IntegratorCache` is changed to comply with the order of its
  subtypes.
* `NoSolver` is moved to GeometricBase.
* The `Newton` alias is removed; it is not available in SimpleSolvers.
* The `Parameters` dependency is dropped.
* The `GeometricIntegrator` fallback constructor returns `missing` rather than `nothing`.
* Two cases of type piracy are removed: `ndims` in the main module, and `prince_reference` for
  `GeometricMethod`, which was wrapped in a `try`/`catch` that swallowed unrelated failures.
* Assertions and generic `@error`s are replaced by specific `ArgumentError`s throughout, so a
  misuse now fails with a message that names what was wrong.

### Fixes

* Fixes in Euler and midpoint extrapolation, and a simplification of the Hermite interpolation.
* `update!(solstep, ...)` no longer leaves a partially mutated state behind when it fails.
* Bugfixes in `SolutionStep`.
* A fallback for `reference(::GeometricMethod)` and a missing `isdelemethod`.
* Dead code and redundant `local` keywords removed; `residual!` cleaned up.


## 0.2.2

### Fixes

* Fix solver initialisation.


## 0.2.1

* Cleanup in tests.


## 0.2.0

### Breaking Changes

* `SolutionStep` is revised, both for correctness and to fix performance problems.
* Requires GeometricBase 0.14, GeometricEquations 0.21 and GeometricSolutions 0.6.1.

### Tests

* Tests for extrapolation of velocity and force, and for Hermite extrapolation of PODE and IODE
  problems.


## 0.1.11

### New Features

* `initsolver` is generalised to arbitrary nonlinear solvers rather than just Newton.


## 0.1.10

### Breaking Changes

* Requires Julia 1.10 and SimpleSolvers 0.7.5.


## 0.1.9

### Breaking Changes

* Requires SimpleSolvers 0.7.


## 0.1.8

### New Features

* NaN detection in the main `integrate` method: the time-stepping loop stops and warns rather
  than filling the rest of the solution with garbage.


## 0.1.7

### Breaking Changes

* Requires SimpleSolvers 0.6 and Julia 1.8.

### New Features

* A custom time step for the midpoint extrapolation of PODE problems.


## 0.1.6

### Fixes

* Fix in Hermite extrapolation.


## 0.1.5

### Fixes

* Fix midpoint extrapolation.


## 0.1.4

### New Features

* `NoInitialGuess` and `NoExtrapolation` types.
* A time step limiter for the midpoint extrapolation.

### Breaking Changes

* The problem-specific solution type unions move to GeometricSolutions.


## 0.1.3

### Fixes

* Minor bugfixes and extensions around the extrapolation methods and the initialisation of
  `SolutionStep`.


## 0.1.2

### Fixes

* Import `integrate!` from GeometricBase, so that it is extended rather than shadowed.


## 0.1.1

### Fixes

* Cleanup and fixes in the `enforce_periodicity!` methods.
* Fix the `copy!` calls in `set_property!` for `SolutionStep`.
* Several further fixes in `SolutionStep`.


## 0.1.0

Initial release. The integrator framework extracted from
[GeometricIntegrators.jl](https://github.com/JuliaGNI/GeometricIntegrators.jl), so that packages
implementing their own methods can depend on the framework without pulling in the full method
collection:

* `SolutionStep` and the solution machinery.
* `GeometricMethod`, `GeometricIntegrator` and the trait interface.
* `Cache` and `CacheDict`.
* The extrapolation methods: `EulerExtrapolation`, `MidpointExtrapolation` and
  `HermiteExtrapolation`, with `NoExtrapolation` and `NoInitialGuess`.
* The explicit and implicit Euler integrators.
