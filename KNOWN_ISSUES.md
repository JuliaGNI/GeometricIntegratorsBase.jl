# Known issues

What is known to be wrong in GeometricIntegratorsBase and is not fixed. An entry leaves this file
when its fix merges, and the CHANGELOG entry of the fix names its ID.

### K1 · The manual re-renders its dependencies' docstrings — open

- **location:** `docs/src/deps/equations.md`
- **evidence:**

  `docs/src/deps/equations.md` and `deps/problems.md` render 34 GeometricEquations docstrings each,
  through explicit `@docs` blocks. GeometricEquations links within itself using plain `@ref`, which is
  correct in its own manual and dangling in this one — so **any upstream release that documents a
  newly referenced symbol breaks this build with no commit here**, and it breaks on `main` rather
  than on a pull request, because the pull request resolves the old version and the merge the new one.
  That is what cost the 0.6.5 manual.

  `docs/src/deps/solutions.md` renders the GeometricSolutions docstrings the same way, through
  `@autodocs Modules = [GeometricSolutions]`, which does not reach a submodule. The
  `GeometricSolution` docstring of GeometricSolutions 0.7.4 links to its submodule `ReturnCode`,
  so that release broke the build in the same way; the page renders `GeometricSolutions.ReturnCode`
  in a `@docs` block of its own.

  The fix is not a change of link syntax. `@extref` resolves a link written in *this* manual's own
  prose; it cannot reach inside an upstream docstring that an `@docs` block has rendered here. So
  removing the failure class means dropping those `@docs` blocks and linking out to the dependency's
  published manual instead — which is what the `InterLinks` plugin in `docs/make.jl` is already
  configured for, and what GeometricSolutions' own docstrings already do from the other side. That is
  a decision about what this manual should contain rather than a build fix, which is why it was not
  folded in alongside the fix above.
- **kind:** docs
- **found:** 2026-09-02

### K2 · No method declares its full property set, so `isAbstractMethod` is `false` for all of them — open

- **location:** —
- **evidence:**

  `GeometricBase.isAbstractMethod` requires all ten method properties to be non-`missing`. Since the
  0.6.7 fix the six `is*` predicates are at least *askable* through `GeometricBase`, but
  `isenergypreserving`, `isstifflyaccurate`, `order`, `name`, `description` and `reference` are
  undefined for every method in this package, so the predicate still answers `false` for all of them
  and cannot be used as the interface conformance check it is meant to be. Filling those in is per
  method, not a single change, and each one is a claim about the scheme that has to be right.
- **kind:** defect
- **found:** 2026-09-02

### K3 · `print_reference` is two generics, and neither prints for a Runge-Kutta method — open

- **location:** —
- **evidence:**

  This package defines `print_reference` and `GeometricIntegrators` defines its own without importing
  it, so they are separate functions; the downstream one is what actually prints, via
  `reference(tableau(method))`. Meanwhile `RungeKutta` attaches its reference strings to tableau types
  and nothing attaches one to a method wrapper, so this package's `print_reference` prints nothing for
  `Gauss`, `VPRK` and the rest. Unifying the two and giving the method families a `reference` belongs
  in `GeometricIntegrators`, which is why the 0.6.7 fix stopped at making this package's
  version read the shared generic.
- **kind:** defect
- **found:** 2026-09-02

### K4 · `issymmetric` is exported here and means something else in `LinearAlgebra` — open

- **location:** —
- **evidence:**

  The one collision of this kind that importing cannot resolve, because the two upstream functions are
  genuinely different. `LinearAlgebra` is a direct dependency and exports its own `issymmetric`, a
  predicate on matrices; `GeometricBase` declares an unexported `issymmetric`, a property of an
  integration method. This package imports the latter and exports it, so `using LinearAlgebra` and
  `using GeometricIntegratorsBase` together still leave a caller with two bindings for one name and no
  way to pick between them but to qualify. Pre-existing — the shadowing fix neither caused it nor made
  it worse — but it is the same failure class, and it is what the new interface guard surfaces, so it
  is recorded rather than left implicit. Resolving it means renaming the method property upstream in
  `GeometricBase`, which is not this package's call.
- **kind:** upstream
- **found:** 2026-09-02

### K6 · A repeating non-convergence is reported on 1, 2, 4, 8, … — open

- **location:** `src/integrate.jl`
- **evidence:**

  The loop of `integrate!` warns on a step whose solve returns `MAXITERS`, `STALLED` or
  `LINESEARCH_FAILED` at the failures 1, 2, 4, 8, … of one run. In a time-stepping loop that is
  the right shape — the alternative is one message per step — but it means failure 10 of a run is
  silent. The loop counts the failures in a local variable, and no function returns that count. A
  caller who wants "how many of my 10 000 steps did not converge" cannot get it from the log.
- **kind:** defect
- **found:** 2026-08-15

### K7 · `default_options` restatements downstream — open

- **location:** —
- **evidence:**

  Several callers compensate for the pre-0.4.3 replace-not-merge behaviour by restating defaults
  they did not want to change, `min_iterations = 1` in particular. Since 0.4.3 merges, those
  restatements are redundant rather than wrong, so removing them is safe cleanup and not a break.
  They have not been audited.
- **kind:** not verified
- **found:** 2026-08-15

### K8 · `max_iterations` bounds downstream — open

- **location:** —
- **evidence:**

  Repositories that bound a non-converging solve with a low `max_iterations` may not need that
  bound. GeometricSolvers stops a solve after `max_stalls` consecutive stalled steps (2 by default),
  which bounds a stalled solve without also bounding one that is making progress, and its default
  `max_iterations` is 100. Worth revisiting in GeometricIntegrators, GeometricProblems and
  ChargedParticleDynamics.
- **kind:** not verified
- **found:** 2026-08-15

### K10 · `CacheDict.caches` has the abstract value type `Cache` — open, by decision

- **location:** `src/cache.jl:36`
- **evidence:**

  `CacheDict` holds one integrator cache per data type and thread, in a
  `Dict{UInt64, Cache}` keyed by `hash(Threads.threadid(), hash(ST))` (`src/cache.jl:33-50`, at
  `d11c22b`). `getindex` fills an entry on first use with `Cache{ST}(problem, method)`
  (`src/cache.jl:48`) and reads it back as a `Cache` (`src/cache.jl:46`). A read is concrete only
  through the typeassert `::CacheType(ST, problem, method)` (`src/cache.jl:49`), whose type is
  computed from the arguments; `updateall!` (`src/cache.jl:52-56`) calls `update!` on each entry by
  dynamic dispatch. The census script `concrete-fields.jl` (every field concrete up to type
  variables; Julia 1.13) reports:

  ```
  GeometricIntegratorsBase.CacheDict.caches::Dict{UInt64, GeometricIntegratorsBase.Cache}
  ```

  Reproducer, in a session with the package loaded (Julia 1.13.3):

  ```julia
  julia> fieldtype(GeometricIntegratorsBase.CacheDict, :caches)
  Dict{UInt64, Cache}

  julia> isabstracttype(GeometricIntegratorsBase.Cache)
  true
  ```

  The census has no exemption, so it flags a heterogeneous cache like this one. A fix in outline:
  hold the cache of `datatype(problem)` in a concretely typed field, for example through a type
  parameter or a `Dict` whose value type is `CacheType(datatype(problem), problem, method)`, and
  the caches of the other data types in a separate store. That is a design decision, so the field
  stays as it is for now. VlasovMethods has the same pattern in its own `CacheDict`.
- **kind:** defect
- **found:** 2026-11-09

### K16 · A `BigFloat` problem fails in the Jacobian of GeometricSolvers' default `Newton()` — open

- **location:** `src/solvers.jl:117`
- **evidence:**

  `BigFloat` is not one of the precisions that the package claims (`Float64`, `Float32`). With
  GeometricSolvers 0.1.4, the default `Newton()` computes its Jacobian with chunked ForwardDiff,
  and a step on `BigFloat` duals throws in `GeometricSolvers.jacobian!!` (`src/ad/chunked.jl:115`
  of GeometricSolvers). `ImplicitEuler`, `ImplicitMidpoint` and `CrankNicolson` all fail so.
  Reproducer, with the test environment of the package:

  ```julia
  include("test/helpers/harmonic_oscillator.jl"); using .HarmonicOscillator
  p = odeproblem(BigFloat.(HarmonicOscillator.x₀); timestep = big(0.1),
      timespan = (big(0.0), big(1.0)))
  int = GeometricIntegrator(p, ImplicitMidpoint())   # builds
  integrate(int)   # UndefRefError: access to undefined reference
  ```

  A finite-difference Jacobian avoids it: with `import FiniteDiff`, the three methods integrate the
  reproducer with `solver = GeometricSolvers.Newton(; jacobian = AutoFiniteDiff())`. The fix
  belongs in GeometricSolvers.
- **kind:** upstream
- **found:** 2026-12-05

### K17 · `scripts/verify_shared_generics.jl` cannot load the registered GeometricIntegrators against 0.8 — open

- **location:** `scripts/verify_shared_generics.jl:21`
- **evidence:**

  The script adds the registered GeometricIntegrators (`Pkg.add(["GeometricIntegrators", …])`)
  and loads it beside this package. Every registered version calls `solve_with_status!` or
  `check_solver_status`, which 0.8 removes: each of the checked versions 0.18.5–0.20.0
  of GeometricIntegrators names one of them in 24 files of `src/`. The script
  therefore runs against this package only once GeometricIntegrators is ported to 0.8.
- **kind:** not verified
- **found:** 2026-12-05; a limit of the plan's decision that 0.8 keeps no transitional path

### K18 · The construction of an integrator with a solver is not inferred — open

- **location:** `src/integrator.jl:43`
- **evidence:**

  `Base.return_types(p -> GeometricIntegrator(p, ImplicitMidpoint()), (typeof(odeproblem()),))`
  is not a concrete type; for `ExplicitEuler()` it is. The causes are `GeometricSolvers.init`,
  whose ForwardDiff chunk size depends on a length known at run time, and `SolutionStep`. The cost
  falls on the construction only: the steps run behind the function barrier of
  `integrate(integrator)`, and their status is inferred.
- **kind:** found late
- **found:** 2026-12-05

### K19 · The periodic wrap of `enforce_periodicity!` never ends on an `Inf` and takes one pass per period — open

- **location:** `src/solutionstep.jl:437`
- **evidence:**

  `_enforce_periodicity!` moves a periodic component into its range by adding or subtracting the
  period `Δs` once per pass of a `while` loop (`src/solutionstep.jl:437` and `:445`). On `±Inf`
  the loop never ends, because `Inf - Δs == Inf`. On a large finite value it takes about `|v|/Δs`
  passes, and each pass also shifts every history entry, so the rounding error grows with the
  number of passes. `integrate!(solstep, int)` returns a `NONFINITE` or `SINGULAR` step before
  `enforce_periodicity!`, so a failed solver step does not reach the loop; a method without a
  solver still does. With `ExplicitEuler()` on the period `[0, 2π]`:

  ```julia
  v(v, t, q, params) = (v[1] = Inf; nothing)
  prob = ODEProblem(v, (0.0, 0.2), 0.1, [0.0]; periodicity = ([0.0], [2π]))
  integrate(prob, ExplicitEuler())   # does not return; killed after 40 s in the loop at :445
  ```

  A first step that moves `q` from 0 to `X` takes 0.39 ms at `X = 1e6`, 2.0 ms at `1e7` and 19 ms
  at `1e8`, and the wrapped value differs from `mod(X, 2π)` by 1.4e-6, 1.5e-4 and 3.2e-3. The
  release 0.7.5 has the same loop (`src/solutionstep.jl:431` and `:439` there). The fix, in a pull
  request of its own: a shift by `fld` of the distance to the range in one step, with an
  `isfinite` guard that leaves a non-finite component unchanged. That shift changes the rounding
  of every periodic wrap, so it is not part of the change that found the loop.
- **kind:** defect
- **found:** 2026-12-05, in the review of PR #72
