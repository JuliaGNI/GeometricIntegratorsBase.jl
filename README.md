# GeometricIntegratorsBase

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaGNI.github.io/GeometricIntegratorsBase.jl/stable/)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://JuliaGNI.github.io/GeometricIntegratorsBase.jl/dev/)
[![Build Status](https://github.com/JuliaGNI/GeometricIntegratorsBase.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGNI/GeometricIntegratorsBase.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaGNI/GeometricIntegratorsBase.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/GeometricIntegratorsBase.jl)
[![PkgEval](https://JuliaCI.github.io/NanosoldierReports/pkgeval_badges/G/GeometricIntegratorsBase.svg)](https://JuliaCI.github.io/NanosoldierReports/pkgeval_badges/G/GeometricIntegratorsBase.html)

GeometricIntegratorsBase defines the core interfaces, data structures, and reference integrators
for geometric numerical integration in the JuliaGNI ecosystem. Built on
[GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl),
[GeometricEquations.jl](https://github.com/JuliaGNI/GeometricEquations.jl),
[GeometricSolutions.jl](https://github.com/JuliaGNI/GeometricSolutions.jl), and
[GeometricSolvers.jl](https://github.com/JuliaGNI/GeometricSolvers.jl), it provides the shared
protocol that downstream method packages implement and a conformance test suite to verify them.

## Features

- **Core integrator and method abstractions**: `GeometricMethod`, `AbstractGeometricIntegrator`,
  `GeometricIntegrator`, `SolutionStep`, `Cache`, `CacheDict`, `NoCache`, `NoProjection`,
  `AbstractDiscreteGradient`, and method property predicates (`isexplicit`, `isimplicit`,
  `issymmetric`, `issymplectic`, `isenergypreserving`, `isstifflyaccurate`, `isodemethod`,
  `ispodemethod`, `isdaemethod`, `ispoissonmethod`, `ismetriplecticmethod`, and related family
  traits).
- **Execution and step-by-step iteration**: `integrate` and `integrate!` with `EnsembleProblem`
  support (serial and threaded), solver failure handling (`on_failure`), solver status recording
  (`record`), per-step callbacks (`callback`), and the CommonSolve-compatible public interface
  (`init`, `step!`, `solve!`, and `IntegratorRun`).
- **Nonlinear solver and extension protocol**: `default_solver`, `default_options`, `initsolver`,
  `solve_step!`, `withoutsolver`, `step_parameters`, `memberintegrator`, `solutionstep`, and
  `reset!` for integrating `GeometricSolvers` into custom methods.
- **Initial guesses and extrapolation**: `InitialGuess`, `NoInitialGuess`, `EulerExtrapolation`,
  `MidpointExtrapolation`, `HermiteExtrapolation`, and `NormalizedHermiteExtrapolation` for
  implicit methods and solution-step history initialization.
- **Built-in reference integrators**: `ExplicitEuler`, `ImplicitEuler`, `SymplecticEulerMethod`,
  `SymplecticEulerA`, `SymplecticEulerB`, `ImplicitMidpoint`, and `CrankNicolson`.
- **Splitting and composition of an `SODEProblem`**: `Splitting` with the exact solution of each
  piece, `Composition` with any integrators of the pieces, the elementary splittings `LieA`,
  `LieB`, `Strang`, and `Marchuk`, and `AbstractSplittingMethod` for further splitting methods.
  On a problem with one vector field, such as an `ODEProblem`, `Composition` composes the steps of
  one method.
- **Conformance testing**: `GeometricIntegratorsBase.Conformance` (`test_conformance` and
  `conformance_violations`) checks downstream methods against the package protocol, unsupported
  problem refusal rules, `Float32` support, and convergence order.

## Installation

GeometricIntegratorsBase requires Julia 1.13 or later. Install it from the Julia package manager:

```julia
using Pkg
Pkg.add("GeometricIntegratorsBase")
```

## Quick Start

Integrate an `ODEProblem` with a built-in method such as `ImplicitMidpoint`:

```julia
using GeometricIntegratorsBase
using GeometricEquations

v(v, t, q, params) = (v[1] = -q[1]; nothing)
problem = ODEProblem(v, (0.0, 1.0), 0.1, [1.0])

sol = integrate(problem, ImplicitMidpoint())
```

To advance a run step by step, use the public `init`, `step!`, and `solve!` functions:

```julia
using GeometricIntegratorsBase: init, step!, solve!

run = init(problem, ImplicitMidpoint())
status = step!(run)
sol = solve!(run)
```

Pass a `callback` keyword to `integrate` or `integrate!` to inspect progress or record diagnostics
at each accepted step:

```julia
sol = integrate(problem, ImplicitMidpoint(); callback = (run, n, status) -> println("step ", n))
```

## Documentation and Extending

See the [stable documentation](https://JuliaGNI.github.io/GeometricIntegratorsBase.jl/stable/) or
the [development documentation](https://JuliaGNI.github.io/GeometricIntegratorsBase.jl/dev/) for
the full API reference and guides:

- **Integrators and callbacks**: see the *Integrators* and *Output during a Run* sections in the
  documentation for built-in methods and progress callbacks.
- **Implementing custom methods**: see the *Writing an Integrator* guide for the method protocol,
  cache and solver hooks, solver failure handling, and ensemble support.
- **Verifying downstream packages**: run `test_conformance` or `conformance_violations` from
  `GeometricIntegratorsBase.Conformance` in your package test suite.

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for development setup and git
hooks.
