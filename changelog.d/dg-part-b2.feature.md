- **Export `ispoissonmethod` and `ismetriplecticmethod` method traits.** Both traits default to
  `false` for `GeometricMethod` instances and types, allowing downstream integrators to declare
  support for `PoissonODEProblem` and `MetriplecticODEProblem` without type piracy.
- **Extend ODE extrapolations to `PoissonODEProblem`, `MetriplecticODEProblem`, and
  `SODEProblem`.** `EulerExtrapolation` (including the 6-argument `extrapolate!`),
  `MidpointExtrapolation`, `HermiteExtrapolation`, and `NormalizedHermiteExtrapolation` now accept
  these single-variable problem types without widening `ProblemODE`, and 4-argument
  `EulerExtrapolation` `extrapolate!` accepts both scalar `.t` (such as `State`) and
  `TimeVariable` `.t` (such as `SolutionStep`).
- **Guard vector-field and extrapolation initial-guess evaluations on `hasinitialguess(problem)`.**
  Problems without an initial-guess vector field now zero-fill vector-field buffers during
  `solutionstep`, `initialize!`, and `integrate!` (while `DELEProblem` keeps its finite-difference
  `compute_vectorfields!`), and ODE-family problems (`AbstractProblemODE`, `SODEProblem`,
  `PoissonODEProblem`, and `MetriplecticODEProblem`) fall back to constant extrapolation with no
  warning during extrapolation calls.
- **Raise the `[compat]` bound on `GeometricEquations` to `"0.21.11"`.** This provides
  `PoissonODEProblem`, `MetriplecticODEProblem`, and `hasinitialguess`.
