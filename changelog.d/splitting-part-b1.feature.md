* **Add the splitting and composition infrastructure of GeometricIntegrators.** The package now
  defines and exports `AbstractSplittingMethod`, `AbstractCompositionMethod`, `Splitting`,
  `SplittingCache`, `Composition`, `CompositionIntegrator`, `ExactSolution` and the elementary
  splittings `LieA`, `LieB`, `Strang` and `Marchuk`, with no added dependency, so that a package can
  build a splitting integrator without GeometricIntegrators. A package that defines one of these
  names itself and re-exports this package must import the name from here instead: otherwise the two
  exports conflict, and the name is undefined for its users. GeometricIntegrators 0.22.1 is such a
  package.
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
