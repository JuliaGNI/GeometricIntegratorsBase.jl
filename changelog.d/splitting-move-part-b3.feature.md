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
