* **`ExplicitEuler`, `SymplecticEulerA` and `SymplecticEulerB` start without a backward
  extrapolation.** `default_extrapolation` returns `NoExtrapolation()` for them, which saves the
  vector-field evaluations of the extrapolation before the first step. These methods read no
  history, so their solutions do not change.
