* **Add the public function `needs_vectorfields(method)`, `true` by default.** A method that needs no
  vector field at the states of the solution step returns `false`. `solutionstep` and `integrate!`
  then evaluate none there, and set variables such as `q̇` of the solution to zero. The function is
  not exported. `GeometricBase.interface_violations(::GeometricMethod)` checks it for throwing and
  for a `Bool` return value.
