* **Splittings and compositions of explicit methods integrate data of dual numbers.** So
  `ForwardDiff.derivative` and its nested calls differentiate a solution by the initial state. The
  weights take the value type of the dual numbers, because they do not depend on the data.
* **Add the public function `weighttype(T)`.** It returns the floating-point type of the weights of a
  splitting for data of the real element type `T`. An integrator that calls
  `coefficients(splitting, r, T)` itself passes `weighttype(datatype(problem))`, because
  `coefficients` refuses a dual type. The function is not exported.
