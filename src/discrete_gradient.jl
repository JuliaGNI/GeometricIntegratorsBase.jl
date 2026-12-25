@doc raw"""
    AbstractDiscreteGradient

Abstract supertype for discrete-gradient rules used in energy-preserving integrators.

For a scalar function ``H``, a discrete gradient ``\bar{\nabla} H(z_0, z_1)`` satisfies two
axioms:

1. **Discrete chain rule:**
   ```math
   \bar{\nabla} H(z_0, z_1) \cdot (z_1 - z_0) = H(z_1) - H(z_0)
   ```
2. **Consistency:**
   ```math
   \bar{\nabla} H(z, z) = \nabla H(z)
   ```

A discrete-gradient rule is a building block passed into an integrator method rather than a
time-stepping `GeometricMethod` itself. Concrete subtypes implement methods of
[`discrete_gradient!`](@ref).
"""
abstract type AbstractDiscreteGradient end

@doc raw"""
    discrete_gradient!(∇̄, z₀, z₁, ...)

Evaluate a discrete gradient ``\bar{\nabla} H(z_0, z_1)`` in place, storing the result in
`∇̄` and returning `∇̄`.

Concrete [`AbstractDiscreteGradient`](@ref) subtypes extend this generic function to implement
specific discrete-gradient rules satisfying the discrete chain rule
``\bar{\nabla} H(z_0, z_1) \cdot (z_1 - z_0) = H(z_1) - H(z_0)`` and consistency
``\bar{\nabla} H(z, z) = \nabla H(z)``.
"""
function discrete_gradient! end
