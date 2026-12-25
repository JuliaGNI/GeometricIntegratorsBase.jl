- **Add `AbstractDiscreteGradient` and `discrete_gradient!` for discrete-gradient integrators.**
  `GeometricIntegratorsBase` now defines and exports the abstract supertype
  `AbstractDiscreteGradient` and the generic function `discrete_gradient!`, with no added package
  dependencies, so downstream packages can share one discrete-gradient interface and extend it with
  concrete discrete-gradient rules.
