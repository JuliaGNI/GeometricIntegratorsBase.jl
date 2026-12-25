# Solutions

The solution data structures and diagnostics are implemented and documented in [GeometricSolutions.jl](https://JuliaGNI.github.io/GeometricSolutions.jl/stable/).

* [`GeometricSolution`](@extref GeometricSolutions.GeometricSolution): solution of a single [`EquationProblem`](@extref GeometricEquations.EquationProblem)
* [`EnsembleSolution`](@extref GeometricSolutions.EnsembleSolution): collection of solutions of an [`EnsembleProblem`](@extref GeometricEquations.EnsembleProblem)
* [`IntegrationStats`](@extref GeometricSolutions.IntegrationStats): step and solver counters recorded during a run
* [`GeometricSolutions.ReturnCode`](@extref GeometricSolutions.ReturnCode): outcome status stored in `solution.retcode`
* [`successful_retcode`](@extref GeometricSolutions.successful_retcode): returns `true` for `ReturnCode.Success` and `false` otherwise
