module GeometricIntegratorsBase

using GeometricBase
using GeometricEquations
using GeometricSolutions
using LinearAlgebra
using OffsetArrays

import GeometricSolvers

using Unicode: normalize

# CommonSolve's iteration interface, extended for the types of this package only. GeometricSolvers
# imports the same `init` and `solve!`.
import CommonSolve: init, step!, solve!

import Base: Callable
import GeometricBase: equations, nconstraints, parameters, tableau
import GeometricBase: initialguess, initialstate, initialtime
import GeometricBase: timestep, timespan
import GeometricBase: reset!, solutionstep!, update!
import GeometricBase: solution, solutionkeys, state, vectorfield
import GeometricBase: integrate, integrate!
import GeometricBase: periodic, verifyrange
import GeometricBase: AbstractVariable, AbstractScalarVariable, AbstractStateVariable,
                      TimeVariable

# The names below are all defined upstream, and importing them is what makes the definitions
# further down this package *extensions* of those functions rather than new ones. Without the
# import, a bare `f(::T) = ...` here declares a second generic function of the same name and
# nothing says so — for the unexported ones because `using` never brought the name into scope to
# clash with, and for `problem`, which `GeometricEquations` does export, because a definition here
# wins over a name a `using` only made visible.
#
# `isexplicit` and friends are the case that matters: `RungeKutta` and `GeometricIntegrators`
# attach method properties to `GeometricBase`'s generics, and `GeometricBase.isAbstractMethod`
# reads them from there, so a property recorded on a separate function is invisible to both.
import GeometricBase: isexplicit, isimplicit, issymmetric, issymplectic,
                      isenergypreserving, isstifflyaccurate
import GeometricBase: reference
import GeometricEquations: problem

# The solver-free view of an integrator and the step solve are public, not exported: a package
# that implements `integrate_step!` calls `solve_step!`, and a residual receives the view. A
# method types its solver by parameters with an extra element through `step_parameters`. A method
# whose solver depends on the element type of the problem or on an option adds a method to
# `initsolver`. An integrator type whose member view of an ensemble differs from that of a
# `GeometricIntegrator` adds a method to `memberintegrator`.
public withoutsolver, solve_step!, step_parameters, initsolver, memberintegrator

# The conformance test of a method, for its author, is public and not exported.
public Conformance

# The iteration interface is public and not exported, as in CommonSolve.
public init, step!, solve!, IntegratorRun

# The solution step of an integrator is public and not exported: a package that runs the step
# loop itself builds it with `solutionstep`.
public solutionstep

# The problem unions of GeometricEquations also cover the constrained variants, that is
# `AbstractProblemODE` includes `DAEProblem`, `AbstractProblemPODE` includes `PDAEProblem` and
# `HDAEProblem`, and `AbstractProblemIODE` includes `IDAEProblem` and `LDAEProblem`. An
# integrator that does not enforce a constraint must not accept those, as it would otherwise
# silently return a solution that ignores it, so the integrators in this package dispatch on
# the unconstrained unions below. A combination that is left unimplemented is rejected with an
# `ArgumentError` naming method and problem, by `initsolver` for a method that solves and by
# the `integrate_step!` fallback in `src/integrator.jl` for one that does not.
const ProblemODE{DT, TT} = Union{ODEProblem{DT, TT}, SubstepProblem{DT, TT}}
const ProblemIODE{DT, TT} = Union{IODEProblem{DT, TT}, LODEProblem{DT, TT}}
const ProblemPODE{DT, TT} = Union{PODEProblem{DT, TT}, HODEProblem{DT, TT}}

export update!, reset!
export State

export InitialGuess, NoInitialGuess
export initialguess!

include("initialguess.jl")

export Extrapolation, NoExtrapolation
export EulerExtrapolation,
       MidpointExtrapolation,
       HermiteExtrapolation,
       NormalizedHermiteExtrapolation
export extrapolate!, solutionstep!

include("extrapolation/extrapolation.jl")
include("extrapolation/aitken_neville.jl")
include("extrapolation/euler.jl")
include("extrapolation/hermite.jl")
include("extrapolation/midpoint.jl")

export GeometricMethod
export default_solver, default_iguess, default_projection, default_extrapolation
export initmethod, internal_variables, nullvector, tableau
export isexplicit, isimplicit, issymmetric, issymplectic, isenergypreserving,
       isstifflyaccurate
export isodemethod, ispodemethod, ishodemethod, isiodemethod, islodemethod, issodemethod
export isdaemethod, ispdaemethod, ishdaemethod, isidaemethod, isldaemethod

include("method.jl")

export SolutionStep
export parameters, solution, state, vectorfield
export current, history, previous

include("solutionstep.jl")
include("solution.jl")

export Cache, CacheDict, NoCache
export cache, nlsolution

include("cache.jl")

export AbstractGeometricIntegrator, GeometricIntegrator
export integrate, integrate!, integrate_step!

include("integrate.jl")
include("integrator.jl")
include("solvers.jl")

export NoProjection, projection

include("projection.jl")

export ExplicitEuler, ImplicitEuler
export SymplecticEulerMethod, SymplecticEulerA, SymplecticEulerB
export ImplicitMidpoint, CrankNicolson

include("integrators/explicit_euler.jl")
include("integrators/implicit_euler.jl")
include("integrators/symplectic_euler.jl")
include("integrators/implicit_midpoint.jl")
include("integrators/crank_nicolson.jl")

include("conformance.jl")

end
