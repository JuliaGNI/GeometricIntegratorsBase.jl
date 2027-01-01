"""
Abstract supertype of the methods that compose the steps of other methods.
"""
abstract type AbstractCompositionMethod <: SODEMethod end

@doc raw"""
Composition of the steps of one or several methods into one step, with the weights of a splitting
method as the fractions of the time step.

`Composition` has one main constructor:
```julia
Composition(methods, splitting)
```
The first argument is one method that solves all substeps, or a tuple of methods for an
`SODEProblem`, and the second argument is a splitting method.
A second convenience constructor uses the [`ExactSolution`](@ref) for all steps:
```julia
Composition(splitting) = Composition(ExactSolution(), splitting)
```

# Problems with one vector field

On every problem that is no `SODEProblem`, such as an `ODEProblem`, a `PODEProblem` or a
`HODEProblem`, the composition takes one method, which integrates the whole equation. The weights
``c_1, \dotsc, c_s`` are those of the splitting method for one piece. Each weight that is not zero
is one substep of the length ``c_k h`` with the step ``h`` of the problem, and a negative weight is a
step back in time. Adjacent substeps are not merged. The substeps follow each other in time:
substep ``k`` of the step from ``t_n`` ends at ``t_n + (c_1 + \dotsc + c_k) h``. So the composition
of a symmetric method of order 2 with the weights ``a, 1 - 2a, a``, where
``a = 1 / (2 - 2^{1/3})``, has order 4, also where the equation depends on time.

On these problems the integrator refuses, with an `ArgumentError` at its construction,

* a `DELEProblem`, because a step of its methods starts from two states of the history, which a
  substep does not move,
* a tuple of methods, also one with a single entry,
* the [`ExactSolution`](@ref), and so `Composition(splitting)`, because only an `SODEProblem` holds
  exact solutions,
* times of a type that is no `AbstractFloat`, which cannot hold the end of every substep.

A problem that the method does not integrate is refused by the method itself.

A composition does not cover stochastic problems, such as an `SDEProblem`, and does not refuse them
by name: a prescribed noise process belongs to the steps of the problem and not to its substeps.
In the same way, on any other problem it does not cover a method that computes its step from the
states of the history, and does not refuse it: the history holds the states at the steps of the
problem and not at its substeps. An initial guess can read the history.

# Split problems

An `SODEProblem` is an initial value problem
```math
\dot{q} (t) = v(t, q(t)) , \qquad q(t_{0}) = q_{0} ,
```
whose vector field ``v`` is given as a sum of vector fields
```math
v (t) = v_1 (t) + ... + v_r (t) .
```
The composition takes a tuple with one method per vector field ``v_i``, which solves the substeps
of ``v_i``, or one method that solves all substeps.
`Composition(splitting)` is equivalent to a plain [`Splitting`](@ref).
In order to include exact solutions in the composition, the [`ExactSolution`](@ref) method
implements the general integrator interface.

Each stage of the splitting with a nonzero weight is one substep. Adjacent stages of one vector
field are merged only where every method is the [`ExactSolution`](@ref), because two steps of an
approximate method are not one step of the sum of their lengths. Where a ``v_i`` depends on
``t``, merging changes the result, see [`compress_stages`](@ref), so a composition of exact
solutions can differ from one in which another method solves a different vector field.

The default initial guess of an implicit method needs a problem whose times have a
floating-point type. A method that does not take an integer time step on an `ODEProblem` does not
take it in a composition either.

The substeps of a step of an `SODEProblem` do not follow each other in time. A substep of the
[`ExactSolution`](@ref) starts at the time of the start of the step, as in [`Splitting`](@ref). A
substep of any other method of this package ends at the time of the end of the step. So where a
``v_i`` depends on ``t``, a composition has in general only order 1, whatever the order of its
splitting method.

# Keywords and stages

The integrator takes the keywords `solvers` and `initialguesses`, each a tuple with one entry per
vector field, so with one entry for a problem that is no `SODEProblem`. An entry `missing` stands for
the default of the method, and so does a keyword that is not given. On a problem that is no
`SODEProblem`, the method can itself be a composition. It then takes the entry as its own one entry,
so `solvers = (solver,)` gives `solver` to the method that is no composition, at any depth.

Stages `(f, c)` of the splitting method with different numbers of indices and weights, with an index
of no vector field or with a weight that is not finite raise an `ArgumentError`.

[`needs_vectorfields`](@ref) of a composition is `false` where it is `false` for each of its methods.
"""
struct Composition{MT, ST <: AbstractSplittingMethod} <: AbstractCompositionMethod
    methods::MT
    splitting::ST
end

Composition(splitting::AbstractSplittingMethod) = Composition(ExactSolution(), splitting)

splitting(c::Composition) = c.splitting

# The extrapolation of the first method that needs one: a Hermite initial guess of a sub-integrator
# reads the history of the step.
default_extrapolation(c::Composition{<:GeometricMethod}) = default_extrapolation(c.methods)

function default_extrapolation(c::Composition{<:Tuple})
    for m in c.methods
        extrap = default_extrapolation(m)
        extrap isa NoExtrapolation || return extrap
    end
    return NoExtrapolation()
end

# A Hermite initial guess of one sub-integrator reads the vector fields of the history.
needs_vectorfields(c::Composition{<:GeometricMethod}) = needs_vectorfields(c.methods)
needs_vectorfields(c::Composition{<:Tuple}) = any(needs_vectorfields, c.methods)

"""
The integrator of a [`Composition`](@ref). It holds one sub-integrator per substep, and a step takes
one step of each of them in their order. On an `SODEProblem`, each sub-integrator is a
[`GeometricIntegrator`](@ref) on the `SubstepProblem` of its stage of the splitting. On any other
problem, it is the integrator of the one method on a problem of the same type, with the time step of
the substep.

On a problem that is no `SODEProblem`, the time of the state is the end of the substep during that
substep. After the step, it is again the end of the step, also where a substep ends the step early.
An exception out of a substep leaves the time of that substep.

The status of a step is that of its substeps, merged by [`merge_status`](@ref). A substep with the
status `NONFINITE` or `SINGULAR` ends the step before the next substep. The integrator takes a
`record` where one of its sub-integrators has a solver.
"""
struct CompositionIntegrator{
    MT <: Composition,
    PT <: EquationProblem,
    SIT <: Tuple{Vararg{AbstractGeometricIntegrator}}
} <: AbstractGeometricIntegrator
    problem::PT
    method::MT
    subints::SIT
end

function CompositionIntegrator(
        problem::SODEProblem,
        splitting::AbstractSplittingMethod,
        methods::Tuple;
        solvers = map(Returns(missing), methods),
        initialguesses = map(Returns(missing), methods))
    r = nsteps(problem)
    length(methods) == length(solvers) == length(initialguesses) == r ||
        throw(ArgumentError("a composition for a problem with $(r) pieces needs $(r) methods, " *
                            "solvers and initial guesses, got $(length(methods)), " *
                            "$(length(solvers)) and $(length(initialguesses))"))

    # get splitting indices and coefficients
    f, c = coefficients(problem, splitting)
    if all(m -> m isa ExactSolution, methods)
        f, c = compress_stages(f, c)
    else
        check_stages(f, c)
        nonzero = findall(!iszero, c)
        f, c = f[nonzero], c[nonzero]
        # the initial guess of a substep needs its times in the type of the history's times
        TT = timetype(problem)
        TT <: AbstractFloat && (c = collect(TT, c))
    end
    check_weights(c)
    check_pieces(f, problem)

    # construct composition integrators
    subints = Tuple(GeometricIntegrator(SubstepProblem(problem, c[i], f[i]), methods[f[i]];
                        given(solver = solvers[f[i]], initialguess = initialguesses[f[i]])...)
    for i in eachindex(f, c))

    CompositionIntegrator(problem, Composition(methods, splitting), subints)
end

function CompositionIntegrator(
        problem::SODEProblem,
        splitting::AbstractSplittingMethod,
        method::GeometricMethod; kwargs...)
    CompositionIntegrator(problem, splitting, ntuple(_ -> method, nsteps(problem)); kwargs...)
end

function CompositionIntegrator(
        problem::EquationProblem,
        splitting::AbstractSplittingMethod,
        method::GeometricMethod;
        solvers = (missing,),
        initialguesses = (missing,))
    check_composition(problem, method)
    length(solvers) == length(initialguesses) == 1 ||
        throw(ArgumentError("a composition on a problem of type $(equationname(problem)) needs " *
                            "one solver and one initial guess, got $(length(solvers)) and " *
                            "$(length(initialguesses))"))

    options = subint_options(method, only(solvers), only(initialguesses))
    subints = Tuple(GeometricIntegrator(substep, method; options...)
    for substep in substep_problems(problem, splitting))

    CompositionIntegrator(problem, Composition(method, splitting), subints)
end

function CompositionIntegrator(
        problem::EquationProblem, ::AbstractSplittingMethod, methods::Tuple; kwargs...)
    check_composition(problem, methods)
end

equationname(problem::EquationProblem) = nameof(typeof(equation(problem)))

# Refuses the problems, the methods and the time types that a composition on a problem that is no
# `SODEProblem` does not take. The check for a `DELEProblem` is in the body, because a separate method
# for it is ambiguous with the refusal of `ExactSolution`.
function check_composition(problem::EquationProblem, ::Union{Tuple, ExactSolution})
    throw(ArgumentError("Composition does not support problems of type $(equationname(problem)) " *
                        "with a tuple of methods or with ExactSolution: it needs one method " *
                        "that integrates the whole equation"))
end

function check_composition(problem::EquationProblem, ::GeometricMethod)
    problem isa DELEProblem &&
        throw(ArgumentError("Composition does not support problems of type " *
                            "$(equationname(problem)): a step of their methods starts from two " *
                            "states of the history, which a substep does not move"))
    timetype(problem) <: AbstractFloat ||
        throw(ArgumentError("Composition needs times of a floating-point type on a problem of " *
                            "type $(equationname(problem)), got $(timetype(problem)): a substep " *
                            "ends at a fraction of the time step"))
    return nothing
end

# The problems of the substeps of `problem`, which has one vector field: `problem` with the time
# step of each stage of nonzero weight, in the time type of `problem`, so that all have its type.
function substep_problems(problem::EquationProblem, splitting::AbstractSplittingMethod)
    f, c = coefficients(splitting, 1, weighttype(datatype(problem)))
    check_stages(f, c)
    weights = collect(timetype(problem), c)
    nonzero = findall(!iszero, weights)
    check_weights(weights)
    check_pieces(f[nonzero], problem)
    return [EquationProblem(
                equation(problem), timespan(problem), weight * timestep(problem),
                problem.ics, parameters(problem)) for weight in weights[nonzero]]
end

# The keywords that are not `missing`. A sub-integrator takes the default of any other from the
# method that `initmethod` returns, which can be another one than the method of the composition.
given(; kwargs...) = [k => v for (k, v) in pairs(kwargs) if !ismissing(v)]

# The keywords that pass `solver` and `initialguess` to the integrator of `method` on a problem with
# one vector field. A composition takes each as its one entry, also where it is `missing`.
function subint_options(::GeometricMethod, solver, initialguess)
    given(; solver, initialguess)
end

function subint_options(::Composition, solver, initialguess)
    (solvers = (solver,), initialguesses = (initialguess,))
end

function GeometricIntegrator(problem::EquationProblem, comp::Composition; kwargs...)
    CompositionIntegrator(problem, splitting(comp), comp.methods; kwargs...)
end

cache(int::CompositionIntegrator) = NoCache{datatype(problem(int))}()
problem(int::CompositionIntegrator) = int.problem
subints(int::CompositionIntegrator) = int.subints
method(int::CompositionIntegrator) = int.method

# The solvers are those of the sub-integrators, so no method of `solver` applies.
hassolver(int::CompositionIntegrator) = any(hassolver, subints(int))

Base.ndims(int::CompositionIntegrator) = length(vec(initial_conditions(problem(int)).q))

timestep(int::CompositionIntegrator) = timestep(problem(int))

initial_guess!(sol, history, params, ::CompositionIntegrator) = nothing

"""
    reset!(int::CompositionIntegrator)

Reset every sub-integrator of `int`.
"""
reset!(int::CompositionIntegrator) = foreach(reset!, subints(int))

# Each sub-integrator of the member shares its caches and its solver with that of `int`.
function memberintegrator(int::CompositionIntegrator, member::SODEProblem)
    members = map(subints(int)) do subint
        substep = problem(subint)
        memberintegrator(
            subint, SubstepProblem(member, substep.coefficient, substep.index))
    end
    CompositionIntegrator(member, method(int), members)
end

function memberintegrator(int::CompositionIntegrator, member::EquationProblem)
    substeps = substep_problems(member, splitting(method(int)))
    members = Tuple(memberintegrator(subint, substep)
    for (subint, substep) in zip(subints(int), substeps))
    CompositionIntegrator(member, method(int), members)
end

function integrate_step!(sol, history, params, int::CompositionIntegrator)
    # The step starts at `sol.t - timestep(int)`. The history holds another time where this
    # integrator takes a substep of another composition.
    t = sol.t
    status = integrate_substeps!(
        sol, history, params, subints(int), problem(int), t - timestep(int))
    sol.t = t
    return status
end

# Sets `sol.t` to the end of the next substep, which `subint` takes, and returns the time from the
# start `t̄` of the step to that end, where `τ` is that time for the substep before. The substeps of
# an `SODEProblem` do not follow each other in time, and leave `sol.t` at the end of the step.
advance!(sol, subint, ::SODEProblem, t̄, τ) = τ

function advance!(sol, subint, ::EquationProblem, t̄, τ)
    τ += timestep(subint)
    sol.t = t̄ + τ
    return τ
end

# Takes the steps of the sub-integrators `subints` of `problem` in their order, from the time `t̄`,
# and merges their statuses. A substep without a solver gives no status, and a substep status
# `NONFINITE` or `SINGULAR` ends the step before the next substep. The generated body holds one block
# per sub-integrator, so that each has a known type and a step allocates nothing for any number of
# substeps. A loop allocates, and so does a recursion over a long tuple.
@generated function integrate_substeps!(sol, history, params, subints::Tuple, problem, t̄)
    substeps = map(1:fieldcount(subints)) do i
        quote
            τ = advance!(sol, subints[$i], problem, t̄, τ)
            substatus = integrate_substep!(sol, history, params, subints[$i])
            status = merge_status(status, substatus)
            isfatal(substatus) && return status
        end
    end
    return quote
        status = nothing
        τ = zero(t̄)
        $(substeps...)
        return status
    end
end

function integrate_substep!(sol, history, params, subint)
    # compute initial guess for subint
    initial_guess!(sol, history, params, subint)

    # integrate one timestep with subint
    return step_status(integrate_step!(sol, history, params, subint), subint)
end
