"""
Abstract supertype of the methods that compose the steps of other methods.
"""
abstract type AbstractCompositionMethod <: SODEMethod end

@doc raw"""
Composition integrator for the solution of initial value problems
```math
\dot{q} (t) = v(t, q(t)) , \qquad q(t_{0}) = q_{0} ,
```
whose vector field ``v`` is given as a sum of vector fields
```math
v (t) = v_1 (t) + ... + v_r (t) .
```

`Composition` has one main constructor:
```julia
Composition(methods, splitting)
```
The first argument is a tuple with one method per vector field ``v_i``, which solves the
substeps of ``v_i``, or one method that solves all substeps,
and the second argument is a splitting method.
A second convenience constructor uses the [`ExactSolution`](@ref) for all steps:
```julia
Composition(splitting) = Composition(ExactSolution(), splitting)
```
This constructs a composition method that is equivalent to a plain [`Splitting`](@ref).
In order to include exact solutions in the composition, the [`ExactSolution`](@ref) method
implements the general integrator interface.

Each stage of the splitting with a nonzero weight is one substep. Adjacent stages of one vector
field are merged only where every method is the [`ExactSolution`](@ref), because two steps of an
approximate method are not one step of the sum of their lengths. Where a ``v_i`` depends on
``t``, merging changes the result, see [`compress_stages`](@ref), so a composition of exact
solutions can differ from one in which another method solves a different vector field.

The integrator takes the keywords `solvers` and `initialguesses`, each a tuple with one entry per
vector field. An entry `missing` stands for the default of the method, and so does a keyword that is
not given. The default initial guess of an implicit method needs a problem whose times have a
floating-point type. A method that does not take an integer time step on an `ODEProblem` does not
take it in a composition either.

Stages `(f, c)` of the splitting method with different numbers of indices and weights, with an index
of no vector field or with a weight that is not finite raise an `ArgumentError`.

The substeps of a step do not follow each other in time. A substep of the
[`ExactSolution`](@ref) starts at the time of the start of the step, as in [`Splitting`](@ref). A
substep of any other method of this package ends at the time of the end of the step. So where a
``v_i`` depends on ``t``, a composition has in general only order 1, whatever the order of its
splitting method.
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

# The methods of a composition for a problem with `r` pieces, one per piece.
submethods(c::Composition{<:Tuple}, r) = c.methods
submethods(c::Composition{<:GeometricMethod}, r) = ntuple(_ -> c.methods, r)

"""
The integrator of a [`Composition`](@ref) on an `SODEProblem`. It holds one sub-integrator per
substep, each a [`GeometricIntegrator`](@ref) on the `SubstepProblem` of its stage of the
splitting, and a step takes one step of each of them in their order.

The status of a step is that of its substeps, merged by [`merge_status`](@ref). A substep with the
status `NONFINITE` or `SINGULAR` ends the step before the next substep. The integrator takes a
`record` where one of its sub-integrators has a solver.
"""
struct CompositionIntegrator{
    MT <: Composition,
    PT <: SODEProblem,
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

# The keywords that are not `missing`. A sub-integrator takes the default of any other from the
# method that `initmethod` returns, which can be another one than the method of the composition.
given(; kwargs...) = [k => v for (k, v) in pairs(kwargs) if !ismissing(v)]

function GeometricIntegrator(problem::SODEProblem, comp::Composition; kwargs...)
    CompositionIntegrator(
        problem, splitting(comp), submethods(comp, nsteps(problem)); kwargs...)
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

function integrate_step!(sol, history, params, int::CompositionIntegrator)
    integrate_substeps!(sol, history, params, subints(int))
end

# Takes the steps of the sub-integrators `subints` in their order and merges their statuses. A
# substep without a solver gives no status, and a substep status `NONFINITE` or `SINGULAR` ends the
# step before the next substep. The generated body holds one block per sub-integrator, so that each
# has a known type and a step allocates nothing for any number of substeps. A loop allocates, and
# so does a recursion over a long tuple.
@generated function integrate_substeps!(sol, history, params, subints::Tuple)
    substeps = map(1:fieldcount(subints)) do i
        quote
            substatus = integrate_substep!(sol, history, params, subints[$i])
            status = merge_status(status, substatus)
            isfatal(substatus) && return status
        end
    end
    return quote
        status = nothing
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
