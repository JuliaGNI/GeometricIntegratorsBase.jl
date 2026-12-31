"""
The exact solution of one piece of an [`SODE`](@extref GeometricEquations.SODE), as a method that
integrates a `SubstepProblem`. It is the default method of a [`Composition`](@ref).

The integrator refuses a problem of any other type, and an `SODE` that holds no exact solutions,
with an `ArgumentError`.
"""
struct ExactSolution <: GeometricMethod end

isexplicit(::ExactSolution) = true
isimplicit(::ExactSolution) = false

default_extrapolation(::ExactSolution) = NoExtrapolation()

# Refuses a problem without the exact solutions that `method` evaluates.
function check_solution(method::GeometricMethod, problem::Union{
        SODEProblem, SubstepProblem})
    hassolution(equation(problem)) || throw(ArgumentError(string(
        nameof(typeof(method)), " needs the exact solution of each piece, and the ",
        nameof(typeof(equation(problem))), " of the problem holds none.")))
    return nothing
end

function initmethod(method::ExactSolution, problem::SubstepProblem)
    check_solution(method, problem)
    return method
end

function Cache{ST}(problem::SubstepProblem, method::ExactSolution; kwargs...) where {ST}
    SplittingCache{ST, typeof(timestep(problem))}(initial_conditions(problem).q; kwargs...)
end

@inline CacheType(ST, problem::SubstepProblem, ::ExactSolution) = SplittingCache{
    ST, typeof(timestep(problem))}

function integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:ExactSolution, <:SubstepProblem})
    # copy previous solution
    cache(int).q .= sol.q

    # compute new solution
    solutions(problem(int)).q(
        sol.q, history[1].t + timestep(int), cache(int).q, history[1].t, params)

    return nothing
end
