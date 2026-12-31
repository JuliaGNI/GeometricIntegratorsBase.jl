@doc raw"""
Splitting integrator for the solution of initial value problems
```math
\dot{q} (t) = v(t, q(t)) , \qquad q(t_{0}) = q_{0} ,
```
whose vector field ``v`` is given as a sum of vector fields
```math
v (t) = v_1 (t) + ... + v_r (t) .
```

`Splitting` has two constructors:
```julia
Splitting(f::AbstractVector{<:Integer}, c::AbstractVector)
Splitting(method::AbstractSplittingMethod, problem::SODEProblem)
```
The vectors `f` and `c` define the actual splitting method: `f` is a vector
of indices of the flows in the split equation (that is the exact solution which
can be obtained by `solutions(problem)`) to be solved
and `c` is a vector of the same size as `f` that contains the coefficients
for each splitting step, i.e., the resulting integrator has the form
```math
\varphi_{\tau} = \phi_{c[s] \tau}^{v_{f[s]}} \circ \dotsc \circ \phi_{c[2] \tau}^{v_{f[2]}} \circ \phi_{c[1] \tau}^{v_{f[1]}} .
```
In the second constructor, these vectors are constructed from the splitting method and
the problem, and [`compress_stages`](@ref) merges adjacent stages of one flow.

Each stage solves its flow from the time ``t`` of the start of the step to ``t + c[i] \tau``. A
splitting has the order of its splitting method only where no ``v_i`` depends on ``t``;
[`Strang`](@ref) has order 1 on an explicitly time-dependent problem.

Empty vectors, vectors of different lengths, an index less than 1, and a coefficient that is not
finite or of no concrete real type raise an `ArgumentError`. So does an integrator for a problem
that has no exact solutions, or fewer pieces than an index of `f` asks for.
"""
struct Splitting{T} <: SODEMethod
    f::Vector{Int}
    c::Vector{T}

    function Splitting{T}(f::AbstractVector{<:Integer}, c::AbstractVector) where {T}
        isconcretetype(T) && T <: Real || throw(ArgumentError(
            "the weights of a splitting must have a concrete real type, got $(T)"))
        isempty(f) && throw(ArgumentError("a splitting needs at least one stage"))
        check_stages(f, c)
        weights = collect(T, c)
        all(isfinite, weights) ||
            throw(ArgumentError("the weights must be finite, got $(weights)"))
        new{T}(collect(Int, f), weights)
    end
end

Splitting(f::AbstractVector{<:Integer}, c::AbstractVector{T}) where {T} = Splitting{T}(f, c)

function Splitting(method::AbstractSplittingMethod, problem::SODEProblem)
    Splitting(compress_stages(coefficients(problem, method)...)...)
end
function Splitting(problem::SODEProblem, method::AbstractSplittingMethod)
    Splitting(method, problem)
end

# Refuses an integrator with no stage, or with a stage of a piece that the problem does not have.
function check_pieces(f, problem::SODEProblem)
    isempty(f) && throw(ArgumentError("a splitting needs at least one stage"))
    maximum(f) ≤ nsteps(problem) || throw(ArgumentError(
        "the stages of the splitting use piece $(maximum(f)) of a problem with " *
        "$(nsteps(problem)) pieces"))
    return nothing
end

"""
    coefficients(method::Splitting)

The stages of `method` as the `NamedTuple` `(f, c)`.
"""
coefficients(method::Splitting) = (f = method.f, c = method.c)

isexplicit(::Splitting) = true
isimplicit(::Splitting) = false

default_extrapolation(::Splitting) = NoExtrapolation()

function initmethod(method::AbstractSplittingMethod, problem::SODEProblem)
    check_solution(method, problem)
    return Splitting(method, problem)
end

function initmethod(method::Splitting, problem::SODEProblem)
    check_solution(method, problem)
    check_pieces(method.f, problem)
    return method
end

"Splitting integrator cache."
mutable struct SplittingCache{DT, TT, AT} <: ODEIntegratorCache{DT}
    q::AT
    t::TT

    function SplittingCache{DT, TT}(q₀::AT) where {DT, TT, AT <: AbstractArray{DT}}
        new{DT, TT, AT}(zero(q₀), zero(TT))
    end
end

function Cache{ST}(problem::SODEProblem, method::Splitting; kwargs...) where {ST}
    SplittingCache{ST, typeof(timestep(problem))}(initial_conditions(problem).q; kwargs...)
end

@inline CacheType(ST, problem::SODEProblem, ::Splitting) = SplittingCache{
    ST, typeof(timestep(problem))}

function integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:Splitting, <:SODEProblem})
    # compute splitting steps
    for i in eachindex(method(int).f, method(int).c)
        # a stage of zero weight is the identity
        iszero(method(int).c[i]) && continue

        # copy previous solution and compute time
        cache(int).q .= sol.q
        cache(int).t = sol.t + timestep(int) * (method(int).c[i] - 1)

        # compute new solution
        solve_piece!(solutions(problem(int)).q, method(int).f[i],
            sol.q, cache(int).t, cache(int).q, sol.t - timestep(int), params)
    end

    return nothing
end

# Calls the flow `i` of the tuple `flows`. The recursion over the tuple gives each call a flow of a
# known type, so that a step allocates nothing; `flows[i]` allocates for five pieces.
@inline function solve_piece!(flows::Tuple, i, q₁, t₁, q₀, t₀, params)
    if i == 1
        first(flows)(q₁, t₁, q₀, t₀, params)
    else
        solve_piece!(Base.tail(flows), i - 1, q₁, t₁, q₀, t₀, params)
    end
    return nothing
end
