@doc raw"""
Splitting integrator for the solution of initial value problems
```math
\dot{q} (t) = v(t, q(t)) , \qquad q(t_{0}) = q_{0} ,
```
whose vector field ``v`` is given as a sum of vector fields
```math
v (t) = v_1 (t) + ... + v_r (t) .
```

`Splitting` has three constructors, of which the last two are the same:
```julia
Splitting(f::AbstractVector{<:Integer}, c::AbstractVector)
Splitting(method::AbstractSplittingMethod, problem::SODEProblem)
Splitting(problem::SODEProblem, method::AbstractSplittingMethod)
```
The vectors `f` and `c` define the actual splitting method: `f` is a vector
of indices of the flows in the split equation (that is the exact solution which
can be obtained by `solutions(problem)`) to be solved
and `c` is a vector of the same size as `f` that contains the coefficients
for each splitting step, i.e., the resulting integrator has the form
```math
\varphi_{\tau} = \phi_{c[s] \tau}^{v_{f[s]}} \circ \dotsc \circ \phi_{c[2] \tau}^{v_{f[2]}} \circ \phi_{c[1] \tau}^{v_{f[1]}} .
```
The other two constructors take these vectors from the splitting method and
the problem, and [`compress_stages`](@ref) merges adjacent stages of one flow.

Each stage solves its flow from the time ``t`` of the start of the step to ``t + c[i] \tau``. So
where a ``v_i`` depends on ``t``, a splitting has in general only order 1, whatever the order of its
splitting method; [`Strang`](@ref) is an example. Merging adjacent stages of such a ``v_i`` changes
the result: the merged and the unmerged stages are two splittings with different errors.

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
        check_weights(weights)
        new{T}(collect(Int, f), weights)
    end
end

# Refuses weights that are not finite.
function check_weights(weights)
    all(isfinite, weights) ||
        throw(ArgumentError("the weights must be finite, got $(weights)"))
    return nothing
end

Splitting(f::AbstractVector{<:Integer}, c::AbstractVector{T}) where {T} = Splitting{T}(f, c)

function Splitting(method::AbstractSplittingMethod, problem::SODEProblem)
    Splitting(compress_stages(coefficients(problem, method)...)...)
end
function Splitting(problem::SODEProblem, method::AbstractSplittingMethod)
    Splitting(method, problem)
end

# The number of pieces of the vector field of a problem, which is one where the problem is not split.
npieces(problem::SODEProblem) = nsteps(problem)
npieces(::EquationProblem) = 1

# Refuses an integrator with no stage, or with a stage of a piece that the problem does not have.
function check_pieces(f, problem::EquationProblem)
    isempty(f) && throw(ArgumentError("a splitting needs at least one stage"))
    maximum(f) ≤ npieces(problem) || throw(ArgumentError(
        "the stages of the splitting use piece $(maximum(f)) of a problem with " *
        "$(npieces(problem)) pieces"))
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
needs_vectorfields(::Splitting) = false

function initmethod(method::AbstractSplittingMethod, problem::SODEProblem)
    check_solution(method, problem)
    return Splitting(method, problem)
end

function initmethod(method::Splitting, problem::SODEProblem)
    check_solution(method, problem)
    check_pieces(method.f, problem)
    return method
end

"""
Splitting integrator cache. `SplittingCache{DT}(q₀)` holds an array of zeros with the element type
`DT`, of the kind and the axes of the array `q₀`.
"""
struct SplittingCache{DT, AT <: AbstractArray{DT}} <: ODEIntegratorCache{DT}
    q::AT

    function SplittingCache{DT}(q₀::AbstractArray) where {DT}
        q = fill!(similar(q₀, DT), zero(DT))
        new{DT, typeof(q)}(q)
    end
end

# `similar` of a state variable is an `Array`, and that of its parent is of the parent's kind.
function Cache{ST}(problem::SODEProblem, method::Splitting; kwargs...) where {ST}
    SplittingCache{ST}(parent(initial_conditions(problem).q); kwargs...)
end

@inline CacheType(ST, ::SODEProblem, ::Splitting) = SplittingCache{ST}

function integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:Splitting, <:SODEProblem})
    # compute splitting steps
    for i in eachindex(method(int).f, method(int).c)
        # a stage of zero weight is the identity
        iszero(method(int).c[i]) && continue

        # copy previous solution and compute the end time of the stage
        cache(int).q .= sol.q
        t = sol.t + timestep(int) * (method(int).c[i] - 1)

        # compute new solution
        solve_piece!(solutions(problem(int)).q, method(int).f[i],
            sol.q, t, cache(int).q, sol.t - timestep(int), params)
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
