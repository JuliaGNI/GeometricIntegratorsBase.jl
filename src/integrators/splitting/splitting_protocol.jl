"""
Abstract supertype of the splitting methods, which solve an `SODEProblem` with the vector field
``v = v_1 + \\dotsc + v_r`` by a sequence of flows of its pieces ``v_i``.

A splitting method `M` is defined by its method of `GeometricBase.coefficients`,

```julia
GeometricBase.coefficients(::M, r::Int, ::Type{T} = Float64) where {T}
```

which returns the stages `(f, c)` for `r` pieces: `f::Vector{Int}` holds the index of the piece of
each stage and `c::Vector{T}` its weight, in units of the time step and in the order in which the
stages are applied. No weight is zero. Adjacent stages of one piece stay apart, because only a
caller that solves each piece exactly may merge them, with [`compress_stages`](@ref).

A subtype sets `GeometricBase.order` and `issymmetric` where they are known. Every splitting
method is explicit, and its [`needs_vectorfields`](@ref) is `false`. [`Splitting`](@ref) applies a
splitting method to the exact solutions of the pieces, [`Composition`](@ref) to any integrators of
them. `Composition` also takes the weights of a splitting method for one piece, to compose the steps
of one method on a problem that is not split.
"""
abstract type AbstractSplittingMethod <: SODEMethod end

isexplicit(::AbstractSplittingMethod) = true
isimplicit(::AbstractSplittingMethod) = false

default_extrapolation(::AbstractSplittingMethod) = NoExtrapolation()
needs_vectorfields(::AbstractSplittingMethod) = false

# Refuses a number of pieces and a type of the weights for which no splitting has coefficients.
function check_coefficient_arguments(r, ::Type{T}) where {T}
    r isa Bool && throw(ArgumentError("the number of pieces must be an integer, got $(r)"))
    r ≥ 1 || throw(ArgumentError("the number of pieces must be at least 1, got $(r)"))
    isconcretetype(T) && T <: AbstractFloat || throw(ArgumentError(
        "the type of the weights must be a concrete floating-point type, got $(T)"))
    return nothing
end

"""
    coefficients(splitting::AbstractSplittingMethod, r::Int, ::Type{T} = Float64)

The stages `(f, c)` of `splitting` for a vector field of `r` pieces, with the piece indices
`f::Vector{Int}` and the weights `c::Vector{T}`, none of them zero. This function is
`GeometricBase.coefficients`.

An integer `r` that is no `Int` or less than 1, a `T` that is no concrete floating-point type, and a
splitting method that defines no coefficients raise an `ArgumentError`.
"""
function coefficients(
        splitting::AbstractSplittingMethod, r::Integer, ::Type{T} = Float64) where {T}
    check_coefficient_arguments(r, T)
    throw(ArgumentError("$(nameof(typeof(splitting))) defines no coefficients for " *
                        "$(r) pieces of the type $(typeof(r))"))
end

"""
    weighttype(::Type{T})

The type of the weights of a splitting for data of the element type `T`. For a real `T` it is the
type of `eps(float(T))`: `T` itself for a floating-point type of Base, `Float64` for `Int`, and the
value type for a dual number of ForwardDiff, also where dual numbers are nested. The weights do not
depend on the data, so they need no partial derivatives. For any other `T` it is `float(T)`.
"""
weighttype(::Type{T}) where {T} = float(T)
weighttype(::Type{T}) where {T <: Real} = typeof(eps(float(T)))

"""
    coefficients(problem::SODEProblem, splitting::AbstractSplittingMethod)

The stages of `splitting` for the pieces of `problem`, with weights in the type that
[`weighttype`](@ref) gives for its data.
"""
function coefficients(problem::SODEProblem, splitting::AbstractSplittingMethod)
    coefficients(splitting, nsteps(problem), weighttype(datatype(problem)))
end

# Refuses stages whose indices and weights do not pair up, or whose indices are not positive.
function check_stages(f, c)
    length(f) == length(c) || throw(ArgumentError(
        "the stages have $(length(f)) indices and $(length(c)) weights"))
    all(≥(1), f) || throw(ArgumentError("the piece indices must be at least 1, got $(f)"))
    return nothing
end

"""
    compress_stages(f::AbstractVector{<:Integer}, c::AbstractVector)

The stages `(f, c)` of a splitting without the stages of zero weight, and with adjacent stages of
one piece merged into one stage with the sum of their weights. Stages whose weights cancel are
dropped, and the stages that then become adjacent are merged too.

The result is the same map only where each piece is autonomous and solved exactly, because only the
exact flow of an autonomous vector field satisfies
``\\phi_{s} \\circ \\phi_{t} = \\phi_{s+t}``. Stages that an approximate integrator solves must
not be compressed. Where a piece depends on time, every stage of a [`Splitting`](@ref) starts at the
time of the start of the step, so merging its stages gives another map, also with exact solutions.

Vectors of different lengths and an index less than 1 raise an `ArgumentError`.
"""
function compress_stages(f::AbstractVector{<:Integer}, c::AbstractVector{T}) where {T}
    check_stages(f, c)
    pieces = Int[]
    weights = T[]
    for (piece, weight) in zip(f, c)
        iszero(weight) && continue
        if !isempty(pieces) && last(pieces) == piece
            weights[end] += weight
            if iszero(weights[end])
                pop!(pieces)
                pop!(weights)
            end
        else
            push!(pieces, piece)
            push!(weights, weight)
        end
    end
    return pieces, weights
end

@doc raw"""
Lie-Trotter Splitting A

For a vector field $\dot{x} = f_1 (t,x) +  f_2 (t,x)$, the splitting reads
```math
\Phi_{\Delta t} = \varphi^{2}_{\Delta t} \circ \varphi^{1}_{\Delta t}
```

Reference:

    H. F. Trotter.
    On the product of semi-groups of operators.
    Proceedings of the American Mathematical Society, Volume 10, Pages 545-551, 1959.
    doi: 10.1090/S0002-9939-1959-0108732-6.

"""
struct LieA <: AbstractSplittingMethod end

order(::Union{LieA, Type{LieA}}) = 1
issymmetric(::LieA) = false

function coefficients(::LieA, r::Int, ::Type{T} = Float64) where {T}
    check_coefficient_arguments(r, T)
    return collect(1:r), ones(T, r)
end

@doc raw"""
Lie-Trotter Splitting B

For a vector field $\dot{x} = f_1 (t,x) +  f_2 (t,x)$, the splitting reads
```math
\Phi_{\Delta t} = \varphi^{1}_{\Delta t} \circ \varphi^{2}_{\Delta t}
```

Reference:

    H. F. Trotter.
    On the product of semi-groups of operators.
    Proceedings of the American Mathematical Society, Volume 10, Pages 545-551, 1959.
    doi: 10.1090/S0002-9939-1959-0108732-6.

"""
struct LieB <: AbstractSplittingMethod end

order(::Union{LieB, Type{LieB}}) = 1
issymmetric(::LieB) = false

function coefficients(::LieB, r::Int, ::Type{T} = Float64) where {T}
    check_coefficient_arguments(r, T)
    return collect(r:-1:1), ones(T, r)
end

@doc raw"""
Strang Splitting

For a vector field $\dot{x} = f_1 (t,x) + f_2 (t,x)$, the splitting reads
```math
\Phi_{\Delta t} = \varphi^{1}_{\Delta t / 2} \circ \varphi^{2}_{\Delta t / 2} \circ \varphi^{2}_{\Delta t / 2} \circ \varphi^{1}_{\Delta t / 2}
```

[`Splitting`](@ref) solves each piece exactly and merges the two inner stages into one.

References:

    Gilbert Strang.
    On the construction and comparison of difference schemes.
    SIAM Journal on Numerical Analysis, Volume 5, Pages 506-517, 1968.
    doi: 10.1137/0705041.

    Gurij Ivanovich Marchuk.
    Some application of splitting-up methods to the solution of mathematical physics problems.
    Applications of Mathematics, Volume 13, Pages 103-132, 1968.
    doi: 10.21136/AM.1968.103142.

"""
struct Strang <: AbstractSplittingMethod end

"The same splitting as [`Strang`](@ref), under the name of its other author."
struct Marchuk <: AbstractSplittingMethod end

order(::Union{Strang, Type{Strang}, Marchuk, Type{Marchuk}}) = 2
issymmetric(::Union{Strang, Marchuk}) = true

function coefficients(::Union{Strang, Marchuk}, r::Int, ::Type{T} = Float64) where {T}
    check_coefficient_arguments(r, T)
    return [1:r; r:-1:1], fill(one(T) / 2, 2r)
end
