"""
    min_allocated([n::Int = 5,] f, args...; kw...)

Warm up `f(args...; kw...)` once and return the minimum byte allocation across `n >= 1`
subsequent calls. Throws an `ArgumentError` if `n < 1`.

Passing `f` and its arguments directly acts as a function barrier so that measurement
avoids dynamic-dispatch boxing from top-level or soft-scope bindings.
"""
function min_allocated(n::Int, f::F, args...; kw...) where {F}
    n >= 1 || throw(ArgumentError("min_allocated requires n >= 1, got n = $n"))
    f(args...; kw...)
    bytes = typemax(Int)
    for _ in 1:n
        bytes = min(bytes, @allocated f(args...; kw...))
    end
    return bytes
end
min_allocated(f::F, args...; kw...) where {F} = min_allocated(5, f, args...; kw...)
