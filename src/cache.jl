
abstract type Cache{DT} end

struct NoCache{DT} <: Cache{DT} end

Cache{DT}(::AbstractProblem, ::GeometricMethod) where {DT} = NoCache{DT}()
function Cache(problem::AbstractProblem, method::GeometricMethod)
    Cache{datatype(problem)}(problem, method)
end

CacheType(T, problem::AbstractProblem, method::GeometricMethod) = NoCache{T}

reset!(::Cache, args...) = nothing

abstract type IntegratorCache{DT} <: Cache{DT} end

abstract type ODEIntegratorCache{DT} <: IntegratorCache{DT} end
abstract type DAEIntegratorCache{DT} <: IntegratorCache{DT} end
abstract type IODEIntegratorCache{DT} <: IntegratorCache{DT} end
abstract type IDAEIntegratorCache{DT} <: IntegratorCache{DT} end
abstract type PODEIntegratorCache{DT} <: IntegratorCache{DT} end
abstract type PDAEIntegratorCache{DT} <: IntegratorCache{DT} end
abstract type DELEIntegratorCache{DT} <: IntegratorCache{DT} end

# cache(::AbstractIntegrator, DT) = nothing
# cache(::AbstractIntegrator) = nothing

copy_internal_variables!(::SolutionStep, ::Union{IntegratorCache, NoCache}) = nothing

nlsolution(::NoCache) = missing
nlsolution(::IntegratorCache) = missing

"""
    CacheDict(problem, method)

The caches of an integrator, one per data type. The cache of `datatype(problem)`, the working
type, is built at construction and held in the field `cache` of its concrete type, so that
`c[datatype(problem)]` and `cache(c)` read it with no lookup. The cache of every other data
type, such as the dual type of a Jacobian by automatic differentiation, is built at its first
lookup and held in the field `caches`, a `Dict{DataType, Cache}` keyed by the type alone.

One integrator, and so one `CacheDict`, serves one task at a time: a run on another thread
reads the same caches and adds no entry. An ensemble with `threads = true` builds one integrator,
and so one `CacheDict`, per task.
"""
struct CacheDict{PT, MT, CT <: Cache}
    problem::PT
    method::MT
    cache::CT
    caches::Dict{DataType, Cache}

    function CacheDict(prob::AbstractProblem, method::GeometricMethod)
        c = Cache{datatype(prob)}(prob, method)
        others = Dict{DataType, Cache}()
        new{typeof(prob), typeof(method), typeof(c)}(prob, method, c, others)
    end
end

@inline function Base.getindex(c::CacheDict, ST::DataType)
    ST === datatype(c.problem) && return c.cache
    if haskey(c.caches, ST)
        c.caches[ST]
    else
        c.caches[ST] = Cache{ST}(c.problem, c.method)
    end::CacheType(ST, c.problem, c.method)
end

function updateall!(c::CacheDict, data)
    update!(c.cache, data...)
    for (_, cache) in c.caches
        update!(cache, data...)
    end
end

# resets the cache of the working type and the cache of every other data type
function reset!(c::CacheDict)
    reset!(c.cache)
    for (_, cache) in c.caches
        reset!(cache)
    end
    nothing
end

cache(c::CacheDict) = c.cache
nlsolution(c::CacheDict) = nlsolution(cache(c))
