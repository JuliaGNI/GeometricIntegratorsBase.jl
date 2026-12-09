using GeometricBase
using GeometricEquations
using GeometricIntegratorsBase
using Test

import GeometricIntegratorsBase: IntegratorCache, CacheType

include("helpers/harmonic_oscillator.jl")
using .HarmonicOscillator

prob = odeproblem()

struct TestMethod <: GeometricMethod end

struct TestCache{DT} <: IntegratorCache{DT}
    x::Vector{DT}
    q::Vector{DT}

    function TestCache{DT}(q) where {DT}
        x = zeros(DT, 2 * length(axes(q)))
        q = zero(similar(q, DT))
        new{DT}(x, q)
    end
end

@test Cache{Float64}(prob, TestMethod()) == NoCache{Float64}()
@test CacheType(Float64, prob, TestMethod()) == NoCache{Float64}

function Cache{ST}(problem::AbstractProblem, ::TestMethod; kwargs...) where {ST}
    TestCache{ST}(initial_conditions(problem).q; kwargs...)
end

CacheType(ST, ::AbstractProblem, ::TestMethod) = TestCache{ST}

@test typeof(Cache(prob, TestMethod())) <: TestCache{datatype(prob)}
@test typeof(Cache{datatype(prob)}(prob, TestMethod())) <: TestCache{datatype(prob)}

for ST in (Float32, Float64, Rational{Int64})
    @test CacheType(ST, prob, TestMethod()) == TestCache{ST}
end

tcache = Cache(prob, TestMethod())
caches = CacheDict(prob, TestMethod())

@test cache(caches) == caches[datatype(prob)]
@test ismissing(nlsolution(caches))

@test caches[Float32].x == zeros(Float32, axes(tcache.x))
@test caches[Float32].q == zeros(Float32, axes(tcache.q))

GeometricIntegratorsBase.update!(c::TestCache, q) = (c.q .= q; nothing)

# the bytes of the second of two calls, through a function barrier
allocations(f::F, args::A) where {F, A} = (f(args...); @allocated f(args...))

@testset "The cache of the working type and the Dict of the others" begin
    caches = CacheDict(prob, TestMethod())
    # the cache of `datatype(prob)` is a field of its concrete type, built at construction
    @test fieldtype(typeof(caches), :cache) === TestCache{Float64}
    @test caches.cache isa TestCache{Float64}
    @test keytype(caches.caches) === DataType
    @test isempty(caches.caches)
    @test (@inferred caches[Float64]) === caches.cache
    @test cache(caches) === caches.cache
    @test isempty(caches.caches)
    # every other type's cache is built at its first lookup, keyed by the type alone
    c32 = @inferred caches[Float32]
    @test c32 isa TestCache{Float32}
    @test caches[Float32] === c32
    @test caches.caches == Dict{DataType, Cache}(Float32 => c32)
    # `updateall!` reaches the field and every entry of the `Dict`
    GeometricIntegratorsBase.updateall!(caches, ([3.0, 5.0],))
    @test caches.cache.q == [3.0, 5.0]
    @test c32.q == Float32[3.0, 5.0]

    int = GeometricIntegrator(prob, ImplicitMidpoint())
    cd = GeometricIntegratorsBase.caches(int)
    @test isempty(cd.caches)
    c = @inferred cache(int, Float64)
    @test isconcretetype(typeof(c))
    @test c === cache(int) === cd.cache
    # the type is a constant of the call, as in a residual
    @test allocations(i -> cache(i, Float64), (int,)) == 0
    @test allocations(cache, (int,)) == 0
    # the control: the barrier sees an allocation
    @test allocations(collect, (1:4,)) > 0
    @test isempty(cd.caches)
    # the first run adds the cache of the dual type of the default Jacobian, a second run none
    integrate(int)
    D = only(keys(cd.caches))
    @test nameof(D) === :Dual
    @test D.parameters[2] === Float64
    @test cd.caches[D] isa GeometricIntegratorsBase.Cache{D}
    integrate(int)
    @test keys(cd.caches) == Set([D])
end
