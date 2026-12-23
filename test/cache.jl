using GeometricBase
using GeometricEquations
using GeometricIntegratorsBase
using Test

import GeometricIntegratorsBase: IntegratorCache, CacheType

include("helpers/allocations.jl")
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

@testset "min_allocated" begin
    sink = Ref(Int[])
    function alloc_on!(calls::Base.RefValue{Int}, sink::Base.RefValue{Vector{Int}},
            lo::Int, hi::Int)
        c = (calls[] += 1)
        if lo <= c <= hi
            sink[] = Vector{Int}(undef, 16)
        end
        return nothing
    end
    function kw_alloc(sink::Base.RefValue{Vector{Int}}, len::Int; alloc::Bool)
        if alloc
            sink[] = Vector{Int}(undef, len)
        end
        return nothing
    end

    # warm-up exclusion: allocation on call 1 only is excluded from the measured minimum
    calls = Ref(0)
    @test min_allocated(1, alloc_on!, calls, sink, 1, 1) == 0
    @test calls[] == 2

    # spike rejection with default n = 5: spikes on measured calls 1..4 are rejected by call 5,
    # and spikes on measured calls 2..5 (including the last call) are rejected by call 1
    calls = Ref(0)
    @test min_allocated(alloc_on!, calls, sink, 2, 5) == 0
    @test calls[] == 6
    calls = Ref(0)
    @test min_allocated(alloc_on!, calls, sink, 3, 6) == 0
    @test calls[] == 6

    # explicit n controls the number of measured calls
    calls = Ref(0)
    @test min_allocated(3, alloc_on!, calls, sink, 2, 3) == 0
    @test calls[] == 4
    calls = Ref(0)
    @test min_allocated(2, alloc_on!, calls, sink, 2, 3) > 0
    @test calls[] == 3

    # non-positive n is rejected before calling f
    for bad_n in (0, -1)
        calls = Ref(0)
        @test_throws r"^ArgumentError: min_allocated requires n >= 1" min_allocated(
            bad_n, alloc_on!, calls, sink, 1, 1)
        @test calls[] == 0
    end

    # keyword forwarding reaches both warm-up and measured calls
    @test min_allocated(kw_alloc, sink, 16; alloc = false) == 0
    @test min_allocated(kw_alloc, sink, 16; alloc = true) > 0
    @test min_allocated(2, kw_alloc, sink, 16; alloc = false) == 0
    @test min_allocated(2, kw_alloc, sink, 16; alloc = true) > 0

    # positive control: an allocating call reports positive bytes
    @test min_allocated(collect, 1:4) > 0
end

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
    @test min_allocated(i -> cache(i, Float64), int) == 0
    @test min_allocated(cache, int) == 0
    # the control: the barrier sees an allocation
    @test min_allocated(collect, 1:4) > 0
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
