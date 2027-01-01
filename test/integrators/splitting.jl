using GeometricIntegratorsBase
using GeometricEquations
using GeometricSolutions
using Test

import GeometricBase
import GeometricSolvers

using GeometricIntegratorsBase: compress_stages, merge_status, memberintegrator, subints

include("../helpers/allocations.jl")
include("../helpers/harmonic_oscillator.jl")
using .HarmonicOscillator

const GIB = GeometricIntegratorsBase
const GS = GeometricSolvers
const RC = GeometricSolutions.ReturnCode
const TYPES = (Float32, Float64, BigFloat)
const ELEMENTARY = (LieA(), LieB(), Strang(), Marchuk())

# a splitting method without a method of `coefficients`
struct NoCoefficients <: AbstractSplittingMethod end

# a splitting method that returns the stages it holds, for every number of pieces
struct FixedStages <: AbstractSplittingMethod
    f::Vector{Int}
    c::Vector{Float64}
end
function GeometricBase.coefficients(m::FixedStages, ::Int, ::Type{T} = Float64) where {T}
    (m.f, T.(m.c))
end

# the Lie splitting of two pieces with three equal substeps of the first piece
struct Thirds <: AbstractSplittingMethod end
function GeometricBase.coefficients(::Thirds, ::Int, ::Type{T} = Float64) where {T}
    ([1, 1, 1, 2], [fill(one(T) / 3, 3); one(T)])
end

# the oscillator with its data, its time and its parameters in `T`
function oscillator(::Type{T}; timestep = T(1) / 10) where {T}
    sodeproblem(T.(HarmonicOscillator.x₀); timespan = (zero(T), one(T)), timestep,
        parameters = (m = one(T), k = one(T) / 2, ω = sqrt(one(T) / 2)))
end

# the exact solution of `prob`, from the ODE with the same data
function reference(prob)
    exact_solution(odeproblem(
        collect(initial_conditions(prob).q); parameters = parameters(prob),
        timespan = timespan(prob), timestep = timestep(prob)))
end

error_of(prob, method) = relative_maximum_error(integrate(prob, method), reference(prob)).q

# the warnings of `f()`
function warnings_of(f)
    logs, _ = Test.collect_test_logs(f; min_level = Base.CoreLogging.Warn)
    return logs
end

quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())

# A status of the code `code` with `iterations` iterations; the other fields are set so that the
# kept status of a merge shows in its `stepnorm`.
function status(code, iterations, ::Type{R} = Float64; f_calls = 1, fnorm = 0,
        step_failures = 0, jvp_calls = 0) where {R}
    GS.SolverStatus{R}(code, Int16(f_calls), Int32(iterations), R(fnorm), R(iterations),
        Int32(step_failures), false, false, Int16(jvp_calls), Int32(-1), R(NaN), R(NaN),
        R(NaN), false, false)
end

@testset "Names, ownership and types" begin
    exported = (:AbstractSplittingMethod, :AbstractCompositionMethod, :Splitting,
        :SplittingCache, :Composition, :CompositionIntegrator, :ExactSolution,
        :LieA, :LieB, :Strang, :Marchuk)
    for name in exported
        @test Base.isexported(GIB, name)
        @test parentmodule(getglobal(GIB, name)) === GIB
    end
    for name in (:compress_stages, :merge_status)
        @test Base.ispublic(GIB, name)
        @test !Base.isexported(GIB, name)
        @test Docs.hasdoc(GIB, name)
    end
    @test GIB.coefficients === GeometricBase.coefficients
    @test GIB.order === GeometricBase.order

    @test AbstractSplittingMethod <: GIB.SODEMethod
    @test Composition <: AbstractCompositionMethod <: GIB.SODEMethod
    @test Splitting <: GIB.SODEMethod
    @test CompositionIntegrator <: AbstractGeometricIntegrator
    @test ExactSolution <: GeometricMethod
end

@testset "Coefficients of $(nameof(typeof(m)))" for m in ELEMENTARY
    for r in (1, 2, 5), T in TYPES

        f, c = GeometricBase.coefficients(m, r, T)
        @test f isa Vector{Int}
        @test c isa Vector{T}
        @test length(f) == length(c)
        @test all(!iszero, c)
        @test all(i -> isapprox(sum(c[f .== i]), one(T); rtol = 8 * eps(T)), 1:r)
    end
    @test last(GeometricBase.coefficients(m, 2)) isa Vector{Float64}
end

@testset "Stages and traits of the elementary splittings" begin
    for r in (1, 2, 5)
        @test GeometricBase.coefficients(LieA(), r) == (collect(1:r), ones(r))
        @test GeometricBase.coefficients(LieB(), r) == (collect(r:-1:1), ones(r))
        for m in (Strang(), Marchuk())
            @test GeometricBase.coefficients(m, r) == ([1:r; r:-1:1], fill(0.5, 2r))
        end
    end

    for (m, order, symmetric) in (
        (LieA(), 1, false), (LieB(), 1, false), (Strang(), 2, true), (Marchuk(), 2, true))
        @test GeometricBase.order(m) == GeometricBase.order(typeof(m)) == order
        @test GeometricBase.issymmetric(m) === symmetric
        @test GeometricBase.issymmetric(typeof(m)) === symmetric
        @test GeometricBase.isexplicit(m) === GeometricBase.isexplicit(typeof(m)) === true
        @test GeometricBase.isimplicit(m) === GeometricBase.isimplicit(typeof(m)) === false
        @test GeometricBase.issymplectic(m) === missing
    end

    for m in (ELEMENTARY..., Splitting([1, 2], [0.5, 0.5]), Composition(Strang()),
        ExactSolution())
        @test GeometricBase.interface_violations(m) == []
        @test default_extrapolation(m) isa NoExtrapolation
        @test GIB.needs_vectorfields(m) === false
    end

    # a composition needs the vector fields where one of its methods does
    for (methods, needed) in (((ExactSolution(), ExactSolution()), false),
        ((ExactSolution(), ImplicitMidpoint()), true),
        ((ImplicitMidpoint(), ExactSolution()), true),
        (ImplicitMidpoint(), true), (Composition(Strang()), false),
        (Composition(ImplicitMidpoint(), Strang()), true))
        m = Composition(methods, Strang())
        @test GIB.needs_vectorfields(m) === needed
        @test GeometricBase.interface_violations(m) == []
    end
    for m in (Splitting([1, 2], [0.5, 0.5]), ExactSolution())
        @test GeometricBase.isexplicit(m) === true
        @test GeometricBase.isimplicit(m) === false
    end
end

@testset "Coefficients of a problem" begin
    for T in TYPES
        f, c = GeometricBase.coefficients(oscillator(T), Strang())
        @test f == [1, 2, 2, 1]
        @test c isa Vector{T}
    end
end

@testset "Refused arguments of coefficients" begin
    for m in ELEMENTARY
        for r in (0, -2)
            @test_throws r"^ArgumentError: the number of pieces must be at least 1" GeometricBase.coefficients(
                m, r)
        end
        @test_throws r"^ArgumentError: the number of pieces must be an integer" GeometricBase.coefficients(
            m, true)
        for T in (Any, Real, AbstractFloat, Int, Bool)
            @test_throws r"^ArgumentError: the type of the weights" GeometricBase.coefficients(
                m, 2, T)
        end
    end
    @test_throws r"^ArgumentError: NoCoefficients defines no coefficients" GeometricBase.coefficients(
        NoCoefficients(), 2)
    @test_throws r"^ArgumentError: NoCoefficients defines no coefficients" integrate(
        sodeproblem(), NoCoefficients())
end

@testset "compress_stages" begin
    for T in TYPES
        f, c = compress_stages(GeometricBase.coefficients(Strang(), 5, T)...)
        @test f == [1, 2, 3, 4, 5, 4, 3, 2, 1]
        @test c isa Vector{T}
        @test c == T[0.5, 0.5, 0.5, 0.5, 1, 0.5, 0.5, 0.5, 0.5]
    end

    # a zero weight is dropped, and its neighbours are merged where they are of one piece
    @test compress_stages([1, 2, 3], [0.5, 0.0, 0.5]) == ([1, 3], [0.5, 0.5])
    @test compress_stages([1, 2, 1], [0.5, 0.0, 0.5]) == ([1], [1.0])

    # weights that cancel are dropped, and so are the stages that then meet and cancel
    @test compress_stages([1, 1], [0.5, -0.5]) == ([], [])
    @test compress_stages([1, 2, 2, 1], [0.5, 0.25, -0.25, 0.5]) == ([1], [1.0])
    @test compress_stages([1, 2, 2, 1, 3], [0.5, 0.25, -0.25, -0.5, 1.0]) == ([3], [1.0])

    @test compress_stages(Int[], Float32[]) == ([], [])
    @test eltype(last(compress_stages(Int[], Float32[]))) === Float32
    @test compress_stages([2], [0.25]) == ([2], [0.25])

    # the arguments are not changed
    f, c = [1, 1], [0.5, 0.5]
    compress_stages(f, c)
    @test (f, c) == ([1, 1], [0.5, 0.5])

    @test_throws r"^ArgumentError: the stages have 2 indices and 1 weights" compress_stages(
        [1, 2], [1.0])
    @test_throws r"^ArgumentError: the piece indices" compress_stages([0, 1], [1.0, 1.0])
end

@testset "Splitting" begin
    prob = sodeproblem()
    m = initmethod(Strang(), prob)
    @test m isa Splitting{Float64}
    @test GeometricBase.coefficients(m) == (f = [1, 2, 1], c = [0.5, 1.0, 0.5])
    @test GeometricBase.coefficients(Splitting(prob, Strang())) ==
          GeometricBase.coefficients(m)

    @test_throws r"^ArgumentError: a splitting needs at least one stage" Splitting(
        Int[], Float64[])
    @test_throws r"^ArgumentError: the stages have 2 indices" Splitting([1, 2], [1.0])
    @test_throws r"^ArgumentError: the piece indices" Splitting([0, 1], [0.5, 0.5])
    for x in (NaN, Inf, -Inf)
        @test_throws r"^ArgumentError: the weights must be finite" Splitting([1, 2], [
            0.5, x])
    end
    # a weight that is finite in its own type and not in that of the splitting
    @test_throws r"^ArgumentError: the weights must be finite" Splitting{Float32}([1], [1e300])
    for c in (Real[0.5, 1], [0.5 + 0im, 0.5 + 0im])
        @test_throws r"^ArgumentError: the weights of a splitting must have" Splitting(
            [
                1, 2], c)
    end

    # the method holds copies of its arguments, so a later write does not undo the checks
    f, c = [1, 2], [0.5, 0.5]
    m = Splitting(f, c)
    f[1], c[1] = 0, NaN
    @test GeometricBase.coefficients(m) == (f = [1, 2], c = [0.5, 0.5])

    # a stage of zero weight does nothing
    sol = integrate(prob, Splitting([1, 2, 2], [1.0, 0.0, 1.0]))
    @test sol.q[end] == integrate(prob, LieA()).q[end]

    # each stage solves its piece for the time `c * h`
    spans = Tuple{Int, Float64, Float64}[]
    flow(i) = (q₁, t₁, q₀, t₀, params) -> (push!(spans, (i, t₀, t₁)); q₁ .= q₀; nothing)
    zerofield(v, t, q, params) = nothing
    spy = SODEProblem((zerofield, zerofield), (flow(1), flow(2)), (0.0, 0.5), 0.5, [1.0])
    for m in (Strang(), Composition(Strang()))
        empty!(spans)
        integrate(spy, m)
        @test spans == [(1, 0.0, 0.25), (2, 0.0, 0.5), (1, 0.0, 0.25)]
    end

    # and a stage of zero weight calls no flow
    empty!(spans)
    integrate(spy, Splitting([1, 2, 2], [1.0, 0.0, 0.5]))
    @test spans == [(1, 0.0, 0.5), (2, 0.0, 0.25)]
end

# an array type of its own, which `similar` keeps
struct Tagged{T, N} <: AbstractArray{T, N}
    data::Array{T, N}
end
Base.size(a::Tagged) = size(a.data)
Base.getindex(a::Tagged, i::Int...) = a.data[i...]
Base.setindex!(a::Tagged, x, i::Int...) = (a.data[i...] = x; a)
Base.similar(::Tagged, ::Type{T}, dims::Dims) where {T} = Tagged(Array{T}(undef, dims))

@testset "Caches in an element type other than that of the problem" begin
    zerofield(v, t, q, params) = (v .= 0; nothing)
    zeroflow(q₁, t₁, q₀, t₀, params) = (q₁ .= q₀; nothing)
    for DT in (Float32, Float64), AT in (Array, Tagged), dims in ((3,), (2, 3))
        q = AT(ones(DT, dims))
        prob = SODEProblem((zerofield, zerofield), (zeroflow, zeroflow), (0.0, 1.0), 0.1, q)
        for (p, m) in ((prob, Splitting([1, 2], [1.0, 1.0])),
                (SubstepProblem(prob, 1.0, 1), ExactSolution())),
            ST in TYPES

            c = GIB.Cache{ST}(p, m)
            @test c isa GIB.CacheType(ST, p, m)
            @test c.q isa AT{ST}
            @test c.q == zeros(ST, dims)
            # the lookup of an integrator by the element type
            @test GIB.CacheDict(p, m)[ST] isa SplittingCache{ST}
        end
        # the cache is storage of its own
        @test prob.ics.q == ones(DT, dims)
    end
end

@testset "Stages of a piece that the problem does not have" begin
    prob = sodeproblem()
    refusal = r"^ArgumentError: the stages of the splitting use piece 3 of a problem with 2 pieces"
    @test_throws refusal GeometricIntegrator(prob, Splitting([1, 3], [1.0, 1.0]))
    @test_throws refusal GeometricIntegrator(prob, FixedStages([1, 3], [1.0, 1.0]))
    @test_throws refusal GeometricIntegrator(
        prob, Composition(ExplicitEuler(), FixedStages([1, 3], [1.0, 1.0])))

    # a splitting with no stage of nonzero weight
    @test_throws r"^ArgumentError: a splitting needs at least one stage" GeometricIntegrator(
        prob, FixedStages([1, 2], [0.0, 0.0]))
    @test_throws r"^ArgumentError: a splitting needs at least one stage" GeometricIntegrator(
        prob, Composition(ExplicitEuler(), FixedStages([1, 2], [0.0, 0.0])))
end

@testset "Malformed stages of a splitting method" begin
    prob = sodeproblem()
    for (refusal, f, c) in (
            (r"^ArgumentError: the stages have 3 indices and 2 weights",
            [1, 2, 1], [1.0, 1.0]),
            (r"^ArgumentError: the stages have 2 indices and 3 weights",
            [1, 2], [1.0, 1.0, 1.0]),
            (r"^ArgumentError: the piece indices", [0, 2], [1.0, 1.0]),
            (r"^ArgumentError: the weights must be finite", [1, 2], [NaN, 1.0]),
            (r"^ArgumentError: the weights must be finite", [1, 2], [1.0, Inf])),
        m in (FixedStages(f, c), Composition(FixedStages(f, c)),
            Composition(ExplicitEuler(), FixedStages(f, c)))

        @test_throws refusal GeometricIntegrator(prob, m)
    end
end

@testset "Problems without exact solutions" begin
    prob = SODEProblem(
        (HarmonicOscillator.oscillator_sode_v_1, HarmonicOscillator.oscillator_sode_v_2),
        (0.0, 1.0), 0.1, [0.5, 0.0]; v̄ = HarmonicOscillator.oscillator_ode_v,
        parameters = HarmonicOscillator.default_parameters)
    @test_throws r"^ArgumentError: Strang needs the exact solution" GeometricIntegrator(
        prob, Strang())
    @test_throws r"^ArgumentError: Splitting needs the exact solution" GeometricIntegrator(
        prob, Splitting([1, 2], [1.0, 1.0]))
    @test_throws r"^ArgumentError: ExactSolution needs the exact solution" GeometricIntegrator(
        prob, Composition(Strang()))
    @test_throws r"^ArgumentError: ExactSolution needs the exact solution" GeometricIntegrator(
        prob, Composition((ExplicitEuler(), ExactSolution()), LieA()))

    # a composition of methods that use the vector fields needs none
    sol = integrate(prob, Composition(ExplicitEuler(), LieA()))
    @test sol.retcode === RC.Success
end

@testset "Refused problems" begin
    for (m, name) in ((LieA(), "LieA"), (Splitting([1, 2], [1.0, 1.0]), "Splitting"),
        (Composition(Strang()), "Composition"), (ExactSolution(), "ExactSolution"))
        @test_throws Regex("^ArgumentError: $(name) does not support problems of type ODE") integrate(
            odeproblem(), m)
    end
    @test_throws r"^ArgumentError: ExactSolution does not support problems of type SODE" integrate(
        sodeproblem(), ExactSolution())
end

@testset "Accuracy in $(T)" for T in TYPES
    prob = oscillator(T)
    for m in (ELEMENTARY..., Composition(Strang()),
        Composition((ImplicitMidpoint(), ImplicitMidpoint()), Strang()),
        Composition((ExplicitEuler(), ExplicitEuler()), LieA()))
        sol = integrate(prob, m)
        @test sol.retcode === RC.Success
        @test eltype(sol.q[end]) === T
    end

    for m in (LieA(), LieB(), Strang())
        @test relative_maximum_error(
            integrate(prob, Composition(m)), integrate(prob, m)).q ≤ 16 * eps(T)
    end

    @test error_of(prob, LieA()) < 4e-2
    @test error_of(prob, LieB()) < 4e-2
    @test error_of(prob, Strang()) < 8e-4
end

@testset "BigFloat weights" begin
    # a weight that is not a binary fraction keeps the precision of its type
    prob = oscillator(BigFloat)
    third = Splitting([1, 1, 1, 2], [fill(one(BigFloat) / 3, 3); one(BigFloat)])
    @test relative_maximum_error(integrate(prob, third), integrate(prob, LieA())).q < 1e-70

    # and so does the weight of a substep of an approximate method: each piece of the oscillator
    # is linear and nilpotent, so three explicit Euler substeps are its exact flow
    thirds = Composition(ExplicitEuler(), Thirds())
    @test relative_maximum_error(integrate(prob, thirds), integrate(prob, LieA())).q < 1e-70
end

@testset "Convergence in $(T)" for T in TYPES
    implicit = Composition((ImplicitMidpoint(), ImplicitMidpoint()), Strang())
    explicit = Composition((ExplicitEuler(), ExplicitEuler()), LieA())
    for (m, order) in ((LieA(), 1), (LieB(), 1), (Strang(), 2), (Marchuk(), 2),
        (Composition(Strang()), 2), (implicit, 2), (explicit, 1))
        errors = [error_of(oscillator(T; timestep = one(T) / n), m) for n in (10, 20, 40)]
        ratios = errors[1:2] ./ errors[2:3]
        @test all(r -> isapprox(r, 2^order; atol = 0.1), ratios)
    end
end

@testset "Time types other than the data type" begin
    # an integer time step has stages at fractions of it
    integer(m) = integrate(
        sodeproblem([0.5, 0.0]; timespan = (0, 4), timestep = 1), m).q[end]
    floating = integrate(sodeproblem([0.5, 0.0]; timespan = (0.0, 4.0), timestep = 1.0), Strang())
    @test integer(Strang()) ≈ floating.q[end] rtol=8 * eps()
    @test integer(Composition(Strang())) ≈ floating.q[end] rtol=8 * eps()

    # a weight is not converted to a rational time type: the product of the time step 1//10 and the
    # fraction of the float 0.001 overflows
    rational = sodeproblem(; timespan = (0 // 1, 1 // 1), timestep = 1 // 10)
    parts = FixedStages([1, 1, 2], [0.001, 0.999, 1.0])
    @test integrate(rational, Composition(ExplicitEuler(), parts)).q[end] ≈
          integrate(rational, LieA()).q[end] rtol=1e-14

    # an implicit substep takes the time type of the problem, narrower or wider than its data
    for (DT, TT) in ((Float64, Float32), (Float32, Float64)),
        m in (Strang(), Composition(ImplicitMidpoint(), Thirds()))

        mixed = sodeproblem(
            DT.(HarmonicOscillator.x₀); timespan = TT.((0, 1)), timestep = TT(0.1))
        sol = integrate(mixed, m)
        @test sol.retcode === RC.Success
        @test eltype(sol.q[end]) === DT
        @test sol.q[end] ≈ integrate(sodeproblem(), m).q[end] rtol=100 * eps(Float32)
    end
end

@testset "Time-dependent pieces" begin
    # q̇ = 2t with q(1) = 1, and a second piece that does nothing
    times = Float64[]
    ramp(v, t, q, params) = (push!(times, t); v .= 2t; nothing)
    rampflow(q₁, t₁, q₀, t₀, params) = (q₁ .= q₀ .+ t₁^2 .- t₀^2; nothing)
    rest(v, t, q, params) = (v .= 0; nothing)
    restflow(q₁, t₁, q₀, t₀, params) = (q₁ .= q₀; nothing)
    ramped(Δt) = SODEProblem((ramp, rest), (rampflow, restflow), (0.0, 1.0), Δt, [0.0])

    # a substep of the length 1/2 of a method other than the exact solution ends with the step
    integrate(ramped(1.0), Composition(ExplicitEuler(), Strang()))
    @test times == [0.5, 0.5]

    # a step of Strang from t adds 2tΔt + Δt²/2 with exact flows and 2tΔt + 3Δt²/2 with implicit
    # midpoint substeps, not 2tΔt + Δt², so the error is Δt/2 in both cases: the order is 1
    for (m, sign) in ((Strang(), -1), (Composition(Strang()), -1),
            (Composition(ImplicitMidpoint(), Strang()), 1)),
        Δt in (0.1, 0.05)

        @test integrate(ramped(Δt), m).q[end][1] ≈ 1 + sign * Δt / 2
    end

    # Each exact stage starts with the step. So with the ramp as the second piece of Strang, one
    # step from 0 adds two times (Δt/2)² in two stages and Δt² in the one stage that they merge
    # into: merging changes the result, and is applied where every method is exact.
    prob = SODEProblem((rest, ramp), (restflow, rampflow), (0.0, 1.0), 1.0, [0.0])
    for (m, q) in ((Splitting([1, 2, 2, 1], fill(0.5, 4)), 0.5), (Strang(), 1.0),
        (Composition(Strang()), 1.0),
        (Composition((ExplicitEuler(), ExactSolution()), Strang()), 0.5))
        @test integrate(prob, m).q[end] == [q]
    end
end

# the constant vector field `N` and its exact flow, of a type of its own for each `N`
struct Shift{N} <: Function end
(::Shift{N})(v, t, q, params) where {N} = (v .= N; nothing)
(::Shift{N})(q₁, t₁, q₀, t₀, params) where {N} = (q₁ .= q₀ .+ (t₁ - t₀) * N; nothing)

@testset "Allocations of a step in $(T)" for T in (Float32, Float64)
    function shifted(r)
        shifts = ntuple(i -> Shift{i}(), r)
        SODEProblem(shifts, shifts, (zero(T), one(T)), T(0.1), zeros(T, 2);
            v̄ = Shift{sum(1:r)}())
    end
    implicit = Composition(ImplicitMidpoint(), Strang())
    explicit = Composition(ExplicitEuler(), Strang())
    # 20 pieces are 39 substeps with exact flows and 40 with explicit Euler
    for (prob, approximate) in (
            (oscillator(T), implicit), (shifted(5), implicit), (shifted(20), explicit)),
        m in (Strang(), Composition(Strang()), approximate)

        int = GeometricIntegrator(prob, m)
        solstep = GIB.solutionstep(int, GeometricSolution(prob)[0])
        @test min_allocated(integrate_step!, current(solstep), history(solstep),
            parameters(solstep), int) == 0
    end
    @test min_allocated(collect, 1:4) > 0
    # the pieces add up to the shift by the sum of their indices, 15 and 210
    @test integrate(shifted(5), Strang()).q[end] ≈ T[15, 15]
    @test integrate(shifted(20), explicit).q[end] ≈ T[210, 210]
end

@testset "Stages of a composition" begin
    prob = sodeproblem()
    pieces(int) = [GIB.problem(sub).index for sub in subints(int)]
    # the two inner stages of an approximate method are not merged
    int = GeometricIntegrator(
        prob, Composition((ImplicitMidpoint(), ImplicitMidpoint()), Strang()))
    @test int isa CompositionIntegrator
    @test length(subints(int)) == 4
    int = GeometricIntegrator(prob, Composition((ExactSolution(), ImplicitMidpoint()), Strang()))
    @test length(subints(int)) == 4
    # exact flows are merged
    @test length(subints(GeometricIntegrator(prob, Composition(Strang())))) == 3

    # a stage of zero weight is dropped, and its neighbours are merged only for exact flows
    idle = FixedStages([1, 2, 1, 2], [0.5, 0.0, 0.5, 1.0])
    int = GeometricIntegrator(prob, Composition(ImplicitMidpoint(), idle))
    @test pieces(int) == [1, 1, 2]
    @test [timestep(sub) for sub in subints(int)] == [0.05, 0.05, 0.1]
    @test pieces(GeometricIntegrator(prob, Composition(idle))) == [1, 2]

    # one method solves all pieces
    a = integrate(prob, Composition(ImplicitMidpoint(), Strang()))
    b = integrate(prob, Composition((ImplicitMidpoint(), ImplicitMidpoint()), Strang()))
    @test a.q[end] == b.q[end]
end

# a method that stands for the implicit midpoint method and defines no solver and no initial guess
struct Alias <: GIB.ODEMethod end
GIB.initmethod(::Alias, ::SubstepProblem) = ImplicitMidpoint()

@testset "Solvers and initial guesses of a composition" begin
    prob = sodeproblem()
    comp = Composition((ExactSolution(), ImplicitMidpoint()), Strang())
    solver = GS.Newton()
    int = GeometricIntegrator(prob, comp; solvers = (nothing, solver),
        initialguesses = (NoInitialGuess(), MidpointExtrapolation(3)))
    for sub in subints(int)
        exact = GIB.problem(sub).index == 1
        @test (GIB.solver(sub) === nothing) == exact
        @test GIB.initialguess(sub) == (exact ? NoInitialGuess() : MidpointExtrapolation(3))
    end
    @test_throws r"^ArgumentError: ImplicitMidpoint solves a nonlinear system" GeometricIntegrator(
        prob, comp; solvers = (nothing, nothing))

    refusal = r"^ArgumentError: a composition for a problem with 2 pieces needs 2 methods"
    @test_throws refusal GeometricIntegrator(prob, Composition((ExplicitEuler(),), LieA()))
    @test_throws refusal GeometricIntegrator(prob, comp; solvers = (nothing,))
    @test_throws refusal GeometricIntegrator(prob, comp; initialguesses = (NoInitialGuess(),))

    # a method that stands for another one takes the defaults of that one, as outside a composition
    int = GeometricIntegrator(prob, Composition(Alias(), Strang()))
    for sub in subints(int)
        @test GIB.method(sub) === ImplicitMidpoint()
        @test GIB.solver(sub) !== nothing
        @test GIB.initialguess(sub) == HermiteExtrapolation()
    end
    @test integrate(int).q[end] ==
          integrate(prob, Composition(ImplicitMidpoint(), Strang())).q[end]

    # an entry `missing` is the default of the method, and `nothing` is no solver
    int = GeometricIntegrator(prob, comp; solvers = (missing, GS.Newton()),
        initialguesses = (missing, missing))
    @test [GIB.solver(sub) === nothing for sub in subints(int)] ==
          [true, false, false, true]
    @test GIB.initialguess(subints(int)[2]) == HermiteExtrapolation()
    @test_throws r"^ArgumentError: ImplicitMidpoint solves a nonlinear system" GeometricIntegrator(
        prob, Composition(Alias(), Strang()); solvers = (nothing, nothing))
end

@testset "History of a composition" begin
    # the initial guess of an implicit substep reads the history, so the composition fills it as
    # the method of the substep does, and the first step gives no warning
    implicit = Composition((ExactSolution(), ImplicitMidpoint()), Strang())
    @test default_extrapolation(implicit) == default_extrapolation(ImplicitMidpoint())
    @test default_extrapolation(Composition(ImplicitMidpoint(), LieA())) ==
          default_extrapolation(ImplicitMidpoint())
    @test default_extrapolation(Composition((ExactSolution(), ExactSolution()), LieA())) isa
          NoExtrapolation
    @test isempty(warnings_of(() -> integrate(sodeproblem(), implicit)))
end

@testset "merge_status in $(R)" for R in (Float64, Float32)
    fold(statuses...) = foldl(merge_status, statuses; init = nothing)

    s = fold(status(GS.SUCCESS, 1, R), status(GS.SUCCESS, 2, R))
    @test s isa GS.SolverStatus{R}
    @test s.code == GS.SUCCESS && s.iterations === Int32(3) && s.stepnorm == 2

    # the first failure stays, unless a later solve ends the step
    s = fold(status(GS.SUCCESS, 1, R), status(GS.STALLED, 2, R), status(GS.MAXITERS, 1, R))
    @test s.code == GS.STALLED && s.iterations == 4 && s.stepnorm == 2
    s = fold(status(GS.MAXITERS, 1, R), status(GS.NONFINITE, 0, R))
    @test s.code == GS.NONFINITE && s.iterations == 1 && s.stepnorm == 0
    s = fold(status(GS.STALLED, 2, R), status(GS.SINGULAR, 1, R))
    @test s.code == GS.SINGULAR && s.iterations == 3 && s.stepnorm == 1

    @test fold(nothing, status(GS.SUCCESS, 1, R)).iterations == 1
    @test fold(status(GS.MAXITERS, 2, R), nothing) === status(GS.MAXITERS, 2, R)
    @test fold(nothing, nothing) === nothing

    # the counts of both solves add up, saturated at the largest value of their field
    s = merge_status(
        status(GS.MAXITERS, 1, R; f_calls = 3, jvp_calls = 5, step_failures = 2),
        status(GS.SUCCESS, 1, R; f_calls = 4, jvp_calls = 6, step_failures = 3))
    @test s.code == GS.MAXITERS
    @test s.f_calls === Int16(7)
    @test s.jvp_calls === Int16(11)
    @test s.step_failures === Int32(5)
    s = merge_status(
        status(GS.SUCCESS, 1, R; f_calls = typemax(Int16), jvp_calls = typemax(Int16),
            step_failures = typemax(Int32)),
        status(GS.SUCCESS, 1, R; f_calls = 1, jvp_calls = 1, step_failures = 1))
    @test s.f_calls === s.jvp_calls === typemax(Int16)
    @test s.step_failures === typemax(Int32)

    for (a, b) in ((1, NaN), (NaN, 1))
        @test isnan(merge_status(status(GS.SUCCESS, 1, R; fnorm = a),
            status(GS.SUCCESS, 1, R; fnorm = b)).fnorm)
    end
    @test merge_status(status(GS.SUCCESS, 1, R; fnorm = 2),
        status(GS.SUCCESS, 1, R; fnorm = 1)).fnorm == 2
end

@testset "Record of a composition" begin
    prob = sodeproblem()
    record = Vector{GS.SolverStatus{Float64}}(undef, ntime(prob))

    # both substeps of step n are linear and converge in one iteration
    int = GeometricIntegrator(
        prob, Composition((ImplicitMidpoint(), ImplicitMidpoint()), LieA()))
    sol = integrate(int; record)
    @test all(s -> s.code == GS.SUCCESS && s.iterations == 2, record)
    @test sol.stats.nnonliniter == 2 * ntime(prob)

    # one sub-integrator with a solver suffices, and none is refused
    int = GeometricIntegrator(prob, Composition((ExactSolution(), ImplicitMidpoint()), LieA()))
    @test integrate(int; record).retcode === RC.Success
    @test all(s -> s.iterations == 1, record)
    @test_throws r"^ArgumentError: record is refused: the integrator has no solver" integrate(
        GeometricIntegrator(prob, Composition(LieA())); record)
end

# a method whose step returns the status of the code `code`, and which counts the calls of its step
# and of its initial guess
struct FixedStatus <: GIB.ODEMethod
    code::GS.ReturnCode
    calls::Base.RefValue{Int}
    guesses::Base.RefValue{Int}
end
FixedStatus(code) = FixedStatus(code, Ref(0), Ref(0))
function GIB.initial_guess!(sol, history, params, int::GeometricIntegrator{<:FixedStatus})
    GIB.method(int).guesses[] += 1
    return nothing
end
function GIB.integrate_step!(sol, history, params, int::GeometricIntegrator{<:FixedStatus})
    GIB.method(int).calls[] += 1
    return status(GIB.method(int).code, 1)
end

# a method with a solver whose step returns no status
struct Unreported <: GIB.ODEMethod end
GIB.default_solver(::Unreported) = GS.Newton()
function GIB.Cache{ST}(problem::SubstepProblem, ::Unreported; kwargs...) where {ST}
    GIB.Cache{ST}(problem, ImplicitMidpoint(); kwargs...)
end
function GIB.CacheType(ST, problem::SubstepProblem, ::Unreported)
    GIB.CacheType(ST, problem, ImplicitMidpoint())
end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:Unreported})
    nothing
end

@testset "Failed substeps" begin
    prob = sodeproblem()

    # a fatal status ends the step before the next substep, and the run
    for (code, retcode) in ((GS.NONFINITE, RC.Unstable),
        (GS.SINGULAR, RC.InternalLinearSolveFailed))
        first, second = FixedStatus(code), FixedStatus(GS.SUCCESS)
        sol = quiet(() -> integrate(prob, Composition((first, second), LieA())))
        @test sol.retcode === retcode
        @test sol.stats.naccept == 0
        @test sol.stats.nnonliniter == 1
        @test first.calls[] == 1
        @test second.calls[] == 0
    end

    # any other failure is the status of the step, and all substeps run
    first, second = FixedStatus(GS.MAXITERS), FixedStatus(GS.SUCCESS)
    sol = quiet(() -> integrate(prob, Composition((first, second), LieA())))
    @test sol.retcode === RC.MaxIters
    @test sol.stats.nmaxiters == sol.stats.naccept == ntime(prob)
    @test sol.stats.nnonliniter == 2 * ntime(prob)
    @test first.calls[] == second.calls[] == ntime(prob)
    @test first.guesses[] == second.guesses[] == ntime(prob)

    # a substep with a solver cannot leave its status unreported
    @test_throws r"^integrate_step! of Unreported returned a Nothing" integrate(
        prob, Composition(Unreported(), LieA()))
end

# an explicit Euler method whose cache carries a quarter of the last update into the next step,
# so that a run from a stale carry gives other states
struct CarryEuler <: GIB.ODEMethod end
struct CarryCache{DT} <: GIB.ODEIntegratorCache{DT}
    v::Vector{DT}
    carry::Vector{DT}
end
function GIB.Cache{ST}(problem::GIB.ProblemODE, ::CarryEuler; kwargs...) where {ST}
    q = initial_conditions(problem).q
    CarryCache{ST}(zeros(ST, axes(q)), zeros(ST, axes(q)))
end
GIB.CacheType(ST, ::GIB.ProblemODE, ::CarryEuler) = CarryCache{ST}
GIB.reset!(c::CarryCache) = (c.carry .= 0; nothing)
function GIB.integrate_step!(sol, history, params, int::GeometricIntegrator{<:CarryEuler})
    c, h = GIB.cache(int), timestep(int)
    GIB.equations(int).v(c.v, sol.t - h, sol.q, params)
    c.carry .= h .* c.v .+ c.carry
    sol.q .+= c.carry
    c.carry ./= 4
    return nothing
end

@testset "Repeated runs of a composition: $(name)" for (name, prob) in (
    ("SODE", sodeproblem()), ("ODE", odeproblem()))
    int = GeometricIntegrator(prob, Composition(CarryEuler(), Strang()))
    first = integrate(int)
    @test any(sub -> !all(iszero, GIB.cache(sub).carry), subints(int))
    second = integrate(int)
    @test all(n -> first.q[n] == second.q[n], 0:ntime(first))

    reset!(int)
    @test all(sub -> all(iszero, GIB.cache(sub).carry), subints(int))
end

@testset "Ensembles" begin
    pars = [(m = 1.0, k = 0.5, ω = sqrt(0.5)), (m = 1.0, k = 2.0, ω = sqrt(2.0))]
    ics = [[0.5, 0.0], [0.1, 0.7]]
    ensemble = SODEEnsemble(
        (HarmonicOscillator.oscillator_sode_v_1, HarmonicOscillator.oscillator_sode_v_2),
        (HarmonicOscillator.oscillator_sode_q_1, HarmonicOscillator.oscillator_sode_q_2),
        (0.0, 1.0), 0.1, ics; v̄ = HarmonicOscillator.oscillator_ode_v, parameters = pars)
    members = collect(ensemble)

    for m in (Strang(), Composition(Strang()), Composition(CarryEuler(), Strang()),
        Composition((ImplicitMidpoint(), ImplicitMidpoint()), Strang()))
        for threads in (false, true)
            sols = integrate(ensemble, m; threads)
            for i in eachindex(members)
                single = integrate(members[i], m)
                @test all(n -> isapprox(sols[i].q[n], single.q[n]; rtol = 1e-13),
                    0:ntime(single))
            end
            @test !isapprox(sols[1].q[end], sols[2].q[end]; rtol = 1e-2)
        end
    end

    # the view of a member shares the caches of the integrator and carries the member's problem
    int = GeometricIntegrator(members[1], Composition(LieB()))
    view = memberintegrator(int, members[2])
    @test view isa CompositionIntegrator
    @test GIB.problem(view) === members[2]
    for (a, b) in zip(subints(int), subints(view))
        @test GIB.cache(a) === GIB.cache(b)
        @test parent(GIB.problem(b)) === members[2]
        @test timestep(a) == timestep(b)
    end
end

@testset "Vector-field evaluations of a splitting" begin
    calls = Ref(0)
    counted(v, t, q, params) = (
        calls[] += 1; HarmonicOscillator.oscillator_ode_v(v, t, q, params))
    prob = SODEProblem(
        (HarmonicOscillator.oscillator_sode_v_1, HarmonicOscillator.oscillator_sode_v_2),
        (HarmonicOscillator.oscillator_sode_q_1, HarmonicOscillator.oscillator_sode_q_2),
        HarmonicOscillator.timespan, HarmonicOscillator.Δt, HarmonicOscillator.x₀;
        v̄ = counted, parameters = HarmonicOscillator.default_parameters)
    for m in (Strang(), Splitting([1, 2, 1], [0.5, 1.0, 0.5]), Composition(Strang()))
        calls[] = 0
        sol = integrate(prob, m)
        @test calls[] == 0
        ordinary = integrate(sodeproblem(), m)
        @test all(n -> sol.q[n] == ordinary.q[n], 0:ntime(prob))
    end
    integrate(prob, Composition((ExactSolution(), ImplicitMidpoint()), Strang()))
    @test calls[] > 0
end

# The compositions below solve a problem with one vector field.

# the weights that raise a symmetric method of order 2 to order 4, in the type `T`
triple_weights(::Type{T}) where {T} = (a = 1 / (2 - cbrt(T(2))); [a, 1 - 2a, a])
struct Triple <: AbstractSplittingMethod end
function GeometricBase.coefficients(::Triple, ::Int, ::Type{T} = Float64) where {T}
    ([1, 1, 1], triple_weights(T))
end

const HALVES = FixedStages([1, 1], [0.5, 0.5])

# q̇ = p, ṗ = -q + sin(3t) and its solution from t = 0
forced_v(v, t, q, p, params) = (v[1] = p[1]; nothing)
forced_f(f, t, q, p, params) = (f[1] = -q[1] + sin(3t); nothing)
forced_h(t, q, p, params) = (p[1]^2 + q[1]^2) / 2 - q[1] * sin(3t)
forced_x(v, t, x, params) = (v[1] = x[2]; v[2] = -x[1] + sin(3t); nothing)
function forced_solution(t, q₀, p₀)
    b = p₀ + 3 / oftype(t, 8)
    [q₀ * cos(t) + b * sin(t) - sin(3t) / 8, -q₀ * sin(t) + b * cos(t) - 3cos(3t) / 8]
end

# the forced oscillator of one kind, with data in `DT` and times in `TT`
function forced(kind, timespan, timestep, ::Type{DT} = typeof(timestep)) where {DT}
    q, p = DT[1 // 2], DT[1 // 5]
    kind === :ode && return ODEProblem(forced_x, timespan, timestep, [q; p])
    kind === :pode && return PODEProblem(forced_v, forced_f, timespan, timestep, q, p)
    return HODEProblem(forced_v, forced_f, forced_h, timespan, timestep, q, p)
end

# the final state of an integration, with `p` after `q` where there is one
final(sol) = hasproperty(sol, :p) ? [sol.q[end]; sol.p[end]] : collect(sol.q[end])

observed_orders(errors) = log2.(errors[1:(end - 1)] ./ errors[2:end])

@testset "Order 4 on a time-dependent $(kind) in $(T)" for kind in (:ode, :pode, :hode),
    T in (Float32, Float64)

    steps = T === Float32 ? (2, 4, 8) : (8, 16, 32)
    errors = map(steps) do n
        sol = integrate(forced(kind, (zero(T), T(2)), one(T) / n),
            Composition(ImplicitMidpoint(), Triple()))
        @test sol.retcode === RC.Success
        @test eltype(sol.q[end]) === T
        x = forced_solution(2.0, 0.5, Float64(T(1 // 5)))
        maximum(abs, final(sol) .- x)
    end
    @test all(o -> 3.7 ≤ o ≤ 4.3, observed_orders(collect(errors)))
end

# the implicit midpoint method for an equation with the one vector field `v`, whose stage is solved
# by a fixed-point iteration, and so without a solver
struct FixedPointMidpoint <: GIB.ODEMethod end
struct FixedPointCache{DT} <: GIB.ODEIntegratorCache{DT}
    q::Vector{DT}
    v::Vector{DT}
end
function GIB.Cache{ST}(problem::EquationProblem, ::FixedPointMidpoint; kwargs...) where {ST}
    q = initial_conditions(problem).q
    FixedPointCache{ST}(zeros(ST, axes(q)), zeros(ST, axes(q)))
end
GIB.CacheType(ST, ::EquationProblem, ::FixedPointMidpoint) = FixedPointCache{ST}
function GIB.integrate_step!(sol, history, params, int::GeometricIntegrator{<:FixedPointMidpoint})
    c, h = GIB.cache(int), timestep(int)
    c.v .= 0
    for _ in 1:40
        c.q .= sol.q .+ h / 2 .* c.v
        functions(GIB.problem(int)).v(c.v, sol.t - h / 2, c.q, params)
    end
    sol.q .+= h .* c.v
    return nothing
end

const SYMPLECTIC = [0.0 1.0; -1.0 0.0]
const METRIC = [0.1 0.0; 0.0 0.1]
half_square(t, q, params) = (q[1]^2 + q[2]^2) / 2
minus_half_square(t, q, params) = -half_square(t, q, params)
identity_gradient(g, t, q, params) = (g .= q; nothing)
minus_gradient(g, t, q, params) = (g .= .-q; nothing)
function poisson(Δt)
    PoissonODEProblem(
        SYMPLECTIC, half_square, (0.0, 2.0), Δt, [0.5, 0.2]; ∇H = identity_gradient)
end
# the oscillator with a damping of 1/10 from the metric bracket
function metriplectic(Δt)
    MetriplecticODEProblem(
        SYMPLECTIC, METRIC, half_square, minus_half_square, (0.0, 2.0), Δt, [0.5, 0.2];
        ∇H = identity_gradient, ∇S = minus_gradient)
end
# the state of q̇ = J q - γ q at the time 2
rotated(γ) = exp(-2γ) .* [cos(2) sin(2); -sin(2) cos(2)] * [0.5, 0.2]

@testset "Order 4 on an autonomous problem" begin
    function oscillation(build)
        function (Δt)
            prob = build([0.5], [0.2]; timespan = (0.0, 2.0), timestep = Δt)
            (prob, final(exact_solution(prob)))
        end
    end
    for (build, m) in ((oscillation(iodeproblem), ImplicitMidpoint()),
        (oscillation(lodeproblem), ImplicitMidpoint()),
        (Δt -> (poisson(Δt), rotated(0.0)), FixedPointMidpoint()),
        (Δt -> (metriplectic(Δt), rotated(0.1)), FixedPointMidpoint()))
        errors = map((1 / 8, 1 / 16, 1 / 32)) do Δt
            prob, x = build(Δt)
            sol = integrate(prob, Composition(m, Triple()))
            @test sol.retcode === RC.Success
            maximum(abs, final(sol) .- x)
        end
        @test all(o -> 3.7 ≤ o ≤ 4.3, observed_orders(collect(errors)))
    end
end

@testset "A method of order 1 in $(T)" for T in (Float32, Float64)
    h = T(1) / 10
    for t₀ in (T(0), T(1))
        prob = forced(:hode, (t₀, t₀ + h), h)
        sol = integrate(prob, Composition(SymplecticEulerA(), Triple()))
        # each step takes q with p and then p with the new q, at the end of the substep
        t, q, p = t₀, T(1 // 2), T(1 // 5)
        for c in triple_weights(T)
            q += c * h * p
            t += c * h
            p += c * h * (-q + sin(3t))
        end
        @test ntime(sol) == 1
        @test eltype(sol.q[end]) === eltype(sol.p[end]) === T
        @test final(sol) ≈ [q, p] rtol=64 * eps(T)
    end
end

@testset "Weights in BigFloat on one vector field" begin
    λ, h = BigFloat(7) / 10, BigFloat(1) / 10
    prob = ODEProblem((v, t, q, params) -> (v .= λ .* q; nothing), (zero(h), h), h, [one(h)])
    sol = integrate(prob, Composition(ExplicitEuler(), Triple()))
    a = 1 / (2 - cbrt(BigFloat(2)))
    exact = (1 + a * λ * h) * (1 + (1 - 2a) * λ * h) * (1 + a * λ * h)
    @test eltype(sol.q[end]) === BigFloat
    @test sol.q[end][1] ≈ exact rtol=1e-70
end

@testset "Problems that a composition of one method takes" begin
    for (prob, m) in (
            (odeproblem(), ImplicitMidpoint()),
            (podeproblem(), ImplicitMidpoint()),
            (hodeproblem(), ImplicitMidpoint()),
            (iodeproblem(), ImplicitMidpoint()),
            (lodeproblem(), ImplicitMidpoint()),
            (poisson(0.1), FixedPointMidpoint()),
            (metriplectic(0.1), FixedPointMidpoint())),
        (splitting, n) in ((Triple(), 3), (LieA(), 1), (HALVES, 2),
            (FixedStages([1, 1, 1], [0.5, 0.0, 0.5]), 2))

        int = GeometricIntegrator(prob, Composition(m, splitting))
        @test int isa CompositionIntegrator
        @test GIB.problem(int) === prob
        @test GIB.method(int) === Composition(m, splitting)
        @test length(subints(int)) == n
        @test all(sub -> GIB.method(sub) === m, subints(int))
        @test all(sub -> typeof(GIB.problem(sub)) === typeof(prob), subints(int))
    end
end

@testset "Refused compositions on one vector field" begin
    prob = odeproblem()
    refusal = r"^ArgumentError: Composition does not support problems of type ODE"
    for methods in ((ImplicitMidpoint(),), (ImplicitMidpoint(), ImplicitMidpoint()),
        (), ExactSolution())
        @test_throws refusal GeometricIntegrator(prob, Composition(methods, Triple()))
        @test_throws refusal CompositionIntegrator(prob, Triple(), methods)
    end
    @test_throws refusal GeometricIntegrator(prob, Composition(Strang()))
    @test_throws r"^ArgumentError: Composition does not support problems of type HODE" GeometricIntegrator(
        hodeproblem(), Composition(Strang()))

    for (T, t₁, h) in ((Int, 4, 1), (Rational{Int}, 1 // 1, 1 // 10))
        timed = odeproblem([0.5, 0.0]; timespan = (zero(T), t₁), timestep = h)
        @test timetype(timed) === T
        message = try
            GeometricIntegrator(timed, Composition(ImplicitMidpoint(), Triple()))
            ""
        catch e
            sprint(showerror, e)
        end
        @test startswith(message, "ArgumentError: Composition needs times of a floating-point type")
        @test occursin(string(T), message)
    end

    # the refusal of the method itself
    @test_throws r"^ArgumentError: SymplecticEulerA does not support problems of type ODE" integrate(
        prob, Composition(SymplecticEulerA(), Triple()))

    # malformed stages
    for (message, f, c) in (
        (r"^ArgumentError: the stages have 2 indices and 1 weights", [1, 1], [1.0]),
        (r"^ArgumentError: the piece indices", [0], [1.0]),
        (r"^ArgumentError: the stages of the splitting use piece 2", [1, 2], [1.0, 1.0]),
        (r"^ArgumentError: the weights must be finite", [1, 1], [NaN, 1.0]),
        (r"^ArgumentError: the weights must be finite", [1, 1], [1.0, -Inf]),
        (r"^ArgumentError: a splitting needs at least one stage", [1], [0.0]))
        @test_throws message GeometricIntegrator(
            prob, Composition(ExplicitEuler(), FixedStages(f, c)))
    end
end

# A method that records the time and the time step of each of its steps in `log`, adds the time step
# to the state, and returns the statuses of `codes` in turn, or none where `codes` is empty.
struct Recorder{T} <: GIB.ODEMethod
    log::Vector{Tuple{T, T}}
    codes::Vector{GS.ReturnCode}
end
function recorder(::Type{T}, codes...) where {T}
    Recorder{T}(Tuple{T, T}[], collect(GS.ReturnCode, codes))
end
function GIB.integrate_step!(sol, history, params, int::GeometricIntegrator{<:Recorder})
    m = GIB.method(int)
    push!(m.log, (sol.t, timestep(int)))
    sol.q .+= timestep(int)
    return isempty(m.codes) ? nothing :
           status(m.codes[mod1(length(m.log), length(m.codes))], 1)
end

@testset "Times of the substeps with data in $(DT) and times in $(TT)" for DT in (Float32, Float64),
    TT in (Float32, Float64)

    t₀, h = TT(3), TT(1) / 10
    prob = ODEProblem((v, t, q, params) -> (v .= 1; nothing), (t₀, t₀ + 4h), h, DT[0.5, 2])
    for (splitting, n) in ((Triple(), 3), (FixedStages([1, 1, 1], [0.25, 0.0, 0.75]), 2),
        (HALVES, 2))
        m = recorder(TT)
        int = GeometricIntegrator(prob, Composition(m, splitting))
        @test length(subints(int)) == n
        @test all(sub -> typeof(GIB.problem(sub)) === typeof(prob), subints(int))

        c = TT.(last(GeometricBase.coefficients(splitting, 1, DT)))
        filter!(!iszero, c)
        @test [timestep(sub) for sub in subints(int)] ≈ c .* h rtol=8 * eps(TT)
        splitting === Triple() && @test timestep(subints(int)[2]) < 0

        solstep = GIB.solutionstep(int, GeometricSolution(prob)[0])
        for i in 1:4
            empty!(m.log)
            t₁ = t₀ + i * h
            reset!(solstep, t₁)
            @test GIB.integrate!(solstep, int) === nothing
            @test current(solstep).t === t₁
            ends = (t₁ - h) .+ cumsum(c) .* h
            @test length(m.log) == n
            @test all(abs.(first.(m.log) .- ends) .≤ 8 * eps(TT) .* max.(1, abs.(ends)))
            @test last.(m.log) == [timestep(sub) for sub in subints(int)]
        end
        # the substeps add up to the steps
        @test current(solstep).q ≈ DT[0.5, 2] .+ 4h * sum(c) rtol=32 * eps(Float32)
    end
end

@testset "Failed substeps on one vector field" begin
    prob = odeproblem()
    t₁ = HarmonicOscillator.Δt

    # a fatal status ends the step before the next substep, and leaves the time at its end
    for (code, retcode) in ((GS.NONFINITE, RC.Unstable),
            (GS.SINGULAR, RC.InternalLinearSolveFailed)),
        (codes, n) in (((code,), 1), ((GS.SUCCESS, code), 2))

        m = recorder(Float64, codes...)
        run = GIB.init(prob, Composition(m, Triple()))
        sol = quiet(() -> GIB.solve!(run))
        @test sol.retcode === retcode
        @test sol.stats.naccept == 0
        @test sol.stats.nnonliniter == n
        @test length(m.log) == n
        @test current(run.solstep).t === sol.t[1]
        @test current(run.solstep).t ≈ t₁
    end

    # any other failure is the status of the step, and all substeps run
    m = recorder(Float64, GS.SUCCESS, GS.MAXITERS, GS.SUCCESS)
    run = GIB.init(prob, Composition(m, Triple()))
    s = quiet(() -> GIB.step!(run))
    @test s.code == GS.MAXITERS
    @test s.iterations == 3
    @test length(m.log) == 3
    @test current(run.solstep).t === run.solution.t[1]
    sol = quiet(() -> GIB.solve!(run))
    @test sol.retcode === RC.MaxIters
    @test sol.stats.nmaxiters == sol.stats.naccept == ntime(prob)
    @test sol.stats.nnonliniter == 3 * ntime(prob)

    for m in (ExplicitEuler(), ImplicitMidpoint())
        sol = quiet(() -> integrate(odeproblem([NaN, 0.0]), Composition(m, Triple())))
        @test sol.retcode === RC.Unstable
    end
end

@testset "Ensembles of one vector field" begin
    pars = [(m = 1.0, k = 0.5, ω = sqrt(0.5)), (m = 1.0, k = 2.0, ω = sqrt(2.0))]
    odes = ODEEnsemble(HarmonicOscillator.oscillator_ode_v, (0.0, 1.0), 0.1,
        [[0.5, 0.0], [0.1, 0.7]]; parameters = pars)
    hodes = HODEEnsemble(
        HarmonicOscillator.oscillator_pode_v, HarmonicOscillator.oscillator_pode_f,
        HarmonicOscillator.hamiltonian, (0.0, 1.0), 0.1, [[0.5], [0.1]], [[0.0], [0.7]];
        parameters = pars)
    for (ensemble, methods) in ((odes, (ImplicitMidpoint(), CarryEuler())),
            (hodes, (ImplicitMidpoint(), SymplecticEulerA()))),
        m in methods, threads in (false, true)
        comp = Composition(m, Triple())
        members = collect(ensemble)
        sols = integrate(ensemble, comp; threads)
        for (sol, member) in zip(sols, members)
            single = integrate(member, comp)
            @test all(n -> isapprox(sol.q[n], single.q[n]; rtol = 1e-13), 0:ntime(single))
            @test final(sol) ≈ final(single) rtol=1e-13
        end
        @test !isapprox(final(sols[1]), final(sols[2]); rtol = 1e-2)
    end

    # the view of a member shares the caches of the integrator and takes the time step of the member
    int = GeometricIntegrator(odeproblem(), Composition(ExplicitEuler(), Triple()))
    member = odeproblem([0.1, 0.7]; timestep = 0.05)
    view = memberintegrator(int, member)
    @test view isa CompositionIntegrator
    @test GIB.problem(view) === member
    @test length(subints(view)) == 3
    for (a, b) in zip(subints(int), subints(view))
        @test GIB.cache(a) === GIB.cache(b)
        @test initial_conditions(GIB.problem(b)).q == [0.1, 0.7]
        @test timestep(b) ≈ timestep(a) / 2
    end
end

@testset "Nested compositions" begin
    triple = Composition(ImplicitMidpoint(), Triple())
    nested = integrate(forced(:ode, (0.0, 2.0), 0.1), Composition(triple, HALVES))
    single = integrate(forced(:ode, (0.0, 2.0), 0.05), triple)
    @test nested.retcode === single.retcode === RC.Success
    @test all(n -> isapprox(nested.q[n], single.q[2n]; rtol = 1e-10), 1:ntime(nested))
end

@testset "Keywords of a composition on one vector field" begin
    prob = odeproblem()
    comp = Composition(ImplicitMidpoint(), Triple())
    int = GeometricIntegrator(prob, comp; solvers = (GS.Newton(reuse = 2),),
        initialguesses = (MidpointExtrapolation(3),))
    for sub in subints(int)
        @test GIB.solver(sub).method.reuse == 2
        @test GIB.initialguess(sub) == MidpointExtrapolation(3)
    end
    # without a keyword, and with the entry `missing`, each substep takes the defaults of the method
    for kwargs in ((;), (solvers = (missing,), initialguesses = (missing,)))
        int = GeometricIntegrator(prob, comp; kwargs...)
        @test all(sub -> GIB.solver(sub).method.reuse == GS.Newton().reuse, subints(int))
        @test all(sub -> GIB.initialguess(sub) == HermiteExtrapolation(), subints(int))
    end

    refusal = r"^ArgumentError: a composition on a problem of type ODE needs one solver and one initial guess"
    for kwargs in ((solvers = (GS.Newton(), GS.Newton()),), (solvers = (),),
        (initialguesses = (NoInitialGuess(), NoInitialGuess()),))
        @test_throws refusal GeometricIntegrator(prob, comp; kwargs...)
    end
end

@testset "Allocations of a step on one vector field in $(T)" for T in (Float32, Float64)
    ode = odeproblem(T[0.5, 0]; timespan = (zero(T), one(T)), timestep = T(0.1),
        parameters = (k = T(0.5),))
    hode = forced(:hode, (zero(T), one(T)), T(0.1))
    for (prob, m) in (
        (ode, ExplicitEuler()), (ode, ImplicitMidpoint()), (hode, SymplecticEulerA()))
        int = GeometricIntegrator(prob, Composition(m, Triple()))
        solstep = GIB.solutionstep(int, GeometricSolution(prob)[0])
        reset!(solstep, T(0.1))
        @test min_allocated(integrate_step!, current(solstep), history(solstep),
            parameters(solstep), int) == 0
    end
end
