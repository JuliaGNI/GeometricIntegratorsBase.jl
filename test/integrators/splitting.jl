using GeometricIntegratorsBase
using GeometricEquations
using GeometricSolutions
using Test

import ForwardDiff
import GeometricBase

using GeometricIntegratorsBase: compress_stages, merge_status, memberintegrator, subints,
                                weighttype

include("../helpers/harmonic_oscillator.jl")
using .HarmonicOscillator
include("../helpers/splitting.jl")

const RC = GeometricSolutions.ReturnCode
const TYPES = (Float32, Float64, BigFloat)
const ELEMENTARY = (LieA(), LieB(), Strang(), Marchuk())

# a splitting method without a method of `coefficients`
struct NoCoefficients <: AbstractSplittingMethod end

# the Lie splitting of two pieces with three equal substeps of the first piece
struct Thirds <: AbstractSplittingMethod end
function GeometricBase.coefficients(::Thirds, ::Int, ::Type{T} = Float64) where {T}
    ([1, 1, 1, 2], [fill(one(T) / 3, 3); one(T)])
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

@testset "Names, ownership and types" begin
    exported = (:AbstractSplittingMethod, :AbstractCompositionMethod, :Splitting,
        :SplittingCache, :Composition, :CompositionIntegrator, :ExactSolution,
        :LieA, :LieB, :Strang, :Marchuk)
    for name in exported
        @test Base.isexported(GIB, name)
        @test parentmodule(getglobal(GIB, name)) === GIB
    end
    for name in (:compress_stages, :merge_status, :weighttype)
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

# a dual number with the value type `V` and `N` partial derivatives
const Dual{V, N} = ForwardDiff.Dual{:tag, V, N}

@testset "Type of the weights" begin
    for (T, W) in (
        (Float32, Float32), (Float64, Float64), (BigFloat, BigFloat), (Int, Float64),
        (Rational{Int}, Float64), (Dual{Float32, 2}, Float32), (Dual{Float64, 1}, Float64),
        (Dual{Dual{BigFloat, 1}, 3}, BigFloat), (ComplexF64, ComplexF64))
        @test weighttype(T) === W
    end

    # the weights for data of dual numbers, with times in `Float64`
    data(x) = sodeproblem([x, zero(x)])
    for T in TYPES, x in (Dual{T, 2}(one(T)), Dual{Dual{T, 1}, 3}(one(T)))

        @test GeometricBase.coefficients(data(x), Strang()) isa
              Tuple{Vector{Int}, Vector{T}}
        @test initmethod(Strang(), data(x)) isa Splitting{T}
    end

    # no weight is a dual or a complex number
    for m in ELEMENTARY
        for T in (Dual{Float64, 1}, weighttype(ComplexF64))
            @test_throws r"^ArgumentError: the type of the weights" GeometricBase.coefficients(
                m, 2, T)
        end
    end
end

# a splitting of two pieces with three weights, one of them negative and none a binary fraction
# but 1
struct Backward <: AbstractSplittingMethod end
function GeometricBase.coefficients(::Backward, ::Int, ::Type{T} = Float64) where {T}
    ([1, 2, 1], [T(4) / 3, one(T), -one(T) / 3])
end

# the final state of the oscillator from `(x, 0)`, with times and parameters in `T`
function final_state(x, m, ::Type{T}) where {T}
    prob = sodeproblem([x, zero(x)]; timespan = (zero(T), one(T)), timestep = T(1) / 10,
        parameters = (m = one(T), k = one(T) / 2, ω = sqrt(one(T) / 2)))
    return collect(integrate(prob, m).q[end])
end

@testset "Derivatives by the initial state in $(T)" for T in (Float32, Float64)
    # the flow is linear, so its derivative is the run from the unit vector
    for m in (LieA(), LieB(), Strang(), Backward(), Composition(Strang()),
        Composition(ExplicitEuler(), Strang()))
        derivative = ForwardDiff.derivative(x -> final_state(x, m, T), T(1) / 2)
        @test eltype(derivative) === T
        @test derivative ≈ final_state(one(T), m, T) rtol=0 atol=64*eps(T)
    end
end

@testset "Second derivative by the initial state" begin
    square(x) = final_state(x, Strang(), Float64)[1]^2
    second = ForwardDiff.derivative(y -> ForwardDiff.derivative(square, y), 0.5)
    @test second isa Float64
    @test second ≈ 2 * square(1.0) rtol=0 atol=256*eps(Float64)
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
