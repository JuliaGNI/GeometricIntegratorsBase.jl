# Compositions of the steps of one method on problems with one vector field, and the allocations of
# a step of every splitting and composition. The other tests of an `SODEProblem` are in
# `splitting.jl`.

using GeometricIntegratorsBase
using GeometricEquations
using GeometricSolutions
using Test

import ForwardDiff
import GeometricBase

using GeometricIntegratorsBase: memberintegrator, subints

include("../helpers/allocations.jl")
include("../helpers/harmonic_oscillator.jl")
using .HarmonicOscillator
include("../helpers/splitting.jl")

const RC = GeometricSolutions.ReturnCode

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

@testset "Derivatives by the initial state in $(T)" for T in (Float32, Float64)
    function final_state(x)
        prob = odeproblem([x, zero(x)]; timespan = (zero(T), one(T)), timestep = T(1) / 10,
            parameters = (k = one(T) / 2,))
        final(integrate(prob, Composition(ExplicitEuler(), Strang())))
    end
    # the flow is linear, so its derivative is the run from the unit vector
    derivative = ForwardDiff.derivative(final_state, T(1) / 2)
    @test eltype(derivative) === T
    @test derivative ≈ final_state(one(T)) rtol=0 atol=64*eps(T)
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

# a method for a `DELEProblem`, which takes no step in these tests
struct TwoStep <: GIB.DELEMethod end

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

    # every composition on a `DELEProblem`, also a nested one and one of `ExactSolution`
    dele = deleproblem_midpoint()
    two_step = Composition(TwoStep(), Triple())
    for comp in (two_step, Composition(two_step, HALVES), Composition(Strang()))
        @test_throws r"^ArgumentError: Composition does not support problems of type DELE" GeometricIntegrator(
            dele, comp)
    end
    # the type of the problem is refused before the type of its times
    @test_throws r"^ArgumentError: Composition does not support problems of type DELE" GeometricIntegrator(
        deleproblem_midpoint(; timespan = (0, 4), timestep = 1), two_step)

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

# the integrators of `int` that are no composition, over all levels of nesting
leaves(int) = [int]
leaves(int::CompositionIntegrator) = reduce(vcat, map(leaves, subints(int)))

@testset "Keywords of a nested composition" begin
    prob = odeproblem()
    solver, guess = GS.Newton(reuse = 2), MidpointExtrapolation(3)
    two = Composition(Composition(ImplicitMidpoint(), Triple()), HALVES)
    three = Composition(two, HALVES)
    for (comp, n) in ((two, 6), (three, 12)), s in (solver, missing), g in (guess, missing)
        ints = leaves(GeometricIntegrator(prob, comp; solvers = (s,), initialguesses = (g,)))
        @test length(ints) == n
        @test all(int -> GIB.method(int) === ImplicitMidpoint(), ints)
        @test all(int -> GIB.solver(int).method.reuse == coalesce(s, GS.Newton()).reuse, ints)
        @test all(int -> GIB.initialguess(int) == coalesce(g, HermiteExtrapolation()), ints)
    end
    @test solver.reuse != GS.Newton().reuse
    @test guess != HermiteExtrapolation()

    # the method that is no composition refuses an entry that it does not take
    for comp in (two, three)
        @test_throws r"^ArgumentError: ImplicitMidpoint solves a nonlinear system" GeometricIntegrator(
            prob, comp; solvers = (nothing,))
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
