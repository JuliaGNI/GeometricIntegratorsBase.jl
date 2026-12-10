using GeometricIntegratorsBase
using Test

using GeometricIntegratorsBase: ODEMethod
using GeometricIntegratorsBase: equations, method, timestep
using GeometricIntegratorsBase: current, history, parameters, withoutsolver
using GeometricEquations: GeometricProblem, ODEProblem, SubstepProblem
using GeometricEquations: EnsembleProblem, ODE, ODEEnsemble
using GeometricIntegratorsBase: Solution
using GeometricSolutions: ntime

import GeometricEquations

import GeometricIntegratorsBase: integrate_step!
import GeometricSolvers

include("helpers/harmonic_oscillator.jl")
import .HarmonicOscillator
import .HarmonicOscillator: odeproblem

struct ExplicitEulerTest <: ODEMethod end

function integrate_step!(sol, hist, params, int::GeometricIntegrator{
        <:ExplicitEulerTest, <:GeometricProblem})
    # compute vector field
    equations(int).v(sol.q̇, sol.t, sol.q, params)

    # compute update
    sol.q .+= timestep(int) .* sol.q̇

    return (
        solution = sol,
    )
end

sol = integrate(odeproblem(), ExplicitEulerTest())

# The time-stepping loop catches no exception: a step that throws is a bug, and the exception
# reaches the caller. A failed nonlinear solve is reported by its status instead, and the loop
# ends the run on it (the end-to-end test below).

struct FailingTest{ET} <: ODEMethod
    tfail::Float64
    exception::ET
end

function integrate_step!(sol, hist, params, int::GeometricIntegrator{
        <:FailingTest, <:GeometricProblem})
    # `reset!` sets `sol.t` to the time at the end of the step, so with a timestep of 0.1 and
    # `tfail = 0.35` the first step to throw is n = 4
    sol.t ≥ method(int).tfail && throw(method(int).exception)
    sol.q .*= 2
    return nothing
end

failing = odeproblem(timespan = (0.0, 1.0), timestep = 0.1)

@test_throws r"^not a solver failure$" integrate(
    failing, FailingTest(0.35, ErrorException("not a solver failure")))

# A real `Newton()` solve that breaks down. The vector field goes non-finite past a fixed time
# rather than blowing up gradually, so the step at which the solve returns `NONFINITE` is pinned
# down (with a timestep of 0.1 and the stage time of the implicit method at the end of the step,
# that is n = 4) instead of depending on how an overflow rounds.
function breakdown_v(v, t, q, params)
    v .= t ≥ 0.35 ? Inf : q
    nothing
end

breakdown = ODEProblem(breakdown_v, (0.0, 1.0), 0.1, [1.0, 0.0])

sol_breakdown = @test_logs (:warn, r"^Nonlinear solver failed at timestep n=4") integrate(
    breakdown, ImplicitEuler())

# the steps before the breakdown survive. asserting the exact values rather than `isfinite`,
# because the zeros left behind by an early `break` are finite too: implicit Euler on q̇ = q gives
# qₙ₊₁ = qₙ / (1 - h)
@test all(n -> sol_breakdown.q[n] ≈ [1 / (1 - 0.1)^n, 0.0], 0:3)

# the steps from the breakdown on were never computed, so they are still the allocated zeros —
# which is what the warning has to say, since nothing in the solution itself marks the end
@test all(n -> all(iszero, sol_breakdown.q[n]), 4:lastindex(sol_breakdown.q))

# A sub-integrator on a `SubstepProblem` builds, and steps the solution of its parent problem, as
# a splitting or composition integrator runs it. GeometricEquations defines no `initialstate` for
# a `SubstepProblem`, so nothing may build a solution step of the substep problem itself.
# One Lie–Trotter step of the split oscillator, q̇₁ = q₂ then q̇₂ = -k q₁: along each substep
# the vector field is constant, so every method gives the exact substep flow.
@testset "A sub-integrator on a SubstepProblem with $(nameof(typeof(m)))" for m in (
    ExplicitEuler(), ImplicitEuler(), ImplicitMidpoint())
    sode = HarmonicOscillator.sodeproblem([0.5, 0.2])
    subints = [GeometricIntegrator(SubstepProblem(sode, 1.0, i), m) for i in 1:2]
    solstep = GeometricIntegratorsBase.SolutionStep(sode)
    GeometricIntegratorsBase.initialize!(solstep, sode)
    GeometricIntegratorsBase.reset!(solstep, 0.1)
    sol, hist, params = current(solstep), history(solstep), parameters(solstep)
    for subint in subints
        GeometricIntegratorsBase.initial_guess!(sol, hist, params, subint)
        integrate_step!(sol, hist, params, subint)
    end
    q₁ = 0.5 + 0.1 * 0.2
    @test sol.q ≈ [q₁, 0.2 - 0.1 * HarmonicOscillator.k * q₁] atol=1e-14
end

# Only a GeometricSolvers method is typed by the parameters of a step, so no other solver value
# builds a solution step: an integrator without a solver builds on any problem.
@testset "The prototype of the parameters of a step" begin
    view = withoutsolver(GeometricIntegrator(odeproblem(), ImplicitMidpoint()))
    p = GeometricIntegratorsBase.step_parameters(GeometricSolvers.Newton(), view)
    @test p isa Tuple{<:Any, <:Any, typeof(view)}
    @test p[3] === view
    @test GeometricIntegratorsBase.step_parameters(nothing, view) === nothing
    @test GeometricIntegratorsBase.step_parameters(1, view) === nothing
end

# The parameter `CT` is bounded by `CacheDict`, not by the dependent `CacheDict{PT, MT}`. With
# the dependent bound, inference of `integrate(::AbstractProblem, method)` on Julia 1.14 does not
# finish when a second constructor method of `GeometricIntegrator` matches the call.
@testset "Bound of the cache parameter" begin
    params = Base.unwrap_unionall(GeometricIntegrator).parameters
    CT = only(filter(p -> p.name === :CT, collect(params)))
    @test CT.ub === GeometricIntegratorsBase.CacheDict
end

# the exception that `f()` throws, or `nothing`, and its message as `showerror` prints it
thrown(f) =
    try
        f()
        nothing
    catch e
        e
    end
message(e) = e === nothing ? "" : sprint(showerror, e)

# the bytes of the second of two calls, through a function barrier
allocations(f::F, args::A) where {F, A} = (f(args...); @allocated f(args...))

sq_v(v, t, q, params) = (v[1] = -params.k * q[1]^2; nothing)
function ensk()
    ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1.0],), (q = [2.0],)];
        parameters = [(k = 0.7,), (k = 3.0,)])
end
function ensn(n)
    ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1 + i / 10],) for i in 1:n];
        parameters = [(k = 0.5 + i / 10,) for i in 1:n])
end

const SHARE = "ArgumentError: the members of an ensemble share one integrator: "

@testset "An ensemble shares one integrator" begin
    for m in (ImplicitMidpoint(), ImplicitEuler(), CrankNicolson(), ExplicitEuler())
        sols = integrate(ensk(), m)
        for i in 1:2
            own = integrate(GeometricEquations.problem(ensk(), i), m)
            @test all(n -> sols[i].q[n] == own.q[n], 0:ntime(own))
            @test sols[i].stats === own.stats
            @test sols[i].retcode === own.retcode
        end
        @test sols[1].q[10] != sols[2].q[10]
    end
    # the keywords reach the one integrator, and on_failure acts per member
    sols = integrate(ensk(), ImplicitMidpoint(); on_failure = :warn, max_iterations = 1,
        f_abstol = 0.0, f_reltol = 0.0)
    for i in 1:2
        own = integrate(GeometricEquations.problem(ensk(), i), ImplicitMidpoint();
            max_iterations = 1, f_abstol = 0.0, f_reltol = 0.0)
        @test all(n -> sols[i].q[n] == own.q[n], 0:ntime(own))
        @test sols[i].stats === own.stats
        @test sols[i].stats.nmaxiters == 10
    end
    # members of another state size, and of another problem type, which two public inputs build
    for (ge, phrase) in (
        (
        ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1.0],), (q = [2.0, 3.0],)];
            parameters = [(k = 0.7,), (k = 0.7,)]),
        "the initial state of member 2"),
        (
        EnsembleProblem(ODE(sq_v; parameters = (k = 0.7,)), (0.0, 1.0), 0.1,
            [(q = [1.0],), (q = [2.0],)], [(k = 0.7,), (k = 3,)]),
        "problem type"),
        (
        ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1.0],), (q = Float32[2.0],)];
            parameters = [(k = 0.7,), (k = 0.7,)]),
        "problem type"))
        # the refusal comes before the integrator is built, which refuses the option
        for kw in ((;), (; no_such_option = 1))
            e = thrown(() -> integrate(ge, ImplicitMidpoint(); kw...))
            @test e isa ArgumentError
            @test startswith(message(e), SHARE)
            @test occursin(phrase, message(e))
        end
    end
end

@testset "An ensemble refuses record, callback and init" begin
    for (kw, phrase) in (
        ((; record = Vector{GeometricSolvers.SolverStatus{Float64}}(undef, 10)),
        "ArgumentError: record is refused: "),
        ((; callback = (r, n, s) -> nothing), "ArgumentError: callback is refused: "))
        e = thrown(() -> integrate(ensk(), ImplicitMidpoint(); kw...))
        @test e isa ArgumentError
        @test startswith(message(e), phrase)
        @test occursin("ensemble", message(e))
    end
    # an ensemble has no single run
    e = thrown(() -> GeometricIntegratorsBase.init(ensk(), ImplicitMidpoint()))
    @test e isa ArgumentError
    @test startswith(message(e), "ArgumentError: init is refused: an ensemble")
end

# an integrator per member, the form that an ensemble does not take
function loop_per_member(ge, m)
    sols = Solution(ge)
    for (p, s) in zip(ge, sols)
        integrate!(s, GeometricIntegrator(p, m))
    end
    return sols
end

@testset "The bytes of an ensemble" begin
    m = ImplicitMidpoint()
    e2, e6 = ensn(2), ensn(6)
    b(f, ge) = minimum(allocations(f, (ge, m)) for _ in 1:3)
    b2, b6 = b(integrate, e2), b(integrate, e6)
    l2, l6 = b(loop_per_member, e2), b(loop_per_member, e6)
    p = GeometricEquations.problem(e2, 1)
    bi = minimum(allocations(GeometricIntegrator, (p, m)) for _ in 1:3)
    # each member beyond the second costs at least half an integrator less than in the loop
    @test (b6 - b2) / 4 + bi / 2 ≤ (l6 - l2) / 4
end

# `step_parameters` is the extension point of a step's parameters: a method for an integrator
# type of its own adds a stage index, as a diagonally implicit Runge–Kutta method does
stage_v(v, t, q, params) = (v[1] = -q[1]; nothing)
stageprob() = ODEProblem(stage_v, (0.0, 1.0), 0.1, [1.0])
const StageInt = GeometricIntegrator{<:ImplicitMidpoint, <:typeof(stageprob())}

const stagecalls = Ref(0)
const stages = Int[]
function GeometricIntegratorsBase.step_parameters(s::GeometricSolvers.NonlinearMethod,
        view::StageInt)
    stagecalls[] += 1
    sol, params, v = invoke(GeometricIntegratorsBase.step_parameters,
        Tuple{GeometricSolvers.NonlinearMethod, GeometricIntegrator}, s, view)
    return (sol, params, v, 7)
end
function GeometricIntegratorsBase.residual!(y, x, sol, params, int::StageInt, i::Int)
    push!(stages, i)
    GeometricIntegratorsBase.residual!(y, x, sol, params, int)
end
function integrate_step!(sol, history, params, int::StageInt)
    status = last(GeometricSolvers.solve!(GeometricIntegratorsBase.solver(int),
        GeometricIntegratorsBase.nlsolution(int), (sol, params, withoutsolver(int), 7)))
    GeometricIntegratorsBase.update!(sol, params, GeometricIntegratorsBase.nlsolution(int), int)
    return status
end

@testset "The prototype of a step's parameters through a method" begin
    plain = integrate(
        ODEProblem((v, t, q, params) -> (v[1] = -q[1]; nothing),
            (0.0, 1.0), 0.1, [1.0]),
        ImplicitMidpoint())
    int = GeometricIntegrator(stageprob(), ImplicitMidpoint())
    @test stagecalls[] == 1
    sol = integrate(int)
    @test stagecalls[] == 1
    @test !isempty(stages) && all(==(7), stages)
    @test sol.retcode === GeometricIntegratorsBase.GeometricSolutions.ReturnCode.Success
    @test all(n -> sol.q[n] == plain.q[n], 0:ntime(sol))
    empty!(stages)
    run = GeometricIntegratorsBase.init(int)
    foreach(_ -> GeometricIntegratorsBase.step!(run), 1:10)
    @test run.done
    @test stagecalls[] == 1
    @test length(stages) ≥ 10 && all(==(7), stages)
    @test all(n -> run.solution.q[n] == plain.q[n], 0:ntime(sol))
    # an ensemble builds one integrator, so it calls the method once for all its members
    stagecalls[] = 0
    integrate(ODEEnsemble(stage_v, (0.0, 1.0), 0.1, [(q = [1.0],), (q = [2.0],)]),
        ImplicitMidpoint())
    @test stagecalls[] == 1
end
