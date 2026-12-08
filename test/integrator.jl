using GeometricIntegratorsBase
using Test

using GeometricIntegratorsBase: ODEMethod
using GeometricIntegratorsBase: equations, method, timestep
using GeometricIntegratorsBase: current, history, parameters, withoutsolver
using GeometricEquations: GeometricProblem, ODEProblem, SubstepProblem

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
