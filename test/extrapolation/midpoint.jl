using GeometricIntegratorsBase
using GeometricEquations
using Test

using GeometricIntegratorsBase: initialize!, initialstate, parameters

include("../helpers/allocations.jl")
include("../helpers/harmonic_oscillator.jl")
using .HarmonicOscillator
using .HarmonicOscillator: exact_solution_q, exact_solution_p, k

# Midpoint extrapolation from an initial time away from t = 0
#
# The state-level `extrapolate!`, which `initialize!` calls, and `solutionstep!` for a PODE
# split an extrapolation into steps of at most `extrap.Δt = 1`. An extrapolation by h ≪ 1 is one
# step, wherever it starts. The oscillator is ẋ = A x with x = (q, p) and A = [0 1; -k 0], so
# ‖A‖₂ = max(1, k), its largest singular value.
#
# For s = 0 the step is the explicit midpoint rule, x₁ = (I + hA + (hA)²/2) x₀, so its error is
# ‖Σ_{n≥3} (hA)ⁿ/n! x₀‖ ≤ (h‖A‖)³/6 ⋅ exp(h‖A‖) ⋅ ‖x₀‖.
#
# For s = 5 (order 2s + 2 = 12) the truncation error is of order (h‖A‖)¹³ ≈ 1e-30, and rounding
# dominates. Each of the s + 1 leapfrog sequences takes at most 2s + 2 substeps, plus the start,
# each with a rounding error of at most 2 eps ‖x‖ for h‖A‖ ≪ 1, and the Aitken–Neville
# extrapolation to σ² = 0 amplifies them by at most its Lebesgue constant Λ at the nodes σᵢ²,
# with σᵢ = h / 2i. The bound is then 2 (2s + 3) Λ eps ‖x₀‖ exp(h‖A‖).
#
# Each bound is both the pass bound and the must-fail threshold.

function midpoint_extrapolation_bound(s, h, normA, normx)
    s == 0 && return (h * normA)^3 / 6 * exp(h * normA) * normx
    σ² = [(h / 2i)^2 for i in 1:(s + 1)]
    Λ = sum(abs(prod((σ²[j] / (σ²[j] - σ²[i]) for j in eachindex(σ²) if j != i);
                init = one(h))) for i in eachindex(σ²))
    return 2 * (2s + 3) * Λ * eps(typeof(h)) * normx * exp(h * normA)
end

const h = 0.005
const normA = max(one(k), k)

@testset "t₀ = $t₀, s = $s" for t₀ in (1.05, 10.0, -1.05), s in (0, 5)

    extrap = MidpointExtrapolation(s)

    # state-level extrapolate! through initialize!, backward by timestep(problem) = h
    ode = odeproblem(; timespan = (t₀, t₀ + 10h), timestep = h)
    x₀ = parent(initialstate(ode).q)
    xₑ = exact_solution(t₀ - h, x₀, t₀, parameters(ode))

    solₒ = SolutionStep(ode; nhistory = 1)
    initialize!(solₒ, ode, extrap)
    @test state(solₒ, 1).t ≈ t₀ - h
    @test sqrt(sum(abs2, parent(state(solₒ, 1).q) .- xₑ)) ≤
          midpoint_extrapolation_bound(s, h, normA, sqrt(sum(abs2, x₀)))

    pode = podeproblem(; timespan = (t₀, t₀ + 10h), timestep = h)
    q₀ = parent(initialstate(pode).q)
    p₀ = parent(initialstate(pode).p)
    bound = midpoint_extrapolation_bound(s, h, normA, hypot(q₀[1], p₀[1]))

    solₚ = SolutionStep(pode; nhistory = 1)
    initialize!(solₚ, pode, extrap)
    qₑ = exact_solution_q(t₀ - h, q₀, p₀, t₀, parameters(pode))
    pₑ = exact_solution_p(t₀ - h, q₀, p₀, t₀, parameters(pode))
    @test hypot(state(solₚ, 1).q[1] - qₑ, state(solₚ, 1).p[1] - pₑ) ≤ bound

    # solutionstep! for a PODE, forward and backward by h
    for δ in (h, -h)
        solₚ = SolutionStep(pode; nhistory = 1)
        reset!(solₚ, t₀ + δ)
        solutionstep!(current(solₚ), state(solₚ), pode, extrap)
        qₑ = exact_solution_q(t₀ + δ, q₀, p₀, t₀, parameters(pode))
        pₑ = exact_solution_p(t₀ + δ, q₀, p₀, t₀, parameters(pode))
        @test hypot(solₚ.q[1] - qₑ, solₚ.p[1] - pₑ) ≤ bound
    end
end

@testset "PoissonODEProblem and MetriplecticODEProblem midpoint extrapolation" begin
    S = [0.0 1.0; -1.0 0.0]
    G = [-0.4 0.0; 0.0 -0.4]
    pars = (k = 0.7, γ = 0.4)
    ω_pm = sqrt(pars.k)
    H(t, q, p) = (p.k * q[1]^2 + q[2]^2) / 2
    ∇H(g, t, q, p) = (g[1] = p.k * q[1]; g[2] = q[2]; nothing)
    Ent(t, q, p) = (q[1]^2 + q[2]^2) / 2
    ∇S(g, t, q, p) = (g[1] = q[1]; g[2] = q[2]; nothing)
    q_init = [0.5, 0.3]

    function exact_poisson(t, x, tref)
        τ = t - tref
        c, s = cos(ω_pm * τ), sin(ω_pm * τ)
        [c * x[1] + (s / ω_pm) * x[2], -ω_pm * s * x[1] + c * x[2]]
    end
    exact_metriplectic(t, x, tref) = exp(-pars.γ * (t - tref)) .* exact_poisson(t, x, tref)

    normA_p = max(1.0, pars.k)
    normA_m = normA_p + pars.γ

    @testset "with v̄: t₀ = $t₀, s = $s" for t₀ in (1.05, 10.0, -1.05), s in (0, 5)

        extrap = MidpointExtrapolation(s)
        p_with = PoissonODEProblem(
            S, H, (t₀, t₀ + 10h), h, q_init; ∇H, parameters = pars)
        m_with = MetriplecticODEProblem(
            S, G, H, Ent, (t₀, t₀ + 10h), h, q_init; ∇H, ∇S, parameters = pars)

        for (prob, exact_fn, nA) in (
            (p_with, exact_poisson, normA_p),
            (m_with, exact_metriplectic, normA_m))
            bound = midpoint_extrapolation_bound(s, h, nA, hypot(q_init[1], q_init[2]))

            sol_step = SolutionStep(prob; nhistory = 1)
            initialize!(sol_step, prob, extrap)
            @test state(sol_step, 1).t ≈ t₀ - h
            qₑ = exact_fn(t₀ - h, q_init, t₀)
            @test sqrt(sum(abs2, parent(state(sol_step, 1).q) .- qₑ)) ≤ bound

            for δ in (h, -h)
                sol_f = SolutionStep(prob; nhistory = 1)
                reset!(sol_f, t₀ + δ)
                solutionstep!(current(sol_f), state(sol_f), prob, extrap)
                qₑ = exact_fn(t₀ + δ, q_init, t₀)
                @test sqrt(sum(abs2, parent(sol_f.q) .- qₑ)) ≤ bound
            end
        end
    end

    @testset "without v̄ (!hasinitialguess)" begin
        @test min_allocated(collect, 1:4) > 0

        p_noig = PoissonODEProblem(S, H, (1.05, 1.05 + 10h), h, q_init;
            v̄ = nothing, parameters = pars)
        m_noig = MetriplecticODEProblem(S, G, H, Ent, (1.05, 1.05 + 10h), h, q_init;
            v̄ = nothing, parameters = pars)

        for prob in (p_noig, m_noig)
            sol_step = SolutionStep(prob; nhistory = 1)
            state(sol_step, 1).q̇ .= [NaN, 5.0]
            initialize!(sol_step, prob, MidpointExtrapolation(5))
            @test state(sol_step, 1).q == q_init
            @test all(iszero, state(sol_step, 1).q̇)

            for δ in (h, -h)
                sol_f = SolutionStep(prob; nhistory = 1)
                reset!(sol_f, 1.05 + δ)
                sol_f.q .= [9.0, -4.0]
                sol_f.q̇ .= [NaN, 3.0]
                solutionstep!(current(sol_f), state(sol_f), prob, MidpointExtrapolation(5))
                @test sol_f.q == q_init
                @test all(iszero, sol_f.q̇)
            end

            # Substepping extrapolate!(newsol, oldsol, ...) short-circuits with zero allocations
            # even when |newsol.t - oldsol.t| >> extrap.Δt
            sol_sub = SolutionStep(prob; nhistory = 1)
            reset!(sol_sub, 1.05 + 1.0)
            extrap_small = MidpointExtrapolation(2, 0.01)
            @test min_allocated(
                extrapolate!, current(sol_sub), state(sol_sub, 1), prob, extrap_small) == 0
            @test sol_sub.q == q_init
        end
    end
end
