using GeometricIntegratorsBase
using Test

using GeometricIntegratorsBase: initialize!, initialstate, parameters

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
