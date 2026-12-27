using GeometricIntegratorsBase
using GeometricEquations
using Test

using GeometricBase: TimeVariable, initialtime
using GeometricIntegratorsBase: functions, timestep, value
using GeometricIntegratorsBase: extrapolate!, initialguess, initialstate
using GeometricIntegratorsBase: StateVariable, VectorfieldVariable

include("../helpers/harmonic_oscillator.jl")
using .HarmonicOscillator

ode = odeproblem()
pode = podeproblem()
iode = iodeproblem()

# Compute Reference Solution for ODEs

const Δt = timestep(ode)
const t₀ = initialtime(ode)
const t₁ = t₀ + Δt
const t₂ = t₁ + Δt
const t₋ = t₀ - Δt
const tₚ = t₋
const tₙ = t₁
const tᵢ = tₙ

x₀ = initialstate(ode).q

k = parameters(ode).k
ω = parameters(ode).ω
A = sqrt(x₀[2]^2 / k + x₀[1]^2)
ϕ = asin(x₀[1] / A)

xₚ = exact_solution(t₀ - Δt, x₀, t₀, parameters(ode))
xₙ = exact_solution(t₀ + Δt, x₀, t₀, parameters(ode))

# Create ODE Solution Arrays

x₁ = zero(x₀)
x₂ = zero(x₀)
xᵢ = zero(x₀)

ẋ₀ = VectorfieldVariable(x₀)
ẋ₁ = VectorfieldVariable(x₁)
ẋ₂ = VectorfieldVariable(x₂)
ẋᵢ = VectorfieldVariable(xᵢ)
ẋₙ = VectorfieldVariable(xₙ)
ẋₚ = VectorfieldVariable(xₚ)

functions(ode).v(ẋₚ, tₚ, xₚ, parameters(ode))
functions(ode).v(ẋ₀, t₀, x₀, parameters(ode))
functions(ode).v(ẋₙ, tₙ, xₙ, parameters(ode))

# Create SolutionStep for ODE Tests
sol = SolutionStep(ode; nhistory = 2)

copy!(sol, tₚ, (q = xₚ, q̇ = ẋₚ))
reset!(sol, Δt)

copy!(sol, t₀, (q = x₀, q̇ = ẋ₀))
reset!(sol, Δt)

# Hermite Extrapolation

extrapolate!(tₚ, xₚ, ẋₚ, t₀, x₀, ẋ₀, tᵢ, xᵢ, ẋᵢ, HermiteExtrapolation())

# println(xᵢ, xₙ, xᵢ .- xₙ)
# println(ẋᵢ, ẋₙ, ẋᵢ .- ẋₙ)

@test xᵢ ≈ xₙ atol = 1E-5
@test ẋᵢ ≈ ẋₙ atol = 1E-4

@test extrapolate!(tₚ, xₚ, ẋₚ, t₀, x₀, ẋ₀, t₁, x₁, HermiteExtrapolation()) == xᵢ
@test extrapolate!(tₚ, xₚ, ẋₚ, t₀, x₀, ẋ₀, t₁, x₁, ẋ₁, HermiteExtrapolation()) == (xᵢ, ẋᵢ)

# Hermite Extrapolation for ODE solutionstep
copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, HermiteExtrapolation())
@test sol.t == tᵢ
@test sol.q == xᵢ
@test sol.q̇ == ẋᵢ

# Normalized Hermite Extrapolation

# the samples are taken at tₚ and t₀, so that tᵢ = t₀ + Δt corresponds to cᵢ = 1
cᵢ = (tᵢ - t₀) / Δt

xₕ = zero(x₀)
ẋₕ = VectorfieldVariable(xₕ)

extrapolate!(xₚ, Δt .* ẋₚ, x₀, Δt .* ẋ₀, cᵢ, xₕ, ẋₕ, NormalizedHermiteExtrapolation())

@test xₕ ≈ xₙ atol = 1E-5
@test ẋₕ ./ Δt ≈ ẋₙ atol = 1E-4

# the normalized version agrees with the time-parameterised one
@test xₕ ≈ xᵢ
@test ẋₕ ./ Δt ≈ ẋᵢ

@test extrapolate!(xₚ, Δt .* ẋₚ, x₀, Δt .* ẋ₀, cᵢ, xₕ, NormalizedHermiteExtrapolation()) ==
      xₕ
@test extrapolate!(
    xₚ, Δt .* ẋₚ, x₀, Δt .* ẋ₀, cᵢ, xₕ, ẋₕ, NormalizedHermiteExtrapolation()) == (xₕ, ẋₕ)

# the samples themselves are reproduced for cᵢ = -1 and cᵢ = 0
extrapolate!(xₚ, Δt .* ẋₚ, x₀, Δt .* ẋ₀, -one(Δt), xₕ, ẋₕ, NormalizedHermiteExtrapolation())
@test xₕ == xₚ
@test ẋₕ == Δt .* ẋₚ

extrapolate!(xₚ, Δt .* ẋₚ, x₀, Δt .* ẋ₀, zero(Δt), xₕ, ẋₕ, NormalizedHermiteExtrapolation())
@test xₕ == x₀
@test ẋₕ == Δt .* ẋ₀

# Normalized Hermite Extrapolation for ODE solutionstep
copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, NormalizedHermiteExtrapolation())
@test sol.t == tᵢ
@test sol.q == xᵢ
@test sol.q̇ == ẋᵢ

# both versions take Δt from the history, so they also agree when the spacing of
# the history differs from timestep(problem)
let τ = 2Δt, tᵣ = t₀ - 2τ, tₛ = t₀ - τ
    xᵣ = exact_solution(tᵣ, x₀, t₀, parameters(ode))
    xₛ = exact_solution(tₛ, x₀, t₀, parameters(ode))
    ẋᵣ = VectorfieldVariable(xᵣ)
    ẋₛ = VectorfieldVariable(xₛ)

    functions(ode).v(ẋᵣ, tᵣ, xᵣ, parameters(ode))
    functions(ode).v(ẋₛ, tₛ, xₛ, parameters(ode))

    solᵤ = SolutionStep(ode; nhistory = 2)

    copy!(solᵤ, tᵣ, (q = xᵣ, q̇ = ẋᵣ))
    reset!(solᵤ, tₛ)

    copy!(solᵤ, tₛ, (q = xₛ, q̇ = ẋₛ))
    reset!(solᵤ, t₀)

    @test state(solᵤ)[1].t - state(solᵤ)[2].t == τ != timestep(ode)

    solutionstep!(current(solᵤ), state(solᵤ), ode, HermiteExtrapolation())
    qᵤ = copy(solᵤ.q)
    q̇ᵤ = copy(solᵤ.q̇)

    solutionstep!(current(solᵤ), state(solᵤ), ode, NormalizedHermiteExtrapolation())
    @test solᵤ.q == qᵤ
    @test solᵤ.q̇ == q̇ᵤ

    # and both remain accurate extrapolations to t₀
    @test solᵤ.q ≈ x₀ atol = 1E-4
    @test solᵤ.q̇ ≈ ẋ₀ atol = 1E-3
end

# Euler Extrapolation for ODEs

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, EulerExtrapolation(0))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 5E-2
@test sol.q̇ ≈ ẋₙ atol = 5E-2

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, EulerExtrapolation(1))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 5E-3
@test sol.q̇ ≈ ẋₙ atol = 5E-3

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, EulerExtrapolation(2))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 5E-5
@test sol.q̇ ≈ ẋₙ atol = 5E-5

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, EulerExtrapolation(3))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 1E-6
@test sol.q̇ ≈ ẋₙ atol = 1E-6

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, EulerExtrapolation(4))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 1E-8
@test sol.q̇ ≈ ẋₙ atol = 1E-8

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, EulerExtrapolation(5))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 1E-10
@test sol.q̇ ≈ ẋₙ atol = 1E-10

# Midpoint Extrapolation for ODEs

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, MidpointExtrapolation(0))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 5E-5
@test sol.q̇ ≈ ẋₙ atol = 5E-5

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, MidpointExtrapolation(1))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 1E-8
@test sol.q̇ ≈ ẋₙ atol = 1E-8

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, MidpointExtrapolation(2))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 1E-12
@test sol.q̇ ≈ ẋₙ atol = 1E-12

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, MidpointExtrapolation(3))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 1E-16
@test sol.q̇ ≈ ẋₙ atol = 1E-16

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, MidpointExtrapolation(4))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 1E-16
@test sol.q̇ ≈ ẋₙ atol = 1E-16

copy!(sol, State(t₁, (q = x₀, q̇ = ẋ₀)))
solutionstep!(current(sol), state(sol), ode, MidpointExtrapolation(5))
# println(sol.q, xₙ, sol.q .- xₙ)
# println(sol.q̇, xₙ, sol.q̇ .- ẋₙ)
@test sol.q ≈ xₙ atol = 1E-15
@test sol.q̇ ≈ ẋₙ atol = 1E-15

# Create PODE Solution Arrays

q₀ = initialstate(pode).q
p₀ = initialstate(pode).p

qᵢ = zero(q₀)
pᵢ = zero(p₀)

q̇ₚ = zero(q₀)
q̇₀ = zero(q₀)
q̇ₙ = zero(q₀)
q̇ᵢ = zero(q₀)

ṗₚ = zero(p₀)
ṗ₀ = zero(p₀)
ṗₙ = zero(p₀)
ṗᵢ = zero(p₀)

# Compute Reference Solution for PODEs

qₚ = [xₚ[1]]
pₚ = [xₚ[2]]

qₙ = [xₙ[1]]
pₙ = [xₙ[2]]

functions(pode).v(q̇ₚ, tₚ, qₚ, pₚ, parameters(pode))
functions(pode).v(q̇₀, t₀, q₀, p₀, parameters(pode))
functions(pode).v(q̇ₙ, tₙ, qₙ, pₙ, parameters(pode))

functions(pode).f(ṗₚ, tₚ, qₚ, pₚ, parameters(pode))
functions(pode).f(ṗ₀, t₀, q₀, p₀, parameters(pode))
functions(pode).f(ṗₙ, tₙ, qₙ, pₙ, parameters(pode))

# Create SolutionStep for PODE Tests

sol = SolutionStep(pode; nhistory = 2)
copy!(sol, tₚ, (q = qₚ, p = pₚ, q̇ = q̇ₚ, ṗ = ṗₚ))
reset!(sol, Δt)

copy!(sol, t₀, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
reset!(sol, Δt)

# Hermite Extrapolation

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, HermiteExtrapolation())
# println(sol.q, qₙ, sol.q .- qₙ)
# println(sol.p, pₙ, sol.p .- pₙ)
# println(sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 5E-6
@test sol.p ≈ pₙ atol = 5E-8
@test sol.q̇ ≈ q̇ₙ atol = 1E-4
@test sol.ṗ ≈ ṗₙ atol = 1E-6

# Normalized Hermite Extrapolation

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, NormalizedHermiteExtrapolation())
@test sol.q ≈ qₙ atol = 5E-6
@test sol.p ≈ pₙ atol = 5E-8
@test sol.q̇ ≈ q̇ₙ atol = 1E-4
@test sol.ṗ ≈ ṗₙ atol = 1E-6

# the normalized version agrees with the time-parameterised one
copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, HermiteExtrapolation())
qₕ = copy(sol.q)
pₕ = copy(sol.p)
q̇ₕ = copy(sol.q̇)
ṗₕ = copy(sol.ṗ)

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, NormalizedHermiteExtrapolation())
@test sol.q == qₕ
@test sol.p == pₕ
@test sol.q̇ == q̇ₕ
@test sol.ṗ == ṗₕ

# Midpoint Extrapolation for PODEs

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, MidpointExtrapolation(0))
# println(0, sol.q, qₙ, sol.q .- qₙ)
# println(0, sol.p, pₙ, sol.p .- pₙ)
# println(0, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(0, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-6
@test sol.p ≈ pₙ atol = 1E-4
@test sol.q̇ ≈ q̇ₙ atol = 1E-4
@test sol.ṗ ≈ ṗₙ atol = 1E-6

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, MidpointExtrapolation(1))
# println(1, sol.q, qₙ, sol.q .- qₙ)
# println(1, sol.p, pₙ, sol.p .- pₙ)
# println(1, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(1, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-10
@test sol.p ≈ pₙ atol = 1E-8
@test sol.q̇ ≈ q̇ₙ atol = 1E-8
@test sol.ṗ ≈ ṗₙ atol = 1E-10

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, MidpointExtrapolation(2))
# println(2, sol.q, qₙ, sol.q .- qₙ)
# println(2, sol.p, pₙ, sol.p .- pₙ)
# println(2, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(2, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-14
@test sol.p ≈ pₙ atol = 1E-12
@test sol.q̇ ≈ q̇ₙ atol = 1E-12
@test sol.ṗ ≈ ṗₙ atol = 1E-14

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, MidpointExtrapolation(3))
# println(3, sol.q, qₙ, sol.q .- qₙ)
# println(3, sol.p, pₙ, sol.p .- pₙ)
# println(3, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(3, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-16
@test sol.p ≈ pₙ atol = 1E-16
@test sol.q̇ ≈ q̇ₙ atol = 1E-16
@test sol.ṗ ≈ ṗₙ atol = 1E-16

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, MidpointExtrapolation(4))
# println(4, sol.q, qₙ, sol.q .- qₙ)
# println(4, sol.p, pₙ, sol.p .- pₙ)
# println(4, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(4, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-16
@test sol.p ≈ pₙ atol = 1E-16
@test sol.q̇ ≈ q̇ₙ atol = 1E-16
@test sol.ṗ ≈ ṗₙ atol = 1E-16

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), pode, MidpointExtrapolation(5))
# println(5, sol.q, qₙ, sol.q .- qₙ)
# println(5, sol.p, pₙ, sol.p .- pₙ)
# println(5, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(5, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-15
@test sol.p ≈ pₙ atol = 1E-16
@test sol.q̇ ≈ q̇ₙ atol = 1E-16
@test sol.ṗ ≈ ṗₙ atol = 1E-15

# Create IODE Solution Arrays

q₀ = initialstate(iode).q
p₀ = initialstate(iode).p

qᵢ = zero(q₀)
qₚ = zero(q₀)
qₙ = zero(q₀)

pᵢ = zero(p₀)
pₚ = zero(p₀)
pₙ = zero(p₀)

q̇ₚ = zero(q₀)
q̇₀ = zero(q₀)
q̇ₙ = zero(q₀)
q̇ᵢ = zero(q₀)

ṗₚ = zero(p₀)
ṗ₀ = zero(p₀)
ṗₙ = zero(p₀)
ṗᵢ = zero(p₀)

# Compute Reference Solution for IODEs

qₚ .= [xₚ[1]]
pₚ .= [xₚ[2]]

qₙ .= [xₙ[1]]
pₙ .= [xₙ[2]]

initialguess(iode).v(q̇ₚ, tₚ, qₚ, pₚ, parameters(iode))
initialguess(iode).v(q̇₀, t₀, q₀, p₀, parameters(iode))
initialguess(iode).v(q̇ₙ, tₙ, qₙ, pₙ, parameters(iode))

functions(iode).ϑ(pₚ, tₚ, qₚ, q̇ₚ, parameters(iode))
functions(iode).ϑ(pₙ, tₙ, qₙ, q̇ₙ, parameters(iode))

initialguess(iode).f(ṗₚ, tₚ, qₚ, q̇ₚ, parameters(iode))
initialguess(iode).f(ṗ₀, t₀, q₀, q̇₀, parameters(iode))
initialguess(iode).f(ṗₙ, tₙ, qₙ, q̇ₙ, parameters(iode))

# Create SolutionStep for IODE Tests

sol = SolutionStep(iode; nhistory = 2)
copy!(sol, tₚ, (q = qₚ, p = pₚ, q̇ = q̇ₚ, ṗ = ṗₚ))
reset!(sol, Δt)

copy!(sol, t₀, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
reset!(sol, Δt)

# Hermite Extrapolation

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, HermiteExtrapolation())
# println(sol.q, qₙ, sol.q .- qₙ)
# println(sol.p, pₙ, sol.p .- pₙ)
# println(sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 5E-6
@test sol.p ≈ pₙ atol = 5E-8
@test sol.q̇ ≈ q̇ₙ atol = 1E-4
@test sol.ṗ ≈ ṗₙ atol = 1E-6

# Normalized Hermite Extrapolation

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, NormalizedHermiteExtrapolation())
@test sol.q ≈ qₙ atol = 5E-6
@test sol.p ≈ pₙ atol = 5E-8
@test sol.q̇ ≈ q̇ₙ atol = 1E-4
@test sol.ṗ ≈ ṗₙ atol = 1E-6

# the normalized version agrees with the time-parameterised one
copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, HermiteExtrapolation())
qₕ = copy(sol.q)
pₕ = copy(sol.p)
q̇ₕ = copy(sol.q̇)
ṗₕ = copy(sol.ṗ)

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, NormalizedHermiteExtrapolation())
@test sol.q == qₕ
@test sol.p == pₕ
@test sol.q̇ == q̇ₕ
@test sol.ṗ == ṗₕ

# Midpoint Extrapolation for IODEs

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, MidpointExtrapolation(0))
# println(0, sol.q, qₙ, sol.q .- qₙ)
# println(0, sol.p, pₙ, sol.p .- pₙ)
# println(0, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(0, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-6
@test sol.p ≈ pₙ atol = 1E-4
@test sol.q̇ ≈ q̇ₙ atol = 1E-4
@test sol.ṗ ≈ ṗₙ atol = 1E-6

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, MidpointExtrapolation(1))
# println(1, sol.q, qₙ, sol.q .- qₙ)
# println(1, sol.p, pₙ, sol.p .- pₙ)
# println(1, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(1, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-10
@test sol.p ≈ pₙ atol = 1E-8
@test sol.q̇ ≈ q̇ₙ atol = 1E-8
@test sol.ṗ ≈ ṗₙ atol = 1E-10

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, MidpointExtrapolation(2))
# println(2, sol.q, qₙ, sol.q .- qₙ)
# println(2, sol.p, pₙ, sol.p .- pₙ)
# println(2, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(2, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-14
@test sol.p ≈ pₙ atol = 1E-12
@test sol.q̇ ≈ q̇ₙ atol = 1E-12
@test sol.ṗ ≈ ṗₙ atol = 1E-14

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, MidpointExtrapolation(3))
# println(3, sol.q, qₙ, sol.q .- qₙ)
# println(3, sol.p, pₙ, sol.p .- pₙ)
# println(3, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(3, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-16
@test sol.p ≈ pₙ atol = 1E-16
@test sol.q̇ ≈ q̇ₙ atol = 1E-16
@test sol.ṗ ≈ ṗₙ atol = 1E-16

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, MidpointExtrapolation(4))
# println(4, sol.q, qₙ, sol.q .- qₙ)
# println(4, sol.p, pₙ, sol.p .- pₙ)
# println(4, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(4, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-16
@test sol.p ≈ pₙ atol = 1E-16
@test sol.q̇ ≈ q̇ₙ atol = 1E-16
@test sol.ṗ ≈ ṗₙ atol = 1E-16

copy!(sol, t₁, (q = q₀, p = p₀, q̇ = q̇₀, ṗ = ṗ₀))
solutionstep!(current(sol), state(sol), iode, MidpointExtrapolation(5))
# println(5, sol.q, qₙ, sol.q .- qₙ)
# println(5, sol.p, pₙ, sol.p .- pₙ)
# println(5, sol.q̇, q̇ₙ, sol.q̇ .- q̇ₙ)
# println(5, sol.ṗ, ṗₙ, sol.ṗ .- ṗₙ)
@test sol.q ≈ qₙ atol = 1E-15
@test sol.p ≈ pₙ atol = 1E-16
@test sol.q̇ ≈ q̇ₙ atol = 1E-16
@test sol.ṗ ≈ ṗₙ atol = 1E-15

@testset "PoissonODEProblem, MetriplecticODEProblem, and SODEProblem extrapolations" begin
    S = [0.0 1.0; -1.0 0.0]
    G = [-0.4 0.0; 0.0 -0.4]
    pars = (k = 0.7, m = 1.0, γ = 0.4)
    ω_pm = sqrt(pars.k / pars.m)
    H(t, q, p) = (p.k * q[1]^2 + q[2]^2 / p.m) / 2
    ∇H(g, t, q, p) = (g[1] = p.k * q[1]; g[2] = q[2] / p.m; nothing)
    Ent(t, q, p) = (q[1]^2 + q[2]^2) / 2
    ∇S(g, t, q, p) = (g[1] = q[1]; g[2] = q[2]; nothing)

    q_init = [0.5, 0.3]
    h_pm = 0.1
    t_pm0 = 0.0
    t_pm_p = t_pm0 - h_pm
    t_pm_n = t_pm0 + h_pm

    # Exact solutions for linear Poisson oscillator and damped metriplectic oscillator
    function exact_poisson(t, x, tref)
        τ = t - tref
        c, s = cos(ω_pm * τ), sin(ω_pm * τ)
        [c * x[1] + (s / ω_pm) * x[2], -ω_pm * s * x[1] + c * x[2]]
    end
    function exact_metriplectic(t, x, tref)
        exp(-pars.γ * (t - tref)) .* exact_poisson(t, x, tref)
    end

    p_with = PoissonODEProblem(S, H, (0.0, 1.0), h_pm, q_init; ∇H, parameters = pars)
    p_noig = PoissonODEProblem(
        S, H, (0.0, 1.0), h_pm, q_init; v̄ = nothing, parameters = pars)
    m_with = MetriplecticODEProblem(
        S, G, H, Ent, (0.0, 1.0), h_pm, q_init; ∇H, ∇S, parameters = pars)
    m_noig = MetriplecticODEProblem(
        S, G, H, Ent, (0.0, 1.0), h_pm, q_init; v̄ = nothing, parameters = pars)
    sode = sodeproblem()

    # ProblemODE must remain narrow, and ExtrapolationProblemODE must not be exported
    @test !(p_with isa GeometricIntegratorsBase.ProblemODE)
    @test !(m_with isa GeometricIntegratorsBase.ProblemODE)
    @test !Base.isexported(GeometricIntegratorsBase, :ExtrapolationProblemODE)

    # SODEProblem works across all EulerExtrapolation methods (including 6-arg extrapolate!)
    @testset "SODEProblem EulerExtrapolation" begin
        q_sode0 = copy(initialstate(sode).q)
        q_sode_n = exact_solution(tₙ, q_sode0, t₀, parameters(sode))
        q_out = zero(q_sode0)
        extrapolate!(t₀, q_sode0, tₙ, q_out, sode, EulerExtrapolation(4))
        @test q_out ≈ q_sode_n atol = 1E-8

        sol_sode = SolutionStep(sode; nhistory = 2)
        copy!(sol_sode, t₀, (q = q_sode0,))
        reset!(sol_sode, tₙ)
        solutionstep!(current(sol_sode), state(sol_sode), sode, EulerExtrapolation(4))
        @test sol_sode.q ≈ q_sode_n atol = 1E-8
        v_sode_n = zero(q_sode0)
        initialguess(sode).v(v_sode_n, tₙ, q_sode_n, parameters(sode))
        @test sol_sode.q̇ ≈ v_sode_n atol = 1E-8
    end

    # Problems with hasinitialguess(prob) == true across all four extrapolations
    for (label, prob, exact_fn) in (
        ("PoissonODEProblem (with v̄)", p_with, exact_poisson),
        ("MetriplecticODEProblem (with v̄)", m_with, exact_metriplectic))
        @testset "$label" begin
            @test hasinitialguess(prob)
            xp = exact_fn(t_pm_p, q_init, t_pm0)
            xn = exact_fn(t_pm_n, q_init, t_pm0)
            vp = zero(q_init)
            v0 = zero(q_init)
            vn = zero(q_init)
            initialguess(prob).v(vp, t_pm_p, xp, parameters(prob))
            initialguess(prob).v(v0, t_pm0, q_init, parameters(prob))
            initialguess(prob).v(vn, t_pm_n, xn, parameters(prob))

            # 6-arg extrapolate!
            q_out = zero(q_init)
            extrapolate!(t_pm0, q_init, t_pm_n, q_out, prob, EulerExtrapolation(4))
            @test q_out ≈ xn atol = 1E-8
            q_out .= 0
            extrapolate!(t_pm0, q_init, t_pm_n, q_out, prob, MidpointExtrapolation(3))
            @test q_out ≈ xn atol = 1E-13

            # 4-arg extrapolate!
            sol_pm = SolutionStep(prob; nhistory = 2)
            copy!(sol_pm, t_pm_p, (q = xp, q̇ = vp))
            reset!(sol_pm, t_pm0)
            copy!(sol_pm, t_pm0, (q = q_init, q̇ = v0))
            reset!(sol_pm, t_pm_n)

            extrapolate!(current(sol_pm), state(sol_pm, 1), prob, EulerExtrapolation(4))
            @test sol_pm.q ≈ xn atol = 1E-8
            sol_pm.q .= 0
            extrapolate!(current(sol_pm), state(sol_pm, 1), prob, MidpointExtrapolation(3))
            @test sol_pm.q ≈ xn atol = 1E-13

            # solutionstep! across all 4 extrapolations
            for (extrap, qtol, vtol) in (
                (EulerExtrapolation(4), 1E-8, 1E-8),
                (MidpointExtrapolation(3), 1E-13, 1E-13),
                (HermiteExtrapolation(), 1E-4, 1E-3),
                (NormalizedHermiteExtrapolation(), 1E-4, 1E-3))
                sol_pm.q .= 0
                sol_pm.q̇ .= 0
                solutionstep!(current(sol_pm), state(sol_pm), prob, extrap)
                @test sol_pm.q ≈ xn atol = qtol
                @test sol_pm.q̇ ≈ vn atol = vtol
            end

            # Hermite and NormalizedHermite agree
            solutionstep!(current(sol_pm), state(sol_pm), prob, HermiteExtrapolation())
            qh, qdh = copy(sol_pm.q), copy(sol_pm.q̇)
            solutionstep!(current(sol_pm), state(sol_pm), prob, NormalizedHermiteExtrapolation())
            @test isapprox(sol_pm.q, qh; rtol = 8 * eps(Float64))
            @test isapprox(sol_pm.q̇, qdh; rtol = 8 * eps(Float64))
        end
    end

    # Problems with hasinitialguess(prob) == false (v̄ = nothing)
    for (label, prob) in (
        ("PoissonODEProblem (!hasinitialguess)", p_noig),
        ("MetriplecticODEProblem (!hasinitialguess)", m_noig))
        @testset "$label" begin
            @test !hasinitialguess(prob)

            # Axes mismatch still throws ArgumentError even when !hasinitialguess(prob)
            @test_throws r"^ArgumentError: x₀ and x₁ must have the same axes" extrapolate!(
                t_pm0, q_init, t_pm_n, zeros(3), prob, EulerExtrapolation(2))
            @test_throws r"^ArgumentError: x₀ and x₁ must have the same axes" extrapolate!(
                t_pm0, q_init, t_pm_n, zeros(3), prob, MidpointExtrapolation(2))

            # 6-arg extrapolate! copies x₀ into x₁
            for extrap in (EulerExtrapolation(2), MidpointExtrapolation(2))
                x₁ = [9.0, NaN]
                ret = extrapolate!(t_pm0, q_init, t_pm_n, x₁, prob, extrap)
                @test ret === x₁
                @test x₁ == q_init
            end

            # 4-arg extrapolate! copies oldsol.q into newsol.q
            for extrap in (EulerExtrapolation(2), MidpointExtrapolation(2))
                sol_pm = SolutionStep(prob; nhistory = 2)
                copy!(sol_pm, t_pm0, (q = q_init,))
                reset!(sol_pm, t_pm_n)
                sol_pm.q .= [9.0, NaN]
                extrapolate!(current(sol_pm), state(sol_pm, 1), prob, extrap)
                @test sol_pm.q == q_init
            end

            # solutionstep! on Step 1 (q₀ == q₁): constant extrapolation, zero q̇, zero @warn
            for extrap in (EulerExtrapolation(2), MidpointExtrapolation(2),
                HermiteExtrapolation(), NormalizedHermiteExtrapolation())
                sol_pm = SolutionStep(prob; nhistory = 2)
                copy!(sol_pm, t_pm_p, (q = q_init, q̇ = [0.0, 0.0]))
                reset!(sol_pm, t_pm0)
                copy!(sol_pm, t_pm0, (q = q_init, q̇ = [0.0, 0.0]))
                reset!(sol_pm, t_pm_n)
                sol_pm.q .= [9.0, -4.0]
                sol_pm.q̇ .= [7.0, NaN]

                logs, _ = Test.collect_test_logs(min_level = Base.CoreLogging.Warn) do
                    solutionstep!(current(sol_pm), state(sol_pm), prob, extrap)
                end
                @test isempty(logs)
                @test sol_pm.q == q_init
                @test all(iszero, sol_pm.q̇)
            end

            # solutionstep! on Step 2+ (q₀ != q₁ with zero q̇): constant q₁, no 5q₀ - 4q₁ blow-up
            q_prev = [0.2, 0.1]
            q_curr = [0.5, 0.3]
            hermite_blowup = 5 .* q_prev .- 4 .* q_curr
            for extrap in (EulerExtrapolation(2), MidpointExtrapolation(2),
                HermiteExtrapolation(), NormalizedHermiteExtrapolation())
                sol_pm = SolutionStep(prob; nhistory = 2)
                copy!(sol_pm, t_pm_p, (q = q_prev, q̇ = [0.0, 0.0]))
                reset!(sol_pm, t_pm0)
                copy!(sol_pm, t_pm0, (q = q_curr, q̇ = [0.0, 0.0]))
                reset!(sol_pm, t_pm_n)
                sol_pm.q .= [9.0, -4.0]
                sol_pm.q̇ .= [7.0, NaN]

                logs, _ = Test.collect_test_logs(min_level = Base.CoreLogging.Warn) do
                    solutionstep!(current(sol_pm), state(sol_pm), prob, extrap)
                end
                @test isempty(logs)
                @test sol_pm.q == q_curr
                @test sol_pm.q != hermite_blowup
                @test all(iszero, sol_pm.q̇)
            end
        end
    end

    @testset "4-argument EulerExtrapolation with scalar and TimeVariable times" begin
        # SolutionStep arguments (TimeVariable .t)
        sol_a = SolutionStep(ode; nhistory = 1)
        sol_b = SolutionStep(ode; nhistory = 1)
        sol_b.t = tₙ
        ret_step = extrapolate!(sol_b, sol_a, ode, EulerExtrapolation(2))
        @test ret_step === sol_b
        @test sol_b.q ≈ xₙ atol = 5E-5

        # State arguments (scalar .t)
        sol_s = SolutionStep(ode; nhistory = 1)
        reset!(sol_s, tₙ)
        ret_state = extrapolate!(current(sol_s), state(sol_s, 1), ode, EulerExtrapolation(2))
        @test ret_state === current(sol_s)
        @test sol_s.q ≈ xₙ atol = 5E-5
        @test isapprox(sol_b.q, sol_s.q; rtol = 8 * eps(Float64))

        # NamedTuple arguments with TimeVariable .t and scalar .t
        nt_tv_0 = (t = TimeVariable(t₀), q = copy(x₀))
        nt_tv_1 = (t = TimeVariable(tₙ), q = zero(x₀))
        @test extrapolate!(nt_tv_1, nt_tv_0, ode, EulerExtrapolation(2)) === nt_tv_1
        @test nt_tv_1.q ≈ xₙ atol = 5E-5

        nt_sc_0 = (t = t₀, q = copy(x₀))
        nt_sc_1 = (t = tₙ, q = zero(x₀))
        @test extrapolate!(nt_sc_1, nt_sc_0, ode, EulerExtrapolation(2)) === nt_sc_1
        @test nt_sc_1.q ≈ xₙ atol = 5E-5

        # Mixed (SolutionStep, State) and (State, SolutionStep) unwrap either slot
        sol_m1 = SolutionStep(ode; nhistory = 1)
        sol_m1.t = tₙ
        extrapolate!(sol_m1, state(sol_s, 1), ode, EulerExtrapolation(2))
        @test sol_m1.q ≈ xₙ atol = 5E-5

        st_m2 = State(tₙ, (q = StateVariable(zero(x₀)),))
        extrapolate!(st_m2, sol_a, ode, EulerExtrapolation(2))
        @test st_m2.q ≈ xₙ atol = 5E-5

        # SolutionStep with PoissonODEProblem, MetriplecticODEProblem, and Float32 ODEProblem
        for (prob, x_ref) in (
            (p_with, exact_poisson(t_pm_n, q_init, t_pm0)),
            (m_with, exact_metriplectic(t_pm_n, q_init, t_pm0)))
            sa = SolutionStep(prob; nhistory = 1)
            sb = SolutionStep(prob; nhistory = 1)
            sb.t = t_pm_n
            extrapolate!(sb, sa, prob, EulerExtrapolation(4))
            @test sb.q ≈ x_ref atol = 1E-8
        end
        for prob in (p_noig, m_noig)
            sa = SolutionStep(prob; nhistory = 1)
            sb = SolutionStep(prob; nhistory = 1)
            sb.t = t_pm_n
            sb.q .= [9.0, NaN]
            extrapolate!(sb, sa, prob, EulerExtrapolation(2))
            @test sb.q == q_init
        end
        let ode32 = ODEProblem(
                (v, t, q, p) -> (v[1] = q[2]; v[2] = -0.7f0 * q[1]; nothing),
                (0.0f0, 1.0f0), 0.1f0, Float32[0.5, 0.3])
            sa32 = SolutionStep(ode32; nhistory = 1)
            sb32 = SolutionStep(ode32; nhistory = 1)
            sb32.t = 0.1f0
            extrapolate!(sb32, sa32, ode32, EulerExtrapolation(2))
            @test eltype(sb32.q) === Float32
            @test sb32.q ≈ Float32.(exact_poisson(0.1, [0.5, 0.3], 0.0)) atol = 1.0f-4
        end
    end
end
