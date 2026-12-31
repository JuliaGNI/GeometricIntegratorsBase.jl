using GeometricIntegratorsBase
using GeometricEquations
using Random
using Test

using GeometricBase: State, StateWithError, TimeVariable, VectorfieldVariable
using GeometricBase: initialstate, periodic, value
using GeometricIntegratorsBase: enforce_periodicity!, internal, nhistory

include("helpers/allocations.jl")
include("helpers/harmonic_oscillator.jl")
using .HarmonicOscillator

Random.seed!(1234)

Δt = 0.1
t0 = 0.0
t1 = t0 + Δt
x0 = rand(2)
q0 = rand(1)
p0 = q0 .^ 2
λ0 = rand(1)
λ1 = rand(1)
μ0 = rand(1)
μ1 = rand(1)
Δx = rand(2)
Δq = rand(1)
Δp = rand(1)
ΔW = rand(3)
ΔZ = rand(3)

ode = odeproblem()
dae = daeproblem()
pode = podeproblem()
pdae = pdaeproblem()
hode = hodeproblem()
hdae = hdaeproblem()
iode = iodeproblem()
idae = idaeproblem()
lode = lodeproblem()
ldae = ldaeproblem()

@testset "$(rpad("Solution Step Constructors",80))" begin
    @test typeof(SolutionStep(ode)) <: SolutionStep{ODE}
    @test typeof(SolutionStep(dae)) <: SolutionStep{DAE}
    @test typeof(SolutionStep(pode)) <: SolutionStep{PODE}
    @test typeof(SolutionStep(hode)) <: SolutionStep{HODE}
    @test typeof(SolutionStep(iode)) <: SolutionStep{IODE}
    @test typeof(SolutionStep(lode)) <: SolutionStep{LODE}
    @test typeof(SolutionStep(pdae)) <: SolutionStep{PDAE}
    @test typeof(SolutionStep(hdae)) <: SolutionStep{HDAE}
    @test typeof(SolutionStep(idae)) <: SolutionStep{IDAE}
    @test typeof(SolutionStep(ldae)) <: SolutionStep{LDAE}
end

@testset "$(rpad("SolutionStep Accessor Functions",80))" begin

    # Test with ODE solution step
    solstep_ode = SolutionStep(ode; nhistory = 3)

    # Test nhistory
    @test nhistory(solstep_ode) == 3

    # Test basic accessor functions
    @test state(solstep_ode) == solstep_ode.state
    @test solution(solstep_ode) == solstep_ode.solution
    @test vectorfield(solstep_ode) == solstep_ode.vectorfield
    @test internal(solstep_ode) == solstep_ode.internal
    @test parameters(solstep_ode) == solstep_ode.parameters

    # Test keys
    # @test keys(solstep_ode) == Val.((:q, :q̇))
    @test keys(solstep_ode) == (:q, :q̇)

    # Test indexed accessor functions
    st_current = state(solstep_ode, 0)
    st_previous = state(solstep_ode, 1)

    @test st_current == current(solstep_ode)
    @test st_previous == previous(solstep_ode)

    @test hasproperty(st_current, :t)
    @test haskey(st_current, :q)
    @test haskey(st_current, :q̇)
    @test hasproperty(st_previous, :t)
    @test haskey(st_previous, :q)
    @test haskey(st_previous, :q̇)

    sol_current = solution(solstep_ode, 0)
    sol_previous = solution(solstep_ode, 1)

    # @test hasproperty(sol_current, :t)
    @test haskey(sol_current, :q)
    # @test hasproperty(sol_previous, :t)
    @test haskey(sol_previous, :q)

    # Test vectorfield accessor with index
    vf_current = vectorfield(solstep_ode, 0)
    vf_previous = vectorfield(solstep_ode, 1)

    @test haskey(vf_current, :q)
    @test haskey(vf_previous, :q)

    # Test that indexed accessors return NamedTuples with correct structure
    @test typeof(st_current) <: State
    @test typeof(sol_current) <: NamedTuple
    @test typeof(vf_current) <: NamedTuple

    # Test that the returned values have the same keys as the original
    @test keys(st_current) == keys(state(solstep_ode, 0))
    @test keys(sol_current) == keys(solution(solstep_ode, 0))
    @test keys(vf_current) == keys(vectorfield(solstep_ode, 0))

    # Test type stability of getproperty method
    @inferred state(solstep_ode)
    @inferred solution(solstep_ode)
    @inferred vectorfield(solstep_ode)
    @inferred internal(solstep_ode)
    @inferred parameters(solstep_ode)
    @inferred current(solstep_ode)
    @inferred previous(solstep_ode)

    test_t(solstep) = solstep.t
    test_q(solstep) = solstep.q
    test_q̇(solstep) = solstep.q̇

    @inferred test_t(solstep_ode)
    @inferred test_q(solstep_ode)
    @inferred test_q̇(solstep_ode)

    test_current_t(solstep) = state(solstep, 0).t
    test_current_q(solstep) = state(solstep, 0).q
    test_current_q̇(solstep) = state(solstep, 0).q̇

    @inferred test_current_t(solstep_ode)
    @inferred test_current_q(solstep_ode)
    @inferred test_current_q̇(solstep_ode)

    test_current(solstep, s) = state(solstep, 0)[s]

    # @inferred test_current(solstep_ode, Val(:t))
    @inferred test_current(solstep_ode, Val(:q))
    @inferred test_current(solstep_ode, Val(:q̇))

    # Test with PODE solution step
    solstep_pode = SolutionStep(pode; nhistory = 2)

    @test nhistory(solstep_pode) == 2
    # @test keys(solstep_pode) == Val.((:q, :p, :q̇, :ṗ))
    @test keys(solstep_pode) == (:q, :p, :q̇, :ṗ)

    st_pode_current = state(solstep_pode, 0)
    @test hasproperty(st_pode_current, :t)
    @test haskey(st_pode_current, :q)
    @test haskey(st_pode_current, :p)
    @test haskey(st_pode_current, :q̇)
    @test haskey(st_pode_current, :ṗ)

    sol_pode_current = solution(solstep_pode, 0)
    # @test haskey(sol_pode_current, :t)
    @test haskey(sol_pode_current, :q)
    @test haskey(sol_pode_current, :p)

    # Test with DAE solution step
    solstep_dae = SolutionStep(dae; nhistory = 1)

    @test nhistory(solstep_dae) == 1
    # @test keys(solstep_dae) == Val.((:q, :λ, :μ, :q̇))
    @test keys(solstep_dae) == (:q, :λ, :μ, :q̇)

    st_dae_current = state(solstep_dae, 0)
    @test hasproperty(st_dae_current, :t)
    @test haskey(st_dae_current, :q)
    @test haskey(st_dae_current, :λ)
    @test haskey(st_dae_current, :μ)
    @test haskey(st_dae_current, :q̇)
    @test !haskey(st_dae_current, :λ̇)
    @test !haskey(st_dae_current, :μ̇)
end

@testset "$(rpad("ODE Solution Step",80))" begin
    solstep = SolutionStep(ode)

    @test hasproperty(solstep, :t)
    @test hasproperty(solstep, :q)
    @test hasproperty(solstep, :t̄)
    @test hasproperty(solstep, :q̄)
    @test hasproperty(solstep, :q̇)
    @test !hasproperty(solstep, :ṫ)

    # @test solstep == SolutionStep(initial_conditions(ode), parameters(ode))

    @test solstep.t == state(solstep)[0].t == state(solstep, 0).t == current(solstep).t
    @test solstep.q == state(solstep)[0].q == state(solstep, 0).q == current(solstep).q

    @test solstep.t̄ == state(solstep)[1].t == state(solstep, 1).t == previous(solstep).t
    @test solstep.q̄ == state(solstep)[1].q == state(solstep, 1).q == previous(solstep).q

    @test solstep.q == solution(solstep)[0].q == solution(solstep, 0).q
    @test solstep.q̄ == solution(solstep)[1].q == solution(solstep, 1).q

    @test solstep.q̇ == vectorfield(solstep)[0].q == vectorfield(solstep, 0).q ==
          current(solstep).q̇
    @test solstep.q̇̄ == vectorfield(solstep)[1].q == vectorfield(solstep, 1).q ==
          previous(solstep).q̇

    @test solstep.t == initial_conditions(ode).t
    @test solstep.q == initial_conditions(ode).q

    @test solstep.t̄ == zero(initial_conditions(ode).t)
    @test solstep.q̄ == zero(initial_conditions(ode).q)

    solstep.t = initialstate(ode).t
    solstep.q .= initialstate(ode).q

    solstep.t̄ = zero(initialstate(ode).t)
    solstep.q̄ .= zero(initialstate(ode).q)

    @test state(current(solstep)) == (
        # t=initial_conditions(ode).t,
        q = initial_conditions(ode).q,
        q̇ = VectorfieldVariable(initial_conditions(ode).q)
    )
    @test state(previous(solstep)) == (
        # t=zero(initial_conditions(ode).t),
        q = zero(initial_conditions(ode).q),
        q̇ = VectorfieldVariable(initial_conditions(ode).q)
    )
    @test time(current(solstep)) == initial_conditions(ode).t
    @test time(previous(solstep)) == initial_conditions(ode).t

    reset!(solstep, initialstate(ode).t + Δt)

    @test solstep.t == initial_conditions(ode).t + Δt
    @test solstep.q == initial_conditions(ode).q
    @test solstep.t̄ == initial_conditions(ode).t
    @test solstep.q̄ == initial_conditions(ode).q

    @test state(current(solstep)) == (
        # t=initial_conditions(ode).t + Δt,
        q = initial_conditions(ode).q,
        q̇ = VectorfieldVariable(initial_conditions(ode).q)
    )
    @test state(previous(solstep)) == (
        # t=initial_conditions(ode).t,
        q = initial_conditions(ode).q,
        q̇ = VectorfieldVariable(initial_conditions(ode).q)
    )
    @test time(current(solstep)) == initial_conditions(ode).t + Δt
    @test time(previous(solstep)) == initial_conditions(ode).t

    update!(solstep, (q = Δx,))

    @test solstep.t == initial_conditions(ode).t + Δt
    @test solstep.q == initial_conditions(ode).q .+ Δx
    @test solstep.t̄ == initial_conditions(ode).t
    @test solstep.q̄ == initial_conditions(ode).q

    @test state(current(solstep)) == (
        # t=initial_conditions(ode).t + Δt,
        q = initial_conditions(ode).q .+ Δx,
        q̇ = VectorfieldVariable(initial_conditions(ode).q)
    )
    @test state(previous(solstep)) == (
        # t=initial_conditions(ode).t,
        q = initial_conditions(ode).q,
        q̇ = VectorfieldVariable(initial_conditions(ode).q)
    )
    @test time(current(solstep)) == initial_conditions(ode).t + Δt
    @test time(previous(solstep)) == initial_conditions(ode).t

    # test for periodicity treatment

    ode_periodic = ODEProblem(functions(ode).v, timespan(ode), timestep(ode),
        initial_conditions(ode).q; invariants = invariants(ode),
        parameters = parameters(ode), periodicity = ([0, -Inf], [2π, +Inf]))

    solstep = SolutionStep(ode_periodic)

    @test solstep.q ≈ [initial_conditions(ode).q[1], initial_conditions(ode).q[2]] atol = 1E-14
    @test solstep.q̄ ≈ [0.0, 0.0] atol = 1E-14

    reset!(solstep, initialstate(ode).t + Δt)

    @test solstep.q ≈ [initial_conditions(ode).q[1], initial_conditions(ode).q[2]] atol = 1E-14
    @test solstep.q̄ ≈ [initial_conditions(ode).q[1], initial_conditions(ode).q[2]] atol = 1E-14

    update!(solstep, (q = [3π, 0.0],))

    @test solstep.q ≈ [initial_conditions(ode).q[1] + 3π, initial_conditions(ode).q[2]] atol = 1E-14
    @test solstep.q̄ ≈ [initial_conditions(ode).q[1], initial_conditions(ode).q[2]] atol = 1E-14

    enforce_periodicity!(solstep)

    @test solstep.q == [initial_conditions(ode).q[1] + π, initial_conditions(ode).q[2]]
    @test solstep.q̄ == [initial_conditions(ode).q[1] - 2π, initial_conditions(ode).q[2]]

    #     solstep = SolutionStep(ode)

    #     k = HarmonicOscillator.k
    #     ω = HarmonicOscillator.ω

    #     A = sqrt(solstep.q[2]^2 / k + solstep.q[1]^2)
    #     ϕ = asin(solstep.q[1] / A)

    #     @test solstep.t == initial_conditions(ode).t
    #     @test solstep.q == initial_conditions(ode).q

    #     @test solstep.t̄ ≈ - timestep(ode)
    #     @test solstep.q̄ ≈ [A * sin(- ω * timestep(ode) + ϕ), ω * A * cos(- ω * timestep(ode) + ϕ)]

end

@testset "$(rpad("PODE Solution Step",80))" begin
    solstep = SolutionStep(pode)

    @test hasproperty(solstep, :t)
    @test hasproperty(solstep, :q)
    @test hasproperty(solstep, :p)
    @test hasproperty(solstep, :t̄)
    @test hasproperty(solstep, :q̄)
    @test hasproperty(solstep, :p̄)
    @test hasproperty(solstep, :q̇)
    @test hasproperty(solstep, :ṗ)
    @test !hasproperty(solstep, :ṫ)

    # @test solstep == SolutionStep(initial_conditions(pode), parameters(pode))

    @test solstep.t == state(solstep)[0].t == state(solstep, 0).t == current(solstep).t
    @test solstep.q == state(solstep)[0].q == state(solstep, 0).q == current(solstep).q
    @test solstep.p == state(solstep)[0].p == state(solstep, 0).p == current(solstep).p

    @test solstep.t̄ == state(solstep)[1].t == state(solstep, 1).t == previous(solstep).t
    @test solstep.q̄ == state(solstep)[1].q == state(solstep, 1).q == previous(solstep).q
    @test solstep.p̄ == state(solstep)[1].p == state(solstep, 1).p == previous(solstep).p

    @test solstep.q == solution(solstep)[0].q == solution(solstep, 0).q
    @test solstep.p == solution(solstep)[0].p == solution(solstep, 0).p
    @test solstep.q̄ == solution(solstep)[1].q == solution(solstep, 1).q
    @test solstep.p̄ == solution(solstep)[1].p == solution(solstep, 1).p

    @test solstep.q̇ == vectorfield(solstep)[0].q == vectorfield(solstep, 0).q ==
          current(solstep).q̇
    @test solstep.ṗ == vectorfield(solstep)[0].p == vectorfield(solstep, 0).p ==
          current(solstep).ṗ
    @test solstep.q̇̄ == vectorfield(solstep)[1].q == vectorfield(solstep, 1).q ==
          previous(solstep).q̇
    @test solstep.ṗ̄ == vectorfield(solstep)[1].p == vectorfield(solstep, 1).p ==
          previous(solstep).ṗ

    @test solstep.t == initial_conditions(pode).t
    @test solstep.q == initial_conditions(pode).q
    @test solstep.p == initial_conditions(pode).p

    @test solstep.t̄ == zero(initial_conditions(pode).t)
    @test solstep.q̄ == zero(initial_conditions(pode).q)
    @test solstep.p̄ == zero(initial_conditions(pode).p)

    solstep.t = initial_conditions(pode).t
    solstep.q .= initial_conditions(pode).q
    solstep.p .= initial_conditions(pode).p

    solstep.t̄ = zero(initial_conditions(pode).t)
    solstep.q̄ .= zero(initial_conditions(pode).q)
    solstep.p̄ .= zero(initial_conditions(pode).p)

    @test state(current(solstep)) == (
        # t=initial_conditions(pode).t,
        q = initial_conditions(pode).q,
        p = initial_conditions(pode).p,
        q̇ = VectorfieldVariable(initial_conditions(pode).q),
        ṗ = VectorfieldVariable(initial_conditions(pode).p)
    )
    @test state(previous(solstep)) == (
        # t=zero(initial_conditions(pode).t),
        q = zero(initial_conditions(pode).q),
        p = zero(initial_conditions(pode).p),
        q̇ = VectorfieldVariable(initial_conditions(pode).q),
        ṗ = VectorfieldVariable(initial_conditions(pode).p)
    )
    @test time(current(solstep)) == initial_conditions(pode).t
    @test time(previous(solstep)) == initial_conditions(pode).t

    reset!(solstep, initialstate(pode).t + Δt)
    @test state(current(solstep)) == (
        # t=initial_conditions(pode).t + Δt,
        q = initial_conditions(pode).q,
        p = initial_conditions(pode).p,
        q̇ = VectorfieldVariable(initial_conditions(pode).q),
        ṗ = VectorfieldVariable(initial_conditions(pode).p)
    )
    @test state(previous(solstep)) == (
        # t=initial_conditions(pode).t,
        q = initial_conditions(pode).q,
        p = initial_conditions(pode).p,
        q̇ = VectorfieldVariable(initial_conditions(pode).q),
        ṗ = VectorfieldVariable(initial_conditions(pode).p)
    )
    @test time(current(solstep)) == initial_conditions(pode).t + Δt
    @test time(previous(solstep)) == initial_conditions(pode).t

    #     update!(solstep, Δq, Δp)
    #     @test solstep.t == t0  + Δt
    #     @test solstep.q == q0 .+ Δq
    #     @test solstep.p == p0 .+ Δp

    #     copy!(solstep, (t = t1, q = [2π], p = [2π]))
    #     @test solstep.t == t1
    #     @test solstep.q == [2π]
    #     @test solstep.p == [2π]

    #     cut_periodic_solution!(solstep, (q = [2π],))
    #     @test solstep.q == [0.]
    #     @test solstep.p == [2π]

    #     solstep = SolutionStep(pode)

    #     k = HarmonicOscillator.k
    #     ω = HarmonicOscillator.ω

    #     A = sqrt(solstep.p[1]^2 / k + solstep.q[1]^2)
    #     ϕ = asin(solstep.q[1] / A)

    #     @test solstep.t == initial_conditions(pode).t
    #     @test solstep.q == initial_conditions(pode).q
    #     @test solstep.p == initial_conditions(pode).p

    #     @test solstep.t̄ ≈ - timestep(pode)
    #     @test solstep.q̄ ≈ [A * sin(- ω * timestep(pode) + ϕ)]
    #     @test solstep.p̄ ≈ [ω * A * cos(- ω * timestep(pode) + ϕ)]

end

@testset "$(rpad("DAE Solution Step",80))" begin
    solstep = SolutionStep(dae)

    @test hasproperty(solstep, :t)
    @test hasproperty(solstep, :q)
    @test hasproperty(solstep, :λ)
    @test hasproperty(solstep, :t̄)
    @test hasproperty(solstep, :q̄)
    @test hasproperty(solstep, :λ̄)
    @test hasproperty(solstep, :q̇)
    @test !hasproperty(solstep, :ṫ)
    @test !hasproperty(solstep, :λ̇)
    @test !hasproperty(solstep, :μ̇)

    # @test solstep == SolutionStep(initial_conditions(ode), parameters(ode))

    @test solstep.t == state(solstep)[0].t == state(solstep, 0).t == current(solstep).t
    @test solstep.q == state(solstep)[0].q == state(solstep, 0).q == current(solstep).q
    @test solstep.λ == state(solstep)[0].λ == state(solstep, 0).λ == current(solstep).λ
    @test solstep.μ == state(solstep)[0].μ == state(solstep, 0).μ == current(solstep).μ

    @test solstep.t̄ == state(solstep)[1].t == state(solstep, 1).t == previous(solstep).t
    @test solstep.q̄ == state(solstep)[1].q == state(solstep, 1).q == previous(solstep).q
    @test solstep.λ̄ == state(solstep)[1].λ == state(solstep, 1).λ == previous(solstep).λ
    @test solstep.μ̄ == state(solstep)[1].μ == state(solstep, 1).μ == previous(solstep).μ

    @test solstep.q == solution(solstep)[0].q == solution(solstep, 0).q
    @test solstep.λ == solution(solstep)[0].λ == solution(solstep, 0).λ
    @test solstep.μ == solution(solstep)[0].μ == solution(solstep, 0).μ

    @test solstep.q̄ == solution(solstep)[1].q == solution(solstep, 1).q
    @test solstep.λ̄ == solution(solstep)[1].λ == solution(solstep, 1).λ
    @test solstep.μ̄ == solution(solstep)[1].μ == solution(solstep, 1).μ

    @test solstep.q̇ == vectorfield(solstep)[0].q == vectorfield(solstep, 0).q ==
          current(solstep).q̇
    @test solstep.q̇̄ == vectorfield(solstep)[1].q == vectorfield(solstep, 1).q ==
          previous(solstep).q̇

    @test solstep.t == initial_conditions(dae).t
    @test solstep.q == initial_conditions(dae).q
    @test solstep.λ == initial_conditions(dae).λ
    @test solstep.μ == initial_conditions(dae).μ

    @test solstep.t̄ == zero(initial_conditions(dae).t)
    @test solstep.q̄ == zero(initial_conditions(dae).q)
    @test solstep.λ̄ == zero(initial_conditions(dae).λ)
    @test solstep.μ̄ == zero(initial_conditions(dae).μ)

    solstep.t = initial_conditions(dae).t
    solstep.q .= initial_conditions(dae).q
    solstep.λ .= initial_conditions(dae).λ
    solstep.μ .= initial_conditions(dae).μ

    solstep.t̄ = zero(initial_conditions(dae).t)
    solstep.q̄ .= zero(initial_conditions(dae).q)
    solstep.λ̄ .= zero(initial_conditions(dae).λ)
    solstep.μ̄ .= zero(initial_conditions(dae).μ)

    @test state(current(solstep)) == (
        # t=initial_conditions(dae).t,
        q = initial_conditions(dae).q,
        λ = initial_conditions(dae).λ,
        μ = zero(initial_conditions(dae).μ),
        q̇ = VectorfieldVariable(initial_conditions(dae).q)
    )
    @test state(previous(solstep)) == (
        # t=zero(initial_conditions(dae).t),
        q = zero(initial_conditions(dae).q),
        λ = zero(initial_conditions(dae).λ),
        μ = zero(initial_conditions(dae).μ),
        q̇ = VectorfieldVariable(initial_conditions(dae).q)
    )
    @test time(current(solstep)) == initial_conditions(dae).t
    @test time(previous(solstep)) == initial_conditions(dae).t

    reset!(solstep, initialstate(dae).t + Δt)
    @test state(current(solstep)) == (
        # t=initial_conditions(dae).t + Δt,
        q = initial_conditions(dae).q,
        λ = initial_conditions(dae).λ,
        μ = zero(initial_conditions(dae).μ),
        q̇ = VectorfieldVariable(initial_conditions(dae).q)
    )
    @test state(previous(solstep)) == (
        # t=initial_conditions(dae).t,
        q = initial_conditions(dae).q,
        λ = initial_conditions(dae).λ,
        μ = zero(initial_conditions(dae).μ),
        q̇ = VectorfieldVariable(initial_conditions(dae).q)
    )
    @test time(current(solstep)) == initial_conditions(dae).t + Δt
    @test time(previous(solstep)) == initial_conditions(dae).t

    #     update!(solstep, Δx, AlgebraicVariable(λ1))
    #     @test solstep.t == t0  + Δt
    #     @test solstep.q == x0 .+ Δx
    #     @test solstep.λ == λ1
    #     @test solstep.μ == μ0

    #     update!(solstep, Δx, λ1, μ1)
    #     @test solstep.t == t0  + Δt
    #     @test solstep.q == x0 .+ Δx .+ Δx
    #     @test solstep.λ == λ1
    #     @test solstep.μ == μ1

    #     copy!(solstep, (t = t1, q = [-2π,2π], λ = λ1, μ = μ1))
    #     @test solstep.t == t1
    #     @test solstep.q == [-2π,2π]
    #     @test solstep.λ == λ1
    #     @test solstep.μ == μ1
    #     cut_periodic_solution!(solstep, (q = [2π, 0.],))
    #     @test solstep.q == [0., 2π]

    #     solstep = SolutionStep(dae)

    #     k = HarmonicOscillator.k
    #     ω = HarmonicOscillator.ω

    #     A = sqrt(solstep.q[2]^2 / k + solstep.q[1]^2)
    #     ϕ = asin(solstep.q[1] / A)

    #     @test solstep.t == initial_conditions(dae).t
    #     @test solstep.q == initial_conditions(dae).q

    #     @test solstep.t̄ ≈ - timestep(dae)
    #     @test solstep.q̄[1:2] ≈ [A * sin(- ω * timestep(dae) + ϕ), ω * A * cos(- ω * timestep(dae) + ϕ)]

end

# @testset "$(rpad("PDAE Solution Step",80))" begin

#     solstep = SolutionStepPDAE(t0, StateVariable(q0), StateVariable(p0), AlgebraicVariable(λ0), AlgebraicVariable(μ0), parameters(pdae))

#     @test solstep.t == solution(solstep).t[0] == current(solstep).t
#     @test solstep.q == solution(solstep).q[0] == current(solstep).q
#     @test solstep.p == solution(solstep).p[0] == current(solstep).p
#     @test solstep.λ == solution(solstep).λ[0] == current(solstep).λ
#     @test solstep.μ == solution(solstep).μ[0] == current(solstep).μ

#     @test solstep.t̄ == solution(solstep).t[1] == previous(solstep).t
#     @test solstep.q̄ == solution(solstep).q[1] == previous(solstep).q
#     @test solstep.p̄ == solution(solstep).p[1] == previous(solstep).p
#     @test solstep.λ̄ == solution(solstep).λ[1] == previous(solstep).λ
#     @test solstep.μ̄ == solution(solstep).μ[1] == previous(solstep).μ

#     solstep.t  = t0
#     solstep.q .= q0
#     solstep.p .= p0
#     solstep.λ .= λ0
#     solstep.μ .= μ0

#     solstep.t̄  = zero(t0)
#     solstep.q̄ .= zero(q0)
#     solstep.p̄ .= zero(p0)
#     solstep.λ̄ .= zero(λ0)
#     solstep.μ̄ .= zero(μ0)

#     @test current(solstep) == (t = t0, q = q0, p = p0, λ = λ0, μ = μ0)
#     @test previous(solstep) == (t = zero(t0), q = zero(q0), p = zero(p0), λ = zero(λ0), μ = zero(μ0))

#     reset!(solstep, t0 + Δt)
#     @test current(solstep) == (t = t0 + Δt, q = q0, p = p0, λ = λ0, μ = μ0)
#     @test previous(solstep) == (t = t0, q = q0, p = p0, λ = λ0, μ = μ0)

#     update!(solstep, Δq, Δp, λ1)
#     @test solstep.t == t0  + Δt
#     @test solstep.q == q0 .+ Δq
#     @test solstep.p == p0 .+ Δp
#     @test solstep.λ == λ1
#     @test solstep.μ == μ0

#     update!(solstep, Δq, Δp, λ1, μ1)
#     @test solstep.t == t0  + Δt
#     @test solstep.q == q0 .+ Δq .+ Δq
#     @test solstep.p == p0 .+ Δp .+ Δp
#     @test solstep.λ == λ1
#     @test solstep.μ == μ1

#     copy!(solstep, (t = t1, q = [2π], p = [2π], λ = λ1, μ = μ1))
#     @test solstep.t == t1
#     @test solstep.q == [2π]
#     @test solstep.p == [2π]
#     @test solstep.λ == λ1
#     cut_periodic_solution!(solstep, (q = [2π],))
#     @test solstep.q == [0.]
#     @test solstep.p == [2π]

#     solstep = SolutionStep(pdae)

#     k = HarmonicOscillator.k
#     ω = HarmonicOscillator.ω

#     A = sqrt(solstep.p[1]^2 / k + solstep.q[1]^2)
#     ϕ = asin(solstep.q[1] / A)

#     @test solstep.t == initial_conditions(pdae).t
#     @test solstep.q == initial_conditions(pdae).q
#     @test solstep.p == initial_conditions(pdae).p

#     @test solstep.t̄ ≈ - timestep(pdae)
#     @test solstep.q̄[1] ≈ A * sin(- ω * timestep(pdae) + ϕ)
#     @test solstep.p̄[1] ≈ ω * A * cos(- ω * timestep(pdae) + ϕ)

# end

# Create a simple equation type for testing
struct TestEquation <: GeometricEquation{Nothing, Nothing, Nothing} end

# Helper function to create a basic SolutionStep for testing
function create_test_solutionstep(; nhistory = 2)
    # Create initial conditions with both regular and periodic variables
    q_val = [1.0, 2.0, 3.0]
    p_val = [0.5, 1.5, 2.5]

    # Create periodic ranges for q (component 1 is periodic from 0 to 2π)
    q_range_min = [0.0, -Inf, -Inf]
    q_range_max = [2π, Inf, Inf]
    q_periodic = BitArray([true, false, false])

    # Create state variables
    t = TimeVariable(0.0)
    q = StateVariable(q_val, (q_range_min, q_range_max), q_periodic)
    p = StateVariable(p_val, (fill(-Inf, 3), fill(Inf, 3)), BitArray(fill(false, 3)))

    ics = State(t, (q = q, p = p))

    return SolutionStep{TestEquation}(ics, NullParameters(); nhistory = nhistory)
end

@testset "SolutionStep Update and Periodicity Functions" begin
    @testset "update! function" begin
        @testset "Basic functionality" begin
            solstep = create_test_solutionstep()

            # Store original values
            orig_t = copy(solstep.t)
            orig_q = copy(solstep.q)
            orig_p = copy(solstep.p)

            # Define increments
            Δt = 0.1
            Δq = [0.1, 0.2, 0.3]
            Δp = [0.05, 0.1, 0.15]

            # Apply reset
            reset!(solstep, orig_t + Δt)

            # Check that time value was updated correctly
            @test solstep.t ≈ orig_t + Δt

            # Apply update
            result = update!(solstep, (q = Δq, p = Δp))

            # Check that function returns the solution step
            @test result === solstep

            # Check that values were updated correctly
            @test solstep.q ≈ orig_q + Δq
            @test solstep.p ≈ orig_p + Δp

            # Check that history wasn't affected
            @test solution(solstep)[1][:q] ≈ orig_q
            @test solution(solstep)[1][:p] ≈ orig_p
        end

        @testset "Partial updates" begin
            solstep = create_test_solutionstep()

            orig_q = copy(solstep.q)
            orig_p = copy(solstep.p)

            # Update only q
            Δq = [0.1, 0.2, 0.3]
            update!(solstep, (q = Δq,))

            @test solstep.q ≈ orig_q + Δq
            @test solstep.p ≈ orig_p  # p should remain unchanged
        end

        @testset "Empty update" begin
            solstep = create_test_solutionstep()

            orig_q = copy(solstep.q)
            orig_p = copy(solstep.p)

            # Empty update should not change anything
            update!(solstep, NamedTuple())

            @test solstep.q ≈ orig_q
            @test solstep.p ≈ orig_p
        end

        @testset "Error conditions" begin
            solstep = create_test_solutionstep()

            # Test with invalid key
            @test_throws ArgumentError update!(solstep, (invalid_key = [1.0, 2.0],))

            # Test with subset of invalid keys
            @test_throws ArgumentError update!(solstep, (
                q = [0.1, 0.2, 0.3], invalid_key = [1.0, 2.0]))
        end
    end

    @testset "enforce_periodicity! functions" begin
        @testset "Non-periodic variables (no-op)" begin
            solstep = create_test_solutionstep()

            # Get a non-periodic variable (p has no periodic components)
            orig_p = copy(solstep.p)

            # This should do nothing
            enforce_periodicity!(solstep)

            @test solstep.p ≈ orig_p
        end

        @testset "Periodic variable enforcement" begin
            solstep = create_test_solutionstep()

            # Test with value below range
            @testset "Value below range" begin
                solstep = create_test_solutionstep()

                # Set first component (periodic) to below range
                solstep.q[1] = -0.5  # Below 0

                # Store history values
                hist_val = copy(solstep.q̄[1])

                enforce_periodicity!(solstep)

                # Should be adjusted by adding 2π
                @test solstep.q[1] ≈ -0.5 + 2π
                @test solstep.q̄[1] ≈ hist_val + 2π  # History should be adjusted too

                # Non-periodic components should be unchanged
                @test solstep.q[2] ≈ 2.0
                @test solstep.q[3] ≈ 3.0
            end

            @testset "Value above range" begin
                solstep = create_test_solutionstep()

                # Set first component (periodic) to above range
                solstep.q[1] = 7.0  # Above 2π ≈ 6.28

                # Store history values
                hist_val = copy(solstep.q̄[1])

                enforce_periodicity!(solstep)

                # Should be adjusted by subtracting 2π
                @test solstep.q[1] ≈ 7.0 - 2π
                @test solstep.q̄[1] ≈ hist_val - 2π  # History should be adjusted too
            end

            @testset "Multiple period adjustments" begin
                solstep = create_test_solutionstep()

                # Set value multiple periods outside range
                solstep.q[1] = -4π  # Two periods below

                enforce_periodicity!(solstep)

                # Should be adjusted by adding 4π to bring it into [0, 2π]
                @test solstep.q[1] ≈ -4π + 4π
                @test 0 ≤ solstep.q[1] ≤ 2π
            end

            @testset "Value already in range" begin
                solstep = create_test_solutionstep()

                # Set value within range
                original_val = π  # Within [0, 2π]
                solstep.q[1] = original_val

                enforce_periodicity!(solstep)

                # Should remain unchanged
                @test solstep.q[1] ≈ original_val
            end
        end

        @testset "Full solution step periodicity" begin
            solstep = create_test_solutionstep()

            # Set periodic component out of range
            solstep.q[1] = -0.5

            # Store original non-periodic values
            orig_q2 = copy(solstep.q[2])
            orig_q3 = copy(solstep.q[3])
            orig_p = copy(solstep.p)

            # Apply periodicity to entire solution step
            enforce_periodicity!(solstep)

            # Periodic component should be adjusted
            @test solstep.q[1] ≈ -0.5 + 2π

            # Non-periodic components should be unchanged
            @test solstep.q[2] ≈ orig_q2
            @test solstep.q[3] ≈ orig_q3
            @test solstep.p ≈ orig_p
        end

        @testset "StateVariableWithError periodicity" begin
            # Create a solution step with StateVariableWithError
            q_val = [1.0, 2.0, 3.0]
            q_range_min = [0.0, -Inf, -Inf]
            q_range_max = [2π, Inf, Inf]
            q_periodic = BitArray([true, false, false])

            q_state = StateVariable(q_val, (q_range_min, q_range_max), q_periodic)
            q_with_error = StateWithError(q_state)

            ics = State(TimeVariable(0.0), (q = q_with_error,))

            solstep = SolutionStep{TestEquation}(ics, NullParameters(); nhistory = 2)

            # Set periodic component out of range
            solstep.q[1] = -0.5

            enforce_periodicity!(solstep)

            # Should be adjusted for StateVariableWithError too
            @test solstep.q[1] ≈ -0.5 + 2π
        end

        @testset "Edge cases" begin
            solstep = create_test_solutionstep()

            @testset "Boundary values" begin
                # Test exact boundary values
                solstep.q[1] = 0.0  # At lower bound
                enforce_periodicity!(solstep)
                @test solstep.q[1] ≈ 0.0

                solstep.q[1] = 2π  # At upper bound
                enforce_periodicity!(solstep)
                @test solstep.q[1] ≈ 2π
            end

            @testset "Very small adjustments" begin
                # Test with value just slightly outside range
                solstep.q[1] = 2π + 1e-14
                enforce_periodicity!(solstep)
                @test 0 ≤ solstep.q[1] ≤ 2π

                solstep.q[1] = -1e-14
                enforce_periodicity!(solstep)
                @test 0 ≤ solstep.q[1] ≤ 2π
            end
        end
    end

    @testset "Integration tests" begin
        @testset "Update followed by periodicity enforcement" begin
            solstep = create_test_solutionstep()

            # Update with increment that takes periodic component out of range
            # Starting at q[1] = 1.0, add 6.0 to get 7.0 > 2π
            update!(solstep, (q = [6.0, 0.0, 0.0],))

            # Before periodicity enforcement
            @test solstep.q[1] ≈ 7.0

            # Enforce periodicity
            enforce_periodicity!(solstep)

            # After periodicity enforcement
            @test solstep.q[1] ≈ 7.0 - 2π
            @test 0 ≤ solstep.q[1] ≤ 2π
        end

        @testset "Multiple update and periodicity cycles" begin
            solstep = create_test_solutionstep()

            # Simulate multiple time steps with updates and periodicity
            for i in 1:5
                update!(solstep, (q = [0.0, 1.5, 0.0],))  # Add 1.5 to periodic component
                enforce_periodicity!(solstep)

                # Should always be in range
                @test 0 ≤ solstep.q[1] ≤ 2π
            end
        end
    end
end

# moves the first component of `q` by 3π, out of its range, and wraps it back
shift_and_wrap!(solstep) = (solstep.q[1] += 3π; enforce_periodicity!(solstep))

# The variables of a solution step differ in type, as the algebraic variables of an IODE or the
# multipliers of a DAE do, and `enforce_periodicity!` runs at every step.
@testset "enforce_periodicity! allocates nothing" begin
    @test min_allocated(collect, 1:4) > 0

    @testset "$(nameof(problem))" for problem in (odeproblem, podeproblem, hodeproblem,
        iodeproblem, lodeproblem, daeproblem, pdaeproblem, hdaeproblem, idaeproblem,
        ldaeproblem)
        @test min_allocated(enforce_periodicity!, SolutionStep(problem())) == 0
    end

    H = HarmonicOscillator
    ts = (0.0, 1.0)
    periodic_problems = (
        ODE = ODEProblem(H.oscillator_ode_v, ts, Δt, [0.5, 0.2];
            parameters = H.default_parameters, periodicity = ([0.0, -Inf], [2π, Inf])),
        IDAE = IDAEProblem(H.oscillator_iode_ϑ, H.oscillator_iode_f, H.oscillator_idae_u,
            H.oscillator_idae_g, H.oscillator_idae_ϕ, ts, Δt, [0.5], [0.2], [0.0];
            v̄ = H.oscillator_iode_v, parameters = H.default_parameters,
            periodicity = ([0.0], [2π])))
    @testset "$(name) with a wrap" for (name, prob) in pairs(periodic_problems)
        solstep = SolutionStep(prob)
        @test min_allocated(shift_and_wrap!, solstep) == 0
        # one warm-up plus five measured calls move q₁ = 0.5 by 18π and wrap it back by nine
        # periods (0.5 + π after each odd call); the sums run up to 4π + 0.5, hence the
        # absolute tolerance
        @test solstep.q[1] ≈ 0.5 atol = 8 * eps(4π)
    end
end

@testset "update! allocates nothing for a single variable" begin
    solstep = SolutionStep(odeproblem())
    Δ = (q = [0.1, 0.2],)
    @test min_allocated(update!, solstep, Δ) == 0
end

@testset "solutionstep is public and not exported" begin
    @test Base.ispublic(GeometricIntegratorsBase, :solutionstep)
    @test !Base.isexported(GeometricIntegratorsBase, :solutionstep)
end

struct DummyStepMethod <: GeometricMethod end
struct DummyStepDELEMethod <: GeometricIntegratorsBase.DELEMethod end

@testset "Poisson, metriplectic, and DELE vectorfield computation" begin
    S = [0.0 1.0; -1.0 0.0]
    G = [-0.4 0.0; 0.0 -0.4]
    H(t, q, p) = (p.k * q[1]^2 + q[2]^2 / p.m) / 2
    ∇H(g, t, q, p) = (g[1] = p.k * q[1]; g[2] = q[2] / p.m; nothing)
    Ent(t, q, p) = (q[1]^2 + q[2]^2) / 2
    ∇S(g, t, q, p) = (g[1] = q[1]; g[2] = q[2]; nothing)
    pars = (k = 0.7, m = 1.3)
    q_init = [0.5, 0.3]

    p_with = PoissonODEProblem(S, H, (0.0, 1.0), 0.1, q_init; ∇H, parameters = pars)
    p_noig = PoissonODEProblem(
        S, H, (0.0, 1.0), 0.1, q_init; v̄ = nothing, parameters = pars)
    m_with = MetriplecticODEProblem(
        S, G, H, Ent, (0.0, 1.0), 0.1, q_init; ∇H, ∇S, parameters = pars)
    m_noig = MetriplecticODEProblem(
        S, G, H, Ent, (0.0, 1.0), 0.1, q_init; v̄ = nothing, parameters = pars)

    @test typeof(SolutionStep(p_noig)) <: SolutionStep{PoissonODE}
    @test typeof(SolutionStep(m_noig)) <: SolutionStep{MetriplecticODE}
    @test hasinitialguess(p_with) && !hasinitialguess(p_noig)
    @test hasinitialguess(m_with) && !hasinitialguess(m_noig)

    # initialize! on !hasinitialguess problems clears non-zero and NaN sentinels in q̇
    for prob in (p_noig, m_noig), extrap in (MidpointExtrapolation(), EulerExtrapolation())

        solstep = SolutionStep(prob; nhistory = 2)
        state(solstep, 1).q̇ .= [7.0, -3.0]
        state(solstep, 2).q̇ .= [NaN, -Inf]
        GeometricIntegratorsBase.initialize!(solstep, prob, extrap)
        for i in 1:2
            @test state(solstep, i).q == q_init
            @test all(iszero, state(solstep, i).q̇)
        end
    end

    # solutionstep on !hasinitialguess problems succeeds and zero-fills q̇ at step 0 and history
    for prob in (p_noig, m_noig)
        int = GeometricIntegrator(prob, DummyStepMethod())
        init_state = State(TimeVariable(0.0),
            (q = StateVariable(copy(q_init)), q̇ = VectorfieldVariable([NaN, 5.0])))
        solstep = GeometricIntegratorsBase.solutionstep(int, init_state)
        @test solstep.q == q_init
        @test all(iszero, state(solstep, 0).q̇)
        @test all(iszero, state(solstep, 1).q̇)
        @test all(iszero, state(solstep, 2).q̇)
    end

    # solutionstep on hasinitialguess problems computes the non-zero vector field
    for (prob, expected_v) in (
        (p_with, [q_init[2] / pars.m, -pars.k * q_init[1]]),
        (m_with,
        [q_init[2] / pars.m - 0.4 * q_init[1], -pars.k * q_init[1] - 0.4 * q_init[2]]))
        int = GeometricIntegrator(prob, DummyStepMethod())
        init_state = State(TimeVariable(0.0),
            (q = StateVariable(copy(q_init)), q̇ = VectorfieldVariable([NaN, NaN])))
        solstep = GeometricIntegratorsBase.solutionstep(int, init_state)
        @test isapprox(solstep.q̇, expected_v; rtol = 8 * eps(Float64))
    end

    # DELEProblem has hasinitialguess == false yet populates q̇ via finite difference
    dele = deleproblem_midpoint()
    @test !hasinitialguess(dele)
    expected_dele_q̇ = (initial_conditions(dele).q .- initial_conditions(dele).q̄) ./
                      timestep(dele)
    @test !all(iszero, expected_dele_q̇)

    dele_solstep = SolutionStep(dele)
    state(dele_solstep, 0).q̇ .= [NaN]
    GeometricIntegratorsBase._compute_vectorfields!(state(dele_solstep, 0), dele)
    @test isapprox(state(dele_solstep, 0).q̇, expected_dele_q̇; rtol = 8 * eps(Float64))

    dele_int = GeometricIntegrator(dele, DummyStepDELEMethod())
    dele_step = GeometricIntegratorsBase.solutionstep(dele_int, initialstate(dele))
    @test isapprox(state(dele_step, 0).q̇, expected_dele_q̇; rtol = 8 * eps(Float64))

    # _compute_vectorfields! allocates zero bytes on both branches and on DELEProblem
    p_with_v = PoissonODEProblem(S, H, (0.0, 1.0), 0.1, q_init;
        v = (v, t, q, p) -> (v[1] = q[2] / p.m; v[2] = -p.k * q[1]; nothing),
        parameters = pars)
    for prob in (p_noig, m_noig, p_with_v, ode, dele)
        st = state(SolutionStep(prob), 0)
        @test min_allocated(GeometricIntegratorsBase._compute_vectorfields!, st, prob) == 0
    end
end

struct OptOutStepMethod <: GeometricMethod end
GeometricIntegratorsBase.needs_vectorfields(::OptOutStepMethod) = false
GeometricIntegratorsBase.default_extrapolation(::OptOutStepMethod) = NoExtrapolation()

@testset "The solution step of a method that needs no vector fields" begin
    calls = Ref(0)
    v(v, t, q, params) = (calls[] += 1; v[1] = 1 + q[1]; nothing)
    prob = ODEProblem(v, (0.0, 1.0), 0.1, [0.5])
    int = GeometricIntegrator(prob, OptOutStepMethod())
    init_state = State(TimeVariable(0.0),
        (q = StateVariable([0.5]), q̇ = VectorfieldVariable([NaN])))

    solstep = GeometricIntegratorsBase.solutionstep(int, init_state)
    @test calls[] == 0
    for i in 0:2
        @test state(solstep, i).q == [0.5]
        @test all(iszero, state(solstep, i).q̇)
    end

    # an extrapolation that the caller asks for runs, and the vector fields stay zero
    solstep = GeometricIntegratorsBase.solutionstep(int, init_state;
        extrap = MidpointExtrapolation())
    @test calls[] > 0
    @test state(solstep, 2).q[1] < state(solstep, 1).q[1] < 0.5
    @test all(i -> all(iszero, state(solstep, i).q̇), 0:2)

    # `initialize!` clears the vector fields of the history with `compute_vf = false`, and
    # evaluates them by default
    foreach(i -> state(solstep, i).q̇ .= NaN, 0:2)
    calls[] = 0
    GeometricIntegratorsBase.initialize!(solstep, prob, NoExtrapolation(); compute_vf = false)
    @test calls[] == 0
    @test all(i -> all(iszero, state(solstep, i).q̇), 1:2)
    GeometricIntegratorsBase.initialize!(solstep, prob, NoExtrapolation())
    @test calls[] == 2
    @test all(i -> state(solstep, i).q̇ == [1.5], 1:2)

    # the solution step of a `DELEProblem` takes the same path
    dele = deleproblem_midpoint()
    dele_step = GeometricIntegratorsBase.solutionstep(
        GeometricIntegrator(dele, OptOutStepMethod()), initialstate(dele))
    @test all(iszero, state(dele_step, 0).q̇)
    @test state(dele_step, 1).q == initial_conditions(dele).q̄

    @testset "_zero_vectorfields! allocates nothing in $(T)" for T in (Float64, Float32)
        st = state(SolutionStep(ODEProblem(v, (zero(T), one(T)), T(0.1), [T(0.5)])), 0)
        st.q̇ .= NaN
        @test min_allocated(GeometricIntegratorsBase._zero_vectorfields!, st) == 0
        @test st.q̇ == [zero(T)]
    end
end
