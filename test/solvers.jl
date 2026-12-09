using GeometricIntegratorsBase
using GeometricEquations
using GeometricSolutions
using Test

import GeometricBase
import GeometricSolvers
import FiniteDiff

using ADTypes: AutoFiniteDiff, AutoForwardDiff
using GeometricIntegratorsBase: default_options, default_solver, nlsolution, solutionstep,
                                solve_step!, solver, step_outcome, timestep, withoutsolver

include("helpers/harmonic_oscillator.jl")
using .HarmonicOscillator
include("helpers/nonlinear.jl")
using .NonlinearProblems

const GS = GeometricSolvers
const WARN = Base.CoreLogging.Warn

# the largest difference in q between two solutions, over every time step
maxdiff(a, b) = maximum(maximum(abs.(a.q[n] .- b.q[n])) for n in eachindex(a.t))

# the messages of the records at Warn or above
warnings(logs) = [string(l.message) for l in logs if l.level >= WARN]

# the exception that `f()` throws, or `nothing`
thrown(f) =
    try
        f()
        nothing
    catch e
        e
    end

# the bytes of the second of two calls, through a function barrier
allocations(f::F, args::A) where {F, A} = (f(args...); @allocated f(args...))

const SOLVERS = [
    "Newton()" => GS.Newton(),
    "Newton(; jacobian = AutoForwardDiff())" => GS.Newton(; jacobian = AutoForwardDiff()),
    "Newton(; jacobian = AutoFiniteDiff())" => GS.Newton(; jacobian = AutoFiniteDiff()),
    "Fallback(Anderson(4), Newton())" => GS.Fallback(GS.Anderson(4), GS.Newton()),
    "LeftPreconditioned(Picard(; damping = 0.5), Newton())" =>
        GS.LeftPreconditioned(GS.Picard(; damping = 0.5), GS.Newton())
]

# Agreement with the default solver, `Newton()`. With the default `f_reltol = 0`, the residual test
# of each of the five solvers is the sized `f_abstol` alone. The two with an exact Jacobian take the
# bound 1e-12.
# The other three (`AutoFiniteDiff`, `Fallback`, `LeftPreconditioned`) end each step with `SUCCESS`
# at a residual norm of at most 1.8e-15, and differ from `Newton()` by at most 1.1e-15 in `q`; their
# bound of 1e-8 is looser than that.
const TOL = Dict("Newton()" => 1e-12, "Newton(; jacobian = AutoForwardDiff())" => 1e-12,
    "Newton(; jacobian = AutoFiniteDiff())" => 1e-8, "Fallback(Anderson(4), Newton())" =>
        1e-8,
    "LeftPreconditioned(Picard(; damping = 0.5), Newton())" => 1e-8)

const PAIRS = [
    ("ImplicitEuler, ODE", ImplicitEuler(), odeproblem),
    ("ImplicitMidpoint, ODE", ImplicitMidpoint(), odeproblem),
    ("ImplicitMidpoint, PODE", ImplicitMidpoint(), podeproblem),
    ("ImplicitMidpoint, IODE", ImplicitMidpoint(), iodeproblem),
    ("CrankNicolson, ODE", CrankNicolson(), odeproblem),
    ("CrankNicolson, PODE", CrankNicolson(), podeproblem),
    ("CrankNicolson, IODE", CrankNicolson(), iodeproblem)
]

@testset "The solver-free view" begin
    for (pname, m, mkprob) in PAIRS, (sname, s) in SOLVERS

        int = GeometricIntegrator(mkprob(), m; solver = s)
        v = withoutsolver(int)
        @test v isa GeometricIntegrator
        @test solver(v) === nothing
        @test typeof(v).parameters[4] === Nothing
        @test v.problem === int.problem
        @test v.method === int.method
        @test v.caches === int.caches
        @test v.iguess === int.iguess
    end
    @test Base.ispublic(GeometricIntegratorsBase, :withoutsolver)
    @test !Base.isexported(GeometricIntegratorsBase, :withoutsolver)
end

@testset "The typed solver of $pname with $sname" for (pname, m, mkprob) in PAIRS,
    (sname, s) in SOLVERS

    prob = mkprob()
    int = GeometricIntegrator(prob, m; solver = s)
    ST = fieldtype(typeof(int), :solver)
    @test isconcretetype(ST)
    @test ST <: GS.NonlinearSolver
    @test typeof(int).parameters[4] === ST
    @test fieldnames(typeof(int)) == (:problem, :method, :caches, :solver, :iguess)

    sol = @test_logs min_level=WARN integrate(int)
    @test sol.q[end] != sol.q[0]
    @test maxdiff(sol, integrate(prob, m)) <= TOL[sname]

    # the step allocates nothing: 2N steps take the bytes of N steps. The 16 B of slack is the
    # quantum by which Windows rounds the figures; 16 B per step over the N extra steps is 800 B.
    # The control shows that the helper sees an allocation.
    N = 50
    @test allocations(collect, (1:N,)) > 0
    Δt = timestep(prob)
    lprob = mkprob(; timespan = (0.0, 2N * Δt), timestep = Δt)
    lint = GeometricIntegrator(lprob, m; solver = s)
    lsol = GeometricSolution(lprob)
    b1 = allocations(integrate!, (lsol, lint, 1, N))
    b2 = allocations(integrate!, (lsol, lint, 1, 2N))
    @test abs(b2 - b1) <= 16
end

@testset "The status of a step is inferred in $T" for T in (Float64, Float32)
    for (pname, m, mkprob) in PAIRS
        prob = mkprob === odeproblem ? odeproblem(T.(HarmonicOscillator.x₀)) :
               mkprob === podeproblem ?
               podeproblem(T.(HarmonicOscillator.q₀), T.(HarmonicOscillator.p₀)) :
               iodeproblem(T.(HarmonicOscillator.q₀), T.(HarmonicOscillator.p₀))
        int = GeometricIntegrator(prob, m)
        solstep = solutionstep(int, GeometricSolution(prob)[0])
        @test Base.return_types(integrate!, (typeof(solstep), typeof(int))) ==
              [GS.SolverStatus{T}]
        st = @inferred integrate!(solstep, int)
        @test st isa GS.SolverStatus{T}
        @test st.code == GS.SUCCESS
        @test eltype(current(solstep).q) === T
    end
end

# The oscillator is linear, x′ = A x, so a step of each method has a closed form: implicit Euler
# maps x to (1 - hA)⁻¹ x, the midpoint rule and Crank–Nicolson map it to
# (1 - hA/2)⁻¹ (1 + hA/2) x.
# A step in `Float64` arithmetic misses this by about eps(Float64), far above the bound.
@testset "A BigFloat problem integrates with the default solver of $(nameof(typeof(m)))" for (
    m, step) in (
    (ImplicitEuler(), (A, h) -> inv(one(A) - h * A)),
    (ImplicitMidpoint(), (A, h) -> inv(one(A) - h * A / 2) * (one(A) + h * A / 2)),
    (CrankNicolson(), (A, h) -> inv(one(A) - h * A / 2) * (one(A) + h * A / 2)))
    h = big(0.1)
    prob = odeproblem(BigFloat.(HarmonicOscillator.x₀); timestep = h,
        timespan = (big(0.0), big(1.0)))
    @test default_solver(m) isa GS.Newton
    sol = @test_logs min_level=WARN integrate(prob, m)
    @test eltype(sol.q[end]) === BigFloat
    @test sol.q[end] != sol.q[0]

    k = BigFloat(HarmonicOscillator.k)
    S = step(BigFloat[0 1; -k 0], h)
    x = BigFloat.(HarmonicOscillator.x₀)
    for n in 1:ntime(sol)
        x = S * x
        @test maximum(abs.(sol.q[n] .- x)) <= 1000 * eps(BigFloat)
    end
end

@testset "An integrator without a solver returns no status" begin
    int = GeometricIntegrator(odeproblem(), ExplicitEuler())
    solstep = solutionstep(int, GeometricSolution(odeproblem())[0])
    @test integrate!(solstep, int) === nothing
end

@testset "The step solve" begin
    prob = odeproblem()
    int = GeometricIntegrator(prob, ImplicitMidpoint())
    solstep = solutionstep(int, GeometricSolution(prob)[0])
    x = copy(nlsolution(int))
    st = solve_step!(int, current(solstep), parameters(solstep))
    @test st isa GS.SolverStatus{Float64}
    @test st.code == GS.SUCCESS
    @test nlsolution(int) != x

    # parameters of another type than the problem's are refused by GeometricSolvers
    wrong = map(v -> 1, parameters(solstep))
    @test thrown(() -> solve_step!(int, current(solstep), wrong)) isa ArgumentError

    # Float32 in, Float32 out
    lin32_v(v, t, q, params) = (v .= -q; nothing)
    prob32 = ODEProblem(lin32_v, (0.0f0, 1.0f0), 0.1f0, Float32[1, 0.5])
    int32 = GeometricIntegrator(prob32, ImplicitMidpoint())
    sol32 = integrate(int32)
    @test eltype(sol32.q[end]) === Float32
    @test all(isfinite, sol32.q[end])
    @test sol32.q[end] != sol32.q[0]
    solstep32 = solutionstep(int32, GeometricSolution(prob32)[0])
    @test solve_step!(int32, current(solstep32), parameters(solstep32)) isa
          GS.SolverStatus{Float32}

    @test Base.ispublic(GeometricIntegratorsBase, :solve_step!)
    @test !Base.isexported(GeometricIntegratorsBase, :solve_step!)
end

@testset "The defaults" begin
    for m in (ImplicitEuler(), ImplicitMidpoint(), CrankNicolson())
        @test default_solver(m) isa GS.Newton
    end
    @test default_solver(ExplicitEuler()) === nothing
    @test solver(GeometricIntegrator(odeproblem(), ExplicitEuler())) === nothing

    for m in (ExplicitEuler(), ImplicitEuler(), ImplicitMidpoint(), CrankNicolson())
        @test !any(v -> v.f === :default_solver, GeometricBase.interface_violations(m))
    end

    @test default_options(ImplicitMidpoint(), odeproblem()) ==
          (min_iterations = 1, f_abstol = 8eps(Float64), f_reltol = 0.0)

    # `f_abstol` scales with the size of the system, from a floor of 8
    lin10_v(v, t, q, params) = (v .= -0.5 .* q; nothing)
    ode10 = ODEProblem(lin10_v, (0.0, 1.0), 0.1, collect(range(0.1, 1.0; length = 10)))
    opt2 = solver(GeometricIntegrator(odeproblem(), ImplicitMidpoint())).options
    opt10 = solver(GeometricIntegrator(ode10, ImplicitMidpoint())).options
    opt32 = solver(GeometricIntegrator(
        odeproblem(Float32.(HarmonicOscillator.x₀)), ImplicitMidpoint())).options
    @test opt2 isa GS.Options{Float64}
    @test opt2.f_abstol == 8eps(Float64)
    @test opt2.min_iterations == 1
    @test opt10.f_abstol == 10eps(Float64)
    @test opt32 isa GS.Options{Float32}
    @test opt32.f_abstol == 8eps(Float32)

    # a key that GeometricSolvers shares passes unchanged; a key not passed keeps the
    # value of default_options, so f_reltol stays 0
    opt = solver(GeometricIntegrator(odeproblem(), ImplicitMidpoint();
        f_abstol = 0.0, max_iterations = 7, max_stalls = 3)).options
    @test opt.f_abstol == 0
    @test opt.max_iterations == 7
    @test opt.max_stalls == 3
    @test opt.min_iterations == 1
    @test opt.f_reltol == 0
end

@testset "The default f_reltol" begin
    problems = (
        Float32 => odeproblem(Float32.(HarmonicOscillator.x₀)),
        Float64 => odeproblem(),
        BigFloat => odeproblem(BigFloat.(HarmonicOscillator.x₀); timestep = big(0.1),
            timespan = (big(0.0), big(1.0))))

    for (T, prob) in problems
        # `default_options` itself, since the solver converts its options to `T`
        r = get(default_options(ImplicitMidpoint(), prob), :f_reltol, nothing)
        @test typeof(r) === T
        @test iszero(r)

        opt = solver(GeometricIntegrator(prob, ImplicitMidpoint())).options
        @test opt isa GS.Options{T}
        @test iszero(opt.f_reltol)

        # the caller's `f_reltol` wins over the default
        opt = solver(GeometricIntegrator(prob, ImplicitMidpoint(); f_reltol = 1e-3)).options
        @test opt.f_reltol == T(1e-3)
        @test typeof(opt.f_reltol) === T
    end
end

# the messages the constructor refuses with, taken from one call each
function refusal(f)
    (e = thrown(f); e isa Exception ? (typeof(e), sprint(showerror, e)) : (nothing, ""))
end

@testset "Refused solvers" begin
    prob = odeproblem()
    for s in (1, GS.SVDFactorization(), GS.Newton, GeometricBase.NoSolver())
        E, msg = refusal(() -> GeometricIntegrator(prob, ImplicitMidpoint(); solver = s))
        @test E === ArgumentError
        @test startswith(msg,
            "ArgumentError: solver = $(repr(s)) is refused: an integrator takes nothing or a GeometricSolvers.NonlinearMethod")
    end
    E, msg = refusal(() -> GeometricIntegrator(prob, ImplicitMidpoint(); solver = nothing))
    @test E === ArgumentError
    @test msg ==
          "ArgumentError: ImplicitMidpoint solves a nonlinear system; solver = nothing is refused"
    E, msg = refusal(() -> GeometricIntegrator(prob, ExplicitEuler(); solver = GS.Newton()))
    @test E === ArgumentError
    @test startswith(msg, "ArgumentError: ExplicitEuler does not support problems of type ")

    # an integrator without a solver whose method has no step for the problem reaches the
    # generic step, which refuses it rather than calling a solver that is `nothing`
    E, msg = refusal(() -> integrate(GeometricIntegrator(podeproblem(), ExplicitEuler())))
    @test E === ArgumentError
    @test msg == "ArgumentError: ExplicitEuler does not support problems of type PODE."

    # an explicit method takes `nothing`, and ignores options
    @test solver(GeometricIntegrator(prob, ExplicitEuler(); solver = nothing)) === nothing
    @test solver(GeometricIntegrator(prob, ExplicitEuler(); f_stall_window = 50)) ===
          nothing
end

# each option of SimpleSolvers 0.14 that GeometricSolvers does not share, a value for it, and the
# token of its replacement that the message names
const REMOVED = [
    (:linesearch, nothing, "globalization = Backtracking()"),
    (:linesearch_max_iterations, 10, "Backtracking(; maxiter)"),
    (:linear_solver_method, nothing, "linsolve = LUFactorization()"),
    (:jacobian, nothing, "jacobian = AutoForwardDiff()"),
    (:regularization_factor, 1e-8, "globalization = LevenbergMarquardt()"),
    (:f_stall_window, 50, "max_stalls"),
    (:f_stall_factor, 1.0, "max_stalls"),
    (:dogleg_radius_initial, 1.0, "globalization = DogLeg(; radius)"),
    (:dogleg_radius_shrink, 0.5, "no counterpart"),
    (:dogleg_radius_expand, 2.0, "no counterpart"),
    (:dogleg_radius_max, 10.0, "no counterpart"),
    (:verbosity, 0, "no counterpart"),
    (:warn_iterations, 10, "no counterpart"),
    (:show_trace, false, "no counterpart"),
    (:store_trace, false, "no counterpart"),
    (:extended_trace, false, "no counterpart"),
    (:show_every, 1, "no counterpart"),
    (:x_suctol, 0.0, "no counterpart"),
    (:f_suctol, 0.0, "no counterpart"),
    (:f_mindec, 0.0, "no counterpart"),
    (:f_abstol_break, Inf, "no counterpart"),
    (:allow_f_increases, true, "no counterpart"),
    (:nan_max_iterations, 10, "no counterpart"),
    (:nan_factor, 0.5, "no counterpart")
]

@testset "Refused options" begin
    prob = odeproblem()
    @test length(REMOVED) == 24
    for (k, v, token) in REMOVED
        E, msg = refusal(() -> GeometricIntegrator(prob, ImplicitMidpoint(); k => v))
        @test E === ArgumentError
        @test startswith(msg,
            "ArgumentError: $(k) is a SimpleSolvers option, removed in GeometricIntegratorsBase 0.8; ")
        @test occursin(token, msg)
    end
    @test thrown(() -> GeometricIntegrator(prob, ImplicitMidpoint(); no_such_option = 1)) isa
          MethodError
    for a in (-1.0, NaN, missing)
        E, msg = refusal(() -> GeometricIntegrator(prob, ImplicitMidpoint(); f_abstol = a))
        @test E === ArgumentError
        @test startswith(msg, "ArgumentError: f_abstol = $(a) is refused: ")
    end
end

@testset "A failed step ends the run" begin
    lin_v(v, t, q, params) = (v[1] = -q[1]; nothing)
    nan_v(v, t, q, params) = (v[1] = t > 0.22 ? NaN : -q[1]; nothing)
    for m in (ImplicitEuler(), ImplicitMidpoint())
        nanprob = ODEProblem(nan_v, (0.0, 0.5), 0.1, [1.0])
        logs, nansol = Test.collect_test_logs(() -> integrate(nanprob, m); min_level = WARN)
        w = warnings(logs)
        @test length(w) == 1
        @test occursin(
            r"^Nonlinear solver failed at timestep n=3: GeometricSolvers returned NONFINITE after \d+ iterations, with residual norm ",
            w[1])
        @test occursin(
            "The solution is valid up to n=2; entries from n=3 on were not updated by this run.",
            w[1])
        linsol = integrate(ODEProblem(lin_v, (0.0, 0.5), 0.1, [1.0]), m)
        @test all(n -> nansol.q[n] == linsol.q[n], 0:2)
        @test linsol.q[2] != linsol.q[0]
        # the steps from the failure on were never computed
        @test all(n -> all(iszero, nansol.q[n]), 3:5)
    end

    # the residual k (q̄ + c Δt x) - x has the Jacobian k c Δt - 1 = 0: c = 1 for implicit Euler,
    # c = 1/2 for the midpoint rule
    for (m, k) in ((ImplicitEuler(), 10), (ImplicitMidpoint(), 20))
        sing_v(v, t, q, params) = (v[1] = k * q[1]; nothing)
        singprob = ODEProblem(sing_v, (0.0, 0.5), 0.1, [1.0])
        logs, singsol = Test.collect_test_logs(() -> integrate(singprob, m); min_level = WARN)
        w = warnings(logs)
        @test length(w) == 1
        @test occursin(
            r"^Nonlinear solver failed at timestep n=1: GeometricSolvers returned SINGULAR after ",
            w[1])
        @test occursin("The solution is valid up to n=0;", w[1])
        @test all(n -> all(iszero, singsol.q[n]), 1:5)
    end

    # a failed step is not post-processed: `enforce_periodicity!` would never move the `Inf` of
    # the failed state into the period
    inf_v(v, t, q, params) = (v[1] = q[1] > 0.35 ? Inf : 1.0; nothing)
    for m in (ImplicitEuler(), CrankNicolson())
        infprob = ODEProblem(inf_v, (0.0, 1.0), 0.1, [0.0]; periodicity = ([0.0], [2π]))
        logs, infsol = Test.collect_test_logs(() -> integrate(infprob, m); min_level = WARN)
        w = warnings(logs)
        @test length(w) == 1
        @test occursin(
            r"^Nonlinear solver failed at timestep n=4: GeometricSolvers returned NONFINITE after ",
            w[1])
        @test all(n -> isapprox(infsol.q[n][1], n / 10; rtol = 8eps()), 1:3)
        @test all(n -> all(iszero, infsol.q[n]), 4:10)
    end
end

# the time steps of the warnings of a run that name `code`
function warned_steps(w, code)
    [parse(Int, match(r"at timestep n=(\d+)", s)[1])
     for s in w if occursin("GeometricSolvers returned $(code) at timestep", s)]
end

@testset "The warnings back off" begin
    nlprob = nonlinear_pode_odeproblem()
    int = GeometricIntegrator(nlprob, ImplicitMidpoint();
        max_iterations = 1, f_abstol = 0.0, f_reltol = 0.0)
    @test ntime(GeometricSolution(nlprob)) == 10
    # the back-off counts per run: a second run of the same integrator warns again
    for run in 1:2
        logs, sol = Test.collect_test_logs(() -> integrate(int); min_level = WARN)
        w = warnings(logs)
        @test length(w) == 4
        @test warned_steps(w, "MAXITERS") == [1, 2, 4, 8]
        @test occursin(r"after 1 iterations, with residual norm ", w[1])
        # the run goes on to the last step
        @test sol.q[10] != sol.q[9]
    end

    # one Newton iteration solves the step at t = 0.3, where the field is linear, and no other:
    # the converging step does not count
    mix_v(v, t, q, params) = (v[1] = abs(t - 0.3) < 0.05 ? -q[1] : -q[1]^2; nothing)
    prob = ODEProblem(mix_v, (0.0, 1.0), 0.1, [1.0])
    logs, _ = Test.collect_test_logs(min_level = WARN) do
        integrate(prob, ImplicitEuler(); max_iterations = 1)
    end
    @test warned_steps(warnings(logs), "MAXITERS") == [1, 2, 5, 9]

    # v = 20 + q² has no root under implicit Euler, so the backtracking line search fails at every
    # step but the fourth, which stalls; the back-off counts both codes together
    noroot_v(v, t, q, params) = (v[1] = 20 + q[1]^2; nothing)
    prob = ODEProblem(noroot_v, (0.0, 1.0), 0.1, [1.0])
    logs, _ = Test.collect_test_logs(min_level = WARN) do
        integrate(prob, ImplicitEuler(); solver = GS.Newton(;
            globalization = GS.Backtracking()))
    end
    w = warnings(logs)
    @test length(w) == 4
    @test warned_steps(w, "LINESEARCH_FAILED") == [1, 2, 8]
    @test warned_steps(w, "STALLED") == [4]

    # a converging run is silent
    @test_logs min_level=WARN integrate(odeproblem(), ImplicitMidpoint())
end

@testset "The outcome of each code" begin
    int = GeometricIntegrator(odeproblem(), ImplicitMidpoint())
    solstep = solutionstep(int, GeometricSolution(odeproblem())[0])
    st = integrate!(solstep, int)
    with_code(c) = GS.SolverStatus(c, (getfield(st, k)
    for k in 2:fieldcount(typeof(st)))...)

    for on_failure in (:warn, :error)
        @test (@test_logs step_outcome(st, 5, 0, on_failure)) == (false, 0)
        @test (@test_logs step_outcome(nothing, 5, 3, on_failure)) == (false, 3)
        # a code that no step solve returns is refused at every value of `on_failure`, with no
        # warning
        @test_logs @test_throws r"^GeometricSolvers returned NOBRACKET at timestep n=5" step_outcome(
            with_code(GS.NOBRACKET), 5, 0, on_failure)
    end
    for c in (GS.NONFINITE, GS.SINGULAR)
        @test (@test_logs (:warn,
            Regex("^Nonlinear solver failed at timestep n=5: GeometricSolvers returned $(c) after ")) step_outcome(
            with_code(c), 5, 0, :warn)) == (true, 0)
        # under `:error` the loop throws the text, so this function stops the run silently
        @test (@test_logs step_outcome(with_code(c), 5, 0, :error)) == (true, 0)
    end
    for c in (GS.MAXITERS, GS.STALLED, GS.LINESEARCH_FAILED)
        @test (@test_logs (
            :warn, Regex("GeometricSolvers returned $(c) at timestep n=5")) step_outcome(
            with_code(c), 5, 0, :warn)) == (false, 1)
        @test (@test_logs (
            :warn, Regex("GeometricSolvers returned $(c) at timestep n=6")) step_outcome(
            with_code(c), 6, 1, :warn)) == (false, 2)
        @test (@test_logs step_outcome(with_code(c), 7, 2, :warn)) == (false, 3)
        @test (@test_logs (
            :warn, Regex("GeometricSolvers returned $(c) at timestep n=8")) step_outcome(
            with_code(c), 8, 3, :warn)) == (false, 4)
        @test (@test_logs step_outcome(with_code(c), 5, 0, :error)) == (true, 1)
    end
end
