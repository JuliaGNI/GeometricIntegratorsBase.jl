using GeometricIntegratorsBase
using GeometricEquations
using GeometricSolutions
using Test

import GeometricSolvers

using GeometricIntegratorsBase.OffsetArrays: OffsetVector

include("helpers/harmonic_oscillator.jl")
using .HarmonicOscillator
include("helpers/nonlinear.jl")
using .NonlinearProblems

const GS = GeometricSolvers
const RC = GeometricSolutions.ReturnCode
const WARN = Base.CoreLogging.Warn

# the messages of the records at Warn or above, and the time steps they name
warnings(logs) = [string(l.message) for l in logs if l.level >= WARN]
warned_at(w) = [parse(Int, match(r"at timestep n=(\d+)", s)[1]) for s in w]

# the exception that `f()` throws, or `nothing`
thrown(f) =
    try
        f()
        nothing
    catch e
        e
    end

# the message of an exception as `showerror` prints it
message(e) = e === nothing ? "" : sprint(showerror, e)

# a status that no solve returns: it marks the entries of a record that a run must not write
function sentinel(::Type{R}) where {R}
    GS.SolverStatus{R}(GS.STALLED, Int16(-7), Int32(-7), R(-7),
        R(-7), Int32(-7), true, true, Int16(-7), Int32(-7), R(-7), R(-7), R(-7), true, true)
end
sentinels(n, R = Float64) = fill(sentinel(R), n)
written(r) = [x for x in r if x !== sentinel(eltype(r).parameters[1])]

function counts(s)
    (s.naccept, s.nnonliniter, s.nnonlinconvfail, s.nmaxiters, s.nstalled,
        s.nlinesearchfail, s.nsingular, s.nnonfinite, s.nresidual)
end
same_stats(a, b) = counts(a) == counts(b) && isequal(a.maxfnorm, b.maxfnorm)

nan_v(v, t, q, params) = (v[1] = t > 0.22 ? NaN : -q[1]; nothing)
nanprob() = ODEProblem(nan_v, (0.0, 0.5), 0.1, [1.0])
function singprob(k)
    ODEProblem((v, t, q, params) -> (v[1] = k * q[1]; nothing), (0.0, 0.5), 0.1, [1.0])
end
noroot_v(v, t, q, params) = (v[1] = 20 + q[1]^2; nothing)
norootprob() = ODEProblem(noroot_v, (0.0, 1.0), 0.1, [1.0])
lin_v(v, t, q, params) = (v[1] = -q[1]; nothing)
osc32() = ODEProblem(lin_v, (0.0f0, 1.0f0), 0.1f0, [1.0f0])

const TOL0 = (f_abstol = 0.0, f_reltol = 0.0)

# fixture name => (problem, method, integrator keywords)
const FIX = Dict(
    "F-NaN IE" => (nanprob, ImplicitEuler(), (;)),
    "F-NaN IM" => (nanprob, ImplicitMidpoint(), (;)),
    "F-NaN-MaxIt IE" => (nanprob, ImplicitEuler(), (; max_iterations = 1, TOL0...)),
    "F-Sing IE" => (() -> singprob(10), ImplicitEuler(), (;)),
    "F-Sing IM" => (() -> singprob(20), ImplicitMidpoint(), (;)),
    "F-MaxIt IM" => (
        nonlinear_pode_odeproblem, ImplicitMidpoint(), (; max_iterations = 1, TOL0...)),
    "F-Stall IM" =>
        (nonlinear_pode_odeproblem, ImplicitMidpoint(), (; x_abstol = 1.0, TOL0...)),
    "F-NoRoot IE" => (norootprob, ImplicitEuler(),
        (; solver = GS.Newton(; globalization = GS.Backtracking()))),
    "F-Osc IM" => (odeproblem, ImplicitMidpoint(), (;)),
    "F-Osc IM GMRES" => (
        odeproblem, ImplicitMidpoint(), (; solver = GS.Newton(; linsolve = GS.GMRES()))),
    "F-Osc32 IM" => (osc32, ImplicitMidpoint(), (;)),
    "F-Osc EE" => (odeproblem, ExplicitEuler(), (;)),
    "F-NaN EE" => (nanprob, ExplicitEuler(), (;))
)

# one run of a fixture into a new solution, with or without a sentinel-filled record
function run(fname; record = false, on_failure = :warn)
    mkprob, m, kw = FIX[fname]
    prob = mkprob()
    int = GeometricIntegrator(prob, m; kw...)
    sol = GeometricSolution(prob)
    R = typeof(sol.stats).parameters[1]
    r = record ? sentinels(ntime(sol), R) : nothing
    logs, e = Test.collect_test_logs(min_level = WARN) do
        thrown() do
            record ? integrate!(sol, int; record = r, on_failure) :
            integrate!(sol, int; on_failure)
        end
    end
    (; sol, r, e, w = warnings(logs))
end

# the ensemble F-Ens: member 1 fails at n=3 with NONFINITE, member 2 runs all 5 steps
pv(v, t, q, params) = (v[1] = t > params.a ? NaN : -q[1]; nothing)
ens() = ODEEnsemble(pv, (0.0, 0.5), 0.1, [1.0]; parameters = [(a = 0.22,), (a = 1.0,)])

# fixture, retcode, counts (naccept, nnonliniter, nnonlinconvfail, nmaxiters, nstalled,
# nlinesearchfail, nsingular, nnonfinite, nresidual) where fixed, the codes of the record, and
# the time steps of the warnings
const EXPECT = [
    ("F-NaN IE", RC.Unstable, (2, 2, 1, 0, 0, 0, 0, 1, 0),
        [:SUCCESS, :SUCCESS, :NONFINITE], [3]),
    ("F-NaN IM", RC.Unstable, (2, 2, 1, 0, 0, 0, 0, 1, 0),
        [:SUCCESS, :SUCCESS, :NONFINITE], [3]),
    ("F-NaN-MaxIt IE", RC.Unstable, (2, 2, 3, 2, 0, 0, 0, 1, 0),
        [:MAXITERS, :MAXITERS, :NONFINITE], [1, 2, 3]),
    ("F-Sing IE", RC.InternalLinearSolveFailed,
        (0, 1, 1, 0, 0, 0, 1, 0, 0), [:SINGULAR], [1]),
    ("F-Sing IM", RC.InternalLinearSolveFailed,
        (0, 1, 1, 0, 0, 0, 1, 0, 0), [:SINGULAR], [1]),
    ("F-MaxIt IM", RC.MaxIters, (10, 10, 10, 10, 0, 0, 0, 0, 0), fill(:MAXITERS, 10),
        [1, 2, 4, 8]),
    ("F-Stall IM", RC.Stalled, (10, 10, 10, 0, 10, 0, 0, 0, 0), fill(:STALLED, 10),
        [1, 2, 4, 8]),
    ("F-NoRoot IE", RC.InternalLineSearchFailed, nothing,
        [fill(:LINESEARCH_FAILED, 3); :STALLED; fill(:LINESEARCH_FAILED, 6)], [1, 2, 4, 8]),
    ("F-Osc IM", RC.Success, (10, 10, 0, 0, 0, 0, 0, 0, 0), fill(:SUCCESS, 10), Int[]),
    ("F-Osc IM GMRES", RC.Success,
        (10, 30, 0, 0, 0, 0, 0, 0, 40), fill(:SUCCESS, 10), Int[]),
    ("F-Osc32 IM", RC.Success, (10, 10, 0, 0, 0, 0, 0, 0, 0), fill(:SUCCESS, 10), Int[])
]

@testset "A new solution holds Default" begin
    sol = GeometricSolution(odeproblem())
    @test sol.retcode === RC.Default
    @test sol.stats === IntegrationStats{Float64}()
end

@testset "The return code of a run" begin
    @testset "$fname" for (fname, rc, _, _, wsteps) in EXPECT
        a = run(fname; record = true)
        b = run(fname)
        @test a.e === nothing
        @test b.e === nothing
        @test a.sol.retcode === rc
        @test b.sol.retcode === rc
        @test warned_at(a.w) == wsteps
        @test warned_at(b.w) == wsteps
    end
    # a method without a solver: Success, or Unstable where the NaN check ends the run
    a = run("F-Osc EE")
    @test a.e === nothing
    @test a.sol.retcode === RC.Success
    @test isempty(a.w)
    a = run("F-NaN EE")
    @test a.e === nothing
    @test a.sol.retcode === RC.Unstable
    @test a.w == ["Solver encountered NaNs in solution at timestep n=3."]
    # the NaN check replaces an earlier code that does not end the run: steps 1 and 2 return
    # MAXITERS, and the state of step 2 holds a NaN (the vector field at t = 0.2)
    prob = ODEProblem((v, t, q, params) -> (v[1] = t > 0.18 ? NaN : -q[1]; nothing),
        (0.0, 0.5), 0.1, [1.0])
    int = GeometricIntegrator(prob, ImplicitMidpoint(); max_iterations = 1, TOL0...)
    sol = GeometricSolution(prob)
    logs, e = Test.collect_test_logs(min_level = WARN) do
        thrown(() -> integrate!(sol, int))
    end
    @test e === nothing
    @test sol.retcode === RC.Unstable
    @test sol.stats.nmaxiters == 2
    @test sol.stats.naccept == 2
    @test warnings(logs)[end] == "Solver encountered NaNs in solution at timestep n=2."
end

@testset "The counters of a run" begin
    @testset "$fname" for (fname, _, cnt, rcodes, _) in EXPECT
        a = run(fname; record = true)
        b = run(fname)
        s = a.sol.stats
        w = written(a.r)
        cnt === nothing || @test counts(s) == cnt
        @test same_stats(s, b.sol.stats)
        @test s.nnonliniter == sum(x -> Int(x.iterations), w; init = 0)
        @test s.nresidual == sum(x -> Int(x.f_calls), w; init = 0)
        @test isequal(s.maxfnorm, foldl((m, x) -> max(m, x.fnorm), w; init = zero(s.maxfnorm)))
        @test s.nnonlinconvfail == count(x -> x.code != GS.SUCCESS, w)
    end
    for fname in ("F-NaN IE", "F-NaN IM", "F-NaN-MaxIt IE")
        @test isnan(run(fname).sol.stats.maxfnorm)
    end
    @test run("F-Sing IE").sol.stats.maxfnorm == 10.0
    # the largest residual norm of F-MaxIt is not that of its last step
    let a = run("F-MaxIt IM"; record = true)
        @test a.sol.stats.maxfnorm == maximum(x -> x.fnorm, a.r)
        @test a.sol.stats.maxfnorm > a.r[end].fnorm
    end
    let s = run("F-NoRoot IE").sol.stats
        @test counts(s)[[1, 3, 4, 5, 6, 7, 8, 9]] == (10, 10, 0, 1, 9, 0, 0, 0)
    end
    let a = run("F-Osc32 IM"; record = true)
        @test a.sol.stats isa IntegrationStats{Float32}
        @test a.r isa Vector{GS.SolverStatus{Float32}}
        @test a.sol.stats.maxfnorm isa Float32
    end
    @test counts(run("F-Osc EE").sol.stats) == (10, 0, 0, 0, 0, 0, 0, 0, 0)
    @test run("F-Osc EE").sol.stats.maxfnorm === 0.0
    @test counts(run("F-NaN EE").sol.stats) == (3, 0, 0, 0, 0, 0, 0, 0, 0)
    @test run("F-NaN EE").sol.stats.maxfnorm === 0.0
end

@testset "A partial range and a rerun" begin
    prob = odeproblem()
    int = GeometricIntegrator(prob, ImplicitMidpoint())
    sol = GeometricSolution(prob)
    integrate!(sol, int, 1, 4)
    @test sol.retcode === RC.Success
    @test counts(sol.stats)[1:3] == (4, 4, 0)
    integrate!(sol, int, 5, 10)
    @test sol.retcode === RC.Success
    @test counts(sol.stats)[1:3] == (6, 6, 0)

    # a second run into the same solution overwrites both fields
    prob = nonlinear_pode_odeproblem()
    sol = GeometricSolution(prob)
    Test.collect_test_logs(min_level = WARN) do
        integrate!(sol,
            GeometricIntegrator(prob, ImplicitMidpoint(); max_iterations = 1, TOL0...))
    end
    @test sol.retcode === RC.MaxIters
    integrate!(sol, GeometricIntegrator(prob, ImplicitMidpoint()))
    @test sol.retcode === RC.Success
    @test sol.stats.naccept == 10
    @test sol.stats.nmaxiters == 0
    @test sol.stats.nnonlinconvfail == 0
end

@testset "The per-step record" begin
    for (fname, _, _, rcodes, _) in EXPECT
        a = run(fname; record = true)
        w = written(a.r)
        @test [Symbol(x.code) for x in w] == rcodes
        @test all(i -> a.r[i] === sentinel(eltype(a.r).parameters[1]),
            (length(w) + 1):length(a.r))
    end

    prob = odeproblem()
    int = GeometricIntegrator(prob, ImplicitMidpoint())
    sol = GeometricSolution(prob)
    integrate!(sol, int, 1, 4)
    r = sentinels(10)
    integrate!(sol, int, 5, 10; record = r)
    @test all(i -> r[i] === sentinel(Float64), 1:4)
    @test all(i -> r[i].code == GS.SUCCESS, 5:10)
    o = OffsetVector(sentinels(6), 5:10)
    integrate!(sol, int, 5, 10; record = o)
    @test all(i -> o[i].code == GS.SUCCESS, 5:10)
    # a record longer than the steps keeps its other entries
    r = sentinels(12)
    integrate!(sol, int; record = r)
    @test all(i -> r[i].code == GS.SUCCESS, 1:10)
    @test r[11] === sentinel(Float64) && r[12] === sentinel(Float64)
    # the index is the time step, whatever the stored step of the solution
    sol2 = GeometricSolution(prob, 2)
    r = sentinels(10)
    integrate!(sol2, int; record = r)
    @test all(i -> r[i].code == GS.SUCCESS, 1:10)
    @test sol2.stats.naccept == 10
end

@testset "on_failure = :error" begin
    for (fname, n, code, rc, cnt) in [
        ("F-MaxIt IM", 1, "MAXITERS", RC.MaxIters, (0, 1, 1, 1, 0, 0, 0, 0, 0)),
        ("F-Stall IM", 1, "STALLED", RC.Stalled, (0, 1, 1, 0, 1, 0, 0, 0, 0)),
        ("F-NoRoot IE", 1, "LINESEARCH_FAILED", RC.InternalLineSearchFailed, nothing),
        ("F-Sing IE", 1, "SINGULAR", RC.InternalLinearSolveFailed,
            (0, 1, 1, 0, 0, 0, 1, 0, 0)),
        ("F-NaN IE", 3, "NONFINITE", RC.Unstable, (2, 2, 1, 0, 0, 0, 0, 1, 0))
    ]
        a = run(fname; record = true, on_failure = :error)
        msg = message(a.e)
        @test a.e isa ErrorException
        @test isempty(a.w)
        @test startswith(msg,
            "Nonlinear solver failed at timestep n=$(n): GeometricSolvers returned $(code) after ")
        @test occursin(
            "The solution is valid up to n=$(n-1); entries from n=$(n) on were not updated by this run.",
            msg)
        @test a.sol.retcode === rc
        if cnt === nothing
            @test counts(a.sol.stats) ==
                  (0, Int(a.r[1].iterations), 1, 0, 0, 1, 0, 0, 0)
        else
            @test counts(a.sol.stats) == cnt
        end
        @test length(written(a.r)) == n
        @test Symbol(a.r[n].code) == Symbol(code)
        @test isequal(a.sol.stats.maxfnorm,
            foldl((m, x) -> max(m, x.fnorm), written(a.r); init = 0.0))
        @test all(k -> all(iszero, a.sol.q[k]), n:ntime(a.sol))
    end
    let a = run("F-NaN IE"; on_failure = :error), b = run("F-NaN IE")
        @test all(k -> a.sol.q[k] == b.sol.q[k], 0:2)
    end
    # the NaN check throws its own text
    let a = run("F-NaN EE"; on_failure = :error)
        @test a.e isa ErrorException
        @test message(a.e) == "Solver encountered NaNs in solution at timestep n=3."
        @test isempty(a.w)
        @test a.sol.retcode === RC.Unstable
        @test a.sol.stats.naccept == 3
    end
    # a run without a failure returns what the :warn run returns
    for fname in ("F-Osc IM", "F-Osc EE")
        a = run(fname; on_failure = :error)
        b = run(fname)
        @test a.e === nothing
        @test a.sol.retcode === RC.Success
        @test same_stats(a.sol.stats, b.sol.stats)
        @test all(k -> a.sol.q[k] == b.sol.q[k], 0:ntime(a.sol))
    end
end

@testset "Refused values of on_failure" begin
    for v in (:stop, :Warn, "warn", missing, nothing)
        for (tag, f, sol) in [
            ("integrate!(sol, int)",
                s -> integrate!(s, GeometricIntegrator(odeproblem(), ImplicitMidpoint());
                    on_failure = v),
                GeometricSolution(odeproblem())),
            ("integrate!(sol, int, 1, 10)",
                s -> integrate!(s, GeometricIntegrator(odeproblem(), ImplicitMidpoint()),
                    1, 10; on_failure = v),
                GeometricSolution(odeproblem())),
            ("integrate!(sol, int) without a solver",
                s -> integrate!(s, GeometricIntegrator(odeproblem(), ExplicitEuler());
                    on_failure = v),
                GeometricSolution(odeproblem())),
            ("integrate(int)",
                s -> integrate(GeometricIntegrator(odeproblem(), ImplicitMidpoint());
                    on_failure = v),
                nothing),
            ("integrate(problem, ImplicitMidpoint())",
                s -> integrate(odeproblem(), ImplicitMidpoint(); on_failure = v), nothing),
            ("integrate(problem, ExplicitEuler())",
                s -> integrate(odeproblem(), ExplicitEuler(); on_failure = v), nothing),
            ("integrate(ensemble, ImplicitEuler())",
                s -> integrate(ens(), ImplicitEuler(); on_failure = v), nothing)
        ]
            e = thrown(() -> f(sol))
            msg = message(e)
            @test e isa ArgumentError
            @test startswith(msg, "ArgumentError: on_failure = $(repr(v)) is refused: ")
            @test occursin(":warn", msg) && occursin(":error", msg)
            if sol !== nothing
                @test sol.retcode === RC.Default
                @test all(iszero, sol.q[1])
            end
        end
    end
    # an ensemble refuses the value before it builds the integrator of its first member
    e = thrown(() -> integrate(ens(), ImplicitEuler(); on_failure = :stop, no_such_option = 1))
    @test e isa ArgumentError
    @test startswith(message(e), "ArgumentError: on_failure = :stop is refused: ")
end

# an integrator to which no method of `solver` applies; `check_record` refuses its record before
# the first step, so it needs no other method
struct NoSolverMethod <: GeometricIntegratorsBase.AbstractIntegrator end

@testset "Refused records" begin
    TYPE_MSG = "ArgumentError: record is refused: it takes nothing or an " *
               "AbstractVector{GeometricSolvers.SolverStatus{"
    AXES_MSG = "ArgumentError: record is refused: its axes "
    for (rec, mkprob, phrase) in [
        (Vector{GS.SolverStatus{Float32}}(undef, 10), odeproblem, TYPE_MSG * "Float64}}"),
        (Vector{Any}(undef, 10), odeproblem, TYPE_MSG * "Float64}}"),
        (zeros(10), odeproblem, TYPE_MSG * "Float64}}"),
        (sentinel(Float64), odeproblem, TYPE_MSG * "Float64}}"),
        (1, odeproblem, TYPE_MSG * "Float64}}"),
        (sentinels(10), osc32, TYPE_MSG * "Float32}}"),
        (sentinels(9), odeproblem, AXES_MSG),
        (OffsetVector(sentinels(10), 2:11), odeproblem, AXES_MSG)
    ]
        for (tag, f) in [
            ("integrate!(sol, int)", (s, int) -> integrate!(s, int; record = rec)),
            ("integrate!(sol, int, 1, 10)",
                (s, int) -> integrate!(s, int, 1, 10; record = rec)),
            ("integrate(int)", (s, int) -> integrate(int; record = rec)),
            ("integrate(problem, method)",
                (s, int) -> integrate(mkprob(), ImplicitMidpoint(); record = rec))
        ]
            sol = GeometricSolution(mkprob())
            e = thrown(() -> f(sol, GeometricIntegrator(mkprob(), ImplicitMidpoint())))
            @test e isa ArgumentError
            @test startswith(message(e), phrase)
            @test sol.retcode === RC.Default
            @test all(iszero, sol.q[1])
        end
    end
    let e = thrown(() -> integrate!(GeometricSolution(odeproblem()),
            GeometricIntegrator(odeproblem(), ImplicitMidpoint()), 5, 10;
            record = sentinels(9)))
        @test e isa ArgumentError
        @test startswith(message(e), AXES_MSG)
        @test occursin("5:10", message(e))
    end
    let sol = GeometricSolution(odeproblem()),
        e = thrown(() -> integrate!(
            sol, GeometricIntegrator(odeproblem(), ExplicitEuler());
            record = sentinels(10)))

        @test e isa ArgumentError
        @test startswith(message(e),
            "ArgumentError: record is refused: the integrator has no solver")
        @test sol.retcode === RC.Default
    end
    let e = thrown(() -> integrate(odeproblem(), ExplicitEuler(); record = sentinels(10)))
        @test e isa ArgumentError
        @test startswith(message(e),
            "ArgumentError: record is refused: the integrator has no solver")
    end
    # an integrator to which no method of `solver` applies
    let sol = GeometricSolution(odeproblem()),
        e = thrown(() -> integrate!(sol, NoSolverMethod(); record = sentinels(10)))

        @test e isa ArgumentError
        @test startswith(message(e),
            "ArgumentError: record is refused: the integrator has no solver")
        @test sol.retcode === RC.Default
    end
    let e = thrown(() -> integrate(ens(), ImplicitEuler(); record = sentinels(5)))
        @test e isa ArgumentError
        @test startswith(message(e),
            "ArgumentError: record is refused: an ensemble takes no record")
    end
end

# a wrapper integrator: every one-argument function of GeometricIntegratorsBase with a method on
# `GeometricIntegrator` is forwarded to the inner integrator, and `integrate_step!` returns the
# inner status with the code `NOBRACKET`, which no step solve returns, at its fifth call
struct NoBracket{I <: GeometricIntegratorsBase.AbstractIntegrator} <:
       GeometricIntegratorsBase.AbstractIntegrator
    int::I
    calls::Base.RefValue{Int}
end
NoBracket(int) = NoBracket(int, Ref(0))

# a wrapper integrator whose `integrate_step!` throws an `ErrorException` at its third call
struct Raises{I <: GeometricIntegratorsBase.AbstractIntegrator} <:
       GeometricIntegratorsBase.AbstractIntegrator
    int::I
    calls::Base.RefValue{Int}
end
Raises(int) = Raises(int, Ref(0))

function takes_integrator(m)
    m.nargs == 2 || return false
    T = Base.unwrap_unionall(m.sig).parameters[2]
    T !== Any && typeintersect(T, GeometricIntegrator) !== Union{}
end
for s in names(GeometricIntegratorsBase; all = true, imported = true)
    s in (:integrate_step!, :integrate!, :integrate) && continue
    isdefined(GeometricIntegratorsBase, s) || continue
    f = getfield(GeometricIntegratorsBase, s)
    f isa Function && any(takes_integrator, methods(f)) || continue
    @eval function GeometricIntegratorsBase.$s(w::Union{NoBracket, Raises})
        GeometricIntegratorsBase.$s(w.int)
    end
end
function GeometricIntegratorsBase.initial_guess!(x, h, p, w::Union{NoBracket, Raises})
    GeometricIntegratorsBase.initial_guess!(x, h, p, w.int)
end
function GeometricIntegratorsBase.integrate_step!(x, h, p, w::Raises)
    w.calls[] += 1
    w.calls[] == 3 && error("Raises: step 3")
    GeometricIntegratorsBase.integrate_step!(x, h, p, w.int)
end
function GeometricIntegratorsBase.integrate_step!(x, h, p, w::NoBracket)
    s = GeometricIntegratorsBase.integrate_step!(x, h, p, w.int)
    w.calls[] += 1
    w.calls[] == 5 || return s
    fields = (f === :code ? GS.NOBRACKET : getfield(s, f) for f in fieldnames(typeof(s)))
    typeof(s)(fields...)
end

@testset "A code that no step solve returns" begin
    @testset "on_failure = :$(on_failure)" for on_failure in (:warn, :error)
        prob = odeproblem()
        w = NoBracket(GeometricIntegrator(prob, ImplicitMidpoint()))
        sol = GeometricSolution(prob)
        r = sentinels(ntime(sol))
        logs, e = Test.collect_test_logs(min_level = WARN) do
            thrown(() -> integrate!(sol, w; record = r, on_failure))
        end
        @test e isa ErrorException
        @test startswith(message(e), "GeometricSolvers returned NOBRACKET at timestep n=5")
        @test isempty(warnings(logs))
        @test w.calls[] == 5
        @test !all(iszero, sol.q[4])
        @test all(iszero, sol.q[5])
        @test sol.retcode === RC.Default
        @test sol.stats === IntegrationStats{Float64}()
        @test all(i -> r[i].code == GS.SUCCESS && r[i] !== sentinel(Float64), 1:4)
        @test all(i -> r[i] === sentinel(Float64), 5:length(r))
    end
end

@testset "A call that throws from inside a step resets both fields" begin
    # the wrapper throws at step 3 out of its step; `NoBracket` throws at step 5 in the loop
    WRAPPERS = ((Raises, 3), (NoBracket, 5))
    @testset "$(nameof(W)), :$(on_failure), record $(withrecord)" for (W, n) in WRAPPERS,
        on_failure in (:warn, :error), withrecord in (false, true)
        prob = nonlinear_pode_odeproblem()
        sol = GeometricSolution(prob)
        Test.collect_test_logs(min_level = WARN) do
            integrate!(sol,
                GeometricIntegrator(prob, ImplicitMidpoint(); max_iterations = 1, TOL0...))
        end
        @test sol.retcode === RC.MaxIters
        @test sol.stats.nmaxiters == 10
        w = W(GeometricIntegrator(prob, ImplicitMidpoint()))
        record = withrecord ? sentinels(ntime(sol)) : nothing
        e = thrown(() -> integrate!(sol, w; on_failure, record))
        @test e isa ErrorException
        @test w.calls[] == n
        @test sol.retcode === RC.Default
        @test sol.stats === IntegrationStats{Float64}()
    end
end

@testset "A refused keyword after a run writes nothing" begin
    @testset "$(key)" for (key, phrase) in (
        (:on_failure, "ArgumentError: on_failure = :stop is refused: "),
        (:record, "ArgumentError: record is refused: "))
        prob = nonlinear_pode_odeproblem()
        sol = GeometricSolution(prob)
        kw = key === :on_failure ? (; on_failure = :stop) : (; record = zeros(ntime(sol)))
        int = GeometricIntegrator(prob, ImplicitMidpoint(); max_iterations = 1, TOL0...)
        Test.collect_test_logs(min_level = WARN) do
            integrate!(sol, int)
        end
        old = sol.stats
        @test sol.retcode === RC.MaxIters
        @test old.nmaxiters == 10
        e = thrown(() -> integrate!(sol, int; kw...))
        @test e isa ArgumentError
        @test startswith(message(e), phrase)
        @test sol.retcode === RC.MaxIters
        @test sol.stats === old
    end
end

@testset "An ensemble integrates each member" begin
    logs, esol = Test.collect_test_logs(min_level = WARN) do
        integrate(ens(), ImplicitEuler())
    end
    @test warned_at(warnings(logs)) == [3]
    @test esol[1].retcode === RC.Unstable
    @test esol[1].stats.naccept == 2
    @test esol[1].stats.nnonfinite == 1
    @test all(n -> all(iszero, esol[1].q[n]), 3:5)
    @test esol[2].retcode === RC.Success
    @test esol[2].stats.naccept == 5
    @test esol[2].stats.nnonlinconvfail == 0
    @test !hasfield(typeof(esol), :retcode)
    @test !hasfield(typeof(esol), :stats)

    e = thrown(() -> integrate(ens(), ImplicitEuler(); on_failure = :error))
    @test e isa ErrorException
    @test startswith(message(e),
        "Nonlinear solver failed at timestep n=3: GeometricSolvers returned NONFINITE")

    # the back-off counts per member
    sq_v(v, t, q, params) = (v[1] = -params.k * q[1]^2; nothing)
    sqens = ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [1.0]; parameters = [(k = 0.7,), (k = 3.0,)])
    logs, esol = Test.collect_test_logs(min_level = WARN) do
        integrate(sqens, ImplicitEuler(); max_iterations = 1, TOL0...)
    end
    @test warned_at(warnings(logs)) == [1, 2, 4, 8, 1, 2, 4, 8]
    for i in 1:2
        @test esol[i].retcode === RC.MaxIters
        @test esol[i].stats.nmaxiters == 10
        @test esol[i].stats.naccept == 10
    end
end

@testset "The keyword paths" begin
    @test integrate(odeproblem(), ImplicitMidpoint(); on_failure = :warn).retcode ===
          RC.Success
    @test integrate(odeproblem(), ExplicitEuler(); on_failure = :error).retcode ===
          RC.Success
    let r = sentinels(10), s = integrate(odeproblem(), ImplicitMidpoint(); record = r)
        @test s.retcode === RC.Success
        @test all(x -> x.code == GS.SUCCESS, r)
    end
    let int = GeometricIntegrator(odeproblem(), ImplicitMidpoint()), r = sentinels(10)
        @test integrate(int; on_failure = :error, record = r).retcode === RC.Success
        @test all(x -> x.code == GS.SUCCESS, r)
    end
    e = thrown(() -> integrate(nonlinear_pode_odeproblem(), ImplicitMidpoint();
        on_failure = :error, max_iterations = 1, TOL0...))
    @test e isa ErrorException
    @test startswith(message(e),
        "Nonlinear solver failed at timestep n=1: GeometricSolvers returned MAXITERS after 1 iterations")
    int = GeometricIntegrator(nonlinear_pode_odeproblem(), ImplicitMidpoint();
        max_iterations = 1, TOL0...)
    e = thrown(() -> integrate(int; on_failure = :error))
    @test e isa ErrorException
    @test occursin("GeometricSolvers returned MAXITERS", message(e))
    # the other keywords still reach the constructor and `solutionstep`
    @test thrown(() -> integrate(odeproblem(), ImplicitMidpoint(); no_such_option = 1)) isa
          MethodError
    @test thrown(() -> integrate!(GeometricSolution(odeproblem()),
        GeometricIntegrator(odeproblem(), ImplicitMidpoint()); no_such_keyword = 1)) isa
          MethodError
end

# the bytes of the second of two calls, through a function barrier
function allocations(f::F, args::A; kw...) where {F, A}
    (f(args...; kw...); @allocated f(args...; kw...))
end

@testset "No bytes per step" begin
    function bytes(m, N; withrecord = false)
        prob = odeproblem(; timespan = (0.0, 2N * 0.1), timestep = 0.1)
        int = GeometricIntegrator(prob, m)
        sol = GeometricSolution(prob)
        kw = withrecord ? (; record = sentinels(2N)) : (;)
        b₁ = minimum(allocations(integrate!, (sol, int, 1, N); kw...) for _ in 1:3)
        b₂ = minimum(allocations(integrate!, (sol, int, 1, 2N); kw...) for _ in 1:3)
        (b₁, b₂)
    end
    for (m, withrecord) in ((ImplicitMidpoint(), false), (ImplicitMidpoint(), true), (
        ExplicitEuler(), false))
        b₁, b₂ = bytes(m, 50; withrecord)
        # 16 B is the quantum of `@allocated` on Windows, which rounds in both directions
        @test abs(b₂ - b₁) ≤ 16
    end
end
