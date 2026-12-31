using GeometricIntegratorsBase
using GeometricEquations
using GeometricSolutions
using Test

import GeometricSolvers

using GeometricIntegratorsBase.OffsetArrays: OffsetVector
using GeometricIntegratorsBase: init, step!, solve!, IntegratorRun

include("helpers/allocations.jl")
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
            "ArgumentError: record is refused: an ensemble takes nothing or an " *
            "AbstractVector with one record per member")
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

# a wrapper integrator whose `integrate_step!` returns `nothing` at its third call and the inner
# status otherwise
struct NoStatus{I <: GeometricIntegratorsBase.AbstractIntegrator} <:
       GeometricIntegratorsBase.AbstractIntegrator
    int::I
    calls::Base.RefValue{Int}
end
NoStatus(int) = NoStatus(int, Ref(0))

# a wrapper integrator whose `integrate_step!` returns `1` at every call
struct AnyValue{I <: GeometricIntegratorsBase.AbstractIntegrator} <:
       GeometricIntegratorsBase.AbstractIntegrator
    int::I
end

# a wrapper integrator with a solver and no method of `method`, whose `integrate_step!` returns
# `1` at every call
struct NoMethod{I <: GeometricIntegratorsBase.AbstractIntegrator} <:
       GeometricIntegratorsBase.AbstractIntegrator
    int::I
end

# a wrapper integrator of the supertype that `init` takes
struct Wrapped{I <: GeometricIntegrator} <: AbstractGeometricIntegrator
    int::I
end

const Wrappers = Union{NoBracket, Raises, NoStatus, AnyValue, Wrapped}

function takes_integrator(m)
    m.nargs == 2 || return false
    T = Base.unwrap_unionall(m.sig).parameters[2]
    T !== Any && typeintersect(T, GeometricIntegrator) !== Union{}
end
# the functions are skipped by identity, not by name: a generated binding of the module can hold
# one of them under another name, and each function is forwarded once
const Unwrapped = (integrate_step!, integrate!, integrate, init, step!, solve!)
const NoMethodUnwrapped = (
    GeometricIntegratorsBase.method, GeometricIntegratorsBase.stepname,
    GeometricIntegratorsBase._needs_vectorfields)
const Forwarded = Set{Function}()
for s in names(GeometricIntegratorsBase; all = true, imported = true)
    isdefined(GeometricIntegratorsBase, s) || continue
    f = getfield(GeometricIntegratorsBase, s)
    any(g -> f === g, Unwrapped) && continue
    f isa Function && any(takes_integrator, methods(f)) || continue
    f in Forwarded && continue
    push!(Forwarded, f)
    @eval function GeometricIntegratorsBase.$s(w::Wrappers)
        GeometricIntegratorsBase.$s(w.int)
    end
    any(g -> f === g, NoMethodUnwrapped) && continue
    @eval function GeometricIntegratorsBase.$s(w::NoMethod)
        GeometricIntegratorsBase.$s(w.int)
    end
end
function GeometricIntegratorsBase.initial_guess!(x, h, p, w::Union{Wrappers, NoMethod})
    GeometricIntegratorsBase.initial_guess!(x, h, p, w.int)
end
function GeometricIntegratorsBase.integrate_step!(x, h, p, w::Wrapped)
    GeometricIntegratorsBase.integrate_step!(x, h, p, w.int)
end
function GeometricIntegratorsBase.integrate_step!(x, h, p, w::NoMethod)
    GeometricIntegratorsBase.integrate_step!(x, h, p, w.int)
    return 1
end
function GeometricIntegratorsBase.integrate_step!(x, h, p, w::NoStatus)
    s = GeometricIntegratorsBase.integrate_step!(x, h, p, w.int)
    w.calls[] += 1
    w.calls[] == 3 ? nothing : s
end
function GeometricIntegratorsBase.integrate_step!(x, h, p, w::AnyValue)
    GeometricIntegratorsBase.integrate_step!(x, h, p, w.int)
    return 1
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

# a method whose integrator is a `Wrapped` implicit midpoint integrator, and the member view of
# `Wrapped`, which counts its calls; the forwarding loop above takes only functions of one
# argument, so this method of `memberintegrator` is the one that the ensemble calls
struct WrappedMidpoint <: GeometricIntegratorsBase.ODEMethod end
function GeometricIntegratorsBase.GeometricIntegrator(
        problem::GeometricEquations.AbstractProblem,
        ::WrappedMidpoint; kwargs...)
    Wrapped(GeometricIntegrator(problem, ImplicitMidpoint(); kwargs...))
end
const MEMBER_VIEWS = Ref(0)
function GeometricIntegratorsBase.memberintegrator(w::Wrapped, member)
    MEMBER_VIEWS[] += 1
    Wrapped(GeometricIntegratorsBase.memberintegrator(w.int, member))
end

# a method without a solver whose step leaves the state unchanged, and its member view, a method
# on `GeometricIntegrator{<:KeepState}` with an untyped `member` as a package can add one, which
# counts its calls
struct KeepState <: GeometricIntegratorsBase.ODEMethod end
function GeometricIntegratorsBase.integrate_step!(
        sol, history, params, ::GeometricIntegrator{<:KeepState})
    nothing
end
const KEEPSTATE_VIEWS = Ref(0)
function GeometricIntegratorsBase.memberintegrator(int::GeometricIntegrator{<:KeepState}, member)
    KEEPSTATE_VIEWS[] += 1
    GeometricIntegrator(member, GeometricIntegratorsBase.method(int),
        GeometricIntegratorsBase.caches(int), GeometricIntegratorsBase.solver(int),
        GeometricIntegratorsBase.iguess(int))
end

@testset "The member view of an ensemble" begin
    sq_v(v, t, q, params) = (v[1] = -params.k * q[1]^2; nothing)
    # each member's states equal those of the member's own run at every step, in the same
    # element type
    function own_runs(sols, ens, m)
        all(1:length(sols)) do i
            own = integrate(GeometricEquations.problem(ens, i), m)
            eltype(sols[i].q[end]) === eltype(own.q[end]) &&
                all(n -> sols[i].q[n] == own.q[n], 0:ntime(own))
        end
    end

    @testset "A method of a package is called once per member" begin
        ens = ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1.0],), (q = [2.0],)];
            parameters = [(k = 0.7,), (k = 3.0,)])
        MEMBER_VIEWS[] = 0
        sols = integrate(ens, WrappedMidpoint())
        @test MEMBER_VIEWS[] == 2
        @test length(sols) == 2
        @test own_runs(sols, ens, ImplicitMidpoint())
        # the members differ, so a view of the first member for each would fail the comparison
        @test sols[1].q[end] != sols[2].q[end]
    end

    @testset "An ensemble of one member" begin
        one = ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1.0],)]; parameters = [(k = 0.7,)])
        MEMBER_VIEWS[] = 0
        sols = integrate(one, WrappedMidpoint())
        @test length(sols) == 1
        @test MEMBER_VIEWS[] == 1
        @test own_runs(sols, one, ImplicitMidpoint())
    end

    @testset "A refused ensemble calls no member view" begin
        mixed = ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1.0],), (q = Float32[2.0],)];
            parameters = [(k = 0.7,), (k = 0.7,)])
        MEMBER_VIEWS[] = 0
        e = thrown(() -> integrate(mixed, WrappedMidpoint()))
        @test e isa ArgumentError
        @test startswith(message(e),
            "ArgumentError: the members of an ensemble share one integrator: ")
        @test MEMBER_VIEWS[] == 0
    end

    @testset "The default view shares the fields of the integrator" begin
        ens = ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1.0],), (q = [2.0],)];
            parameters = [(k = 0.7,), (k = 3.0,)])
        p₁ = GeometricEquations.problem(ens, 1)
        p₂ = GeometricEquations.problem(ens, 2)
        int = GeometricIntegrator(p₁, ImplicitMidpoint())
        view = GeometricIntegratorsBase.memberintegrator(int, p₂)
        @test view isa GeometricIntegrator
        @test GeometricIntegratorsBase.problem(view) === p₂
        @test GeometricIntegratorsBase.method(view) === GeometricIntegratorsBase.method(int)
        @test GeometricIntegratorsBase.caches(view) === GeometricIntegratorsBase.caches(int)
        @test GeometricIntegratorsBase.solver(view) === GeometricIntegratorsBase.solver(int)
        @test GeometricIntegratorsBase.iguess(view) === GeometricIntegratorsBase.iguess(int)
    end

    @testset "A Float32 ensemble through the default view" begin
        ens32 = ODEEnsemble(
            sq_v, (0.0f0, 1.0f0), 0.1f0, [(q = Float32[1],), (q = Float32[2],)];
            parameters = [(k = 0.7f0,), (k = 3.0f0,)])
        sols = integrate(ens32, ImplicitMidpoint())
        @test all(s -> all(n -> eltype(s.q[n]) === Float32, 0:ntime(s)), sols)
        @test own_runs(sols, ens32, ImplicitMidpoint())
    end

    @testset "A method on a GeometricIntegrator of one method" begin
        ens = ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1.0],), (q = [2.0],)];
            parameters = [(k = 0.7,), (k = 3.0,)])
        p₁ = GeometricEquations.problem(ens, 1)
        p₂ = GeometricEquations.problem(ens, 2)
        int = GeometricIntegrator(p₁, KeepState())
        ours = which(GeometricIntegratorsBase.memberintegrator, Tuple{
            typeof(int), typeof(p₂)})
        default = which(GeometricIntegratorsBase.memberintegrator,
            Tuple{GeometricIntegrator, GeometricEquations.AbstractProblem})
        @test ours !== default
        @test !Base.isambiguous(ours, default)
        KEEPSTATE_VIEWS[] = 0
        sols = integrate(ens, KeepState())
        @test KEEPSTATE_VIEWS[] == 2
        # the step keeps the state, so each member ends at its own initial state
        @test sols[1].q[end] == [1.0]
        @test sols[2].q[end] == [2.0]
        # the default still serves every other method
        @test GeometricIntegratorsBase.memberintegrator(
            GeometricIntegrator(p₁, ImplicitMidpoint()), p₂) isa GeometricIntegrator
    end

    @testset "An integrator type without a method" begin
        ens = ODEEnsemble(sq_v, (0.0, 1.0), 0.1, [(q = [1.0],), (q = [2.0],)];
            parameters = [(k = 0.7,), (k = 3.0,)])
        int = AnyValue(GeometricIntegrator(GeometricEquations.problem(ens, 1), ImplicitMidpoint()))
        e = thrown(() -> GeometricIntegratorsBase.memberintegrator(int,
            GeometricEquations.problem(ens, 2)))
        @test e isa MethodError
        @test e.f === GeometricIntegratorsBase.memberintegrator
    end

    @testset "The hook is public, documented and not exported" begin
        @test Base.ispublic(GeometricIntegratorsBase, :memberintegrator)
        @test !Base.isexported(GeometricIntegratorsBase, :memberintegrator)
        @test Docs.hasdoc(GeometricIntegratorsBase, :memberintegrator)
    end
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

nop(run, n, status) = nothing

# `N` calls of `step!` on a run of the steps `1:N`. The loop runs behind a function barrier:
# the type of the run that `init` returns is not inferred (issue #111), and a call of
# `step!` that is dispatched at run time boxes the status that it returns.
function step_n!(run, N)
    for _ in 1:N
        step!(run)
    end
    return run
end
steps!(sol, int, N) = step_n!(init(sol, int, 1, N), N)

@testset "No bytes per step" begin
    function bytes(f, m, N; problem = odeproblem, kw...)
        prob = problem(; timespan = (0.0, 2N * 0.1), timestep = 0.1)
        int = GeometricIntegrator(prob, m)
        sol = GeometricSolution(prob)
        b₁ = min_allocated(f, sol, int, N; kw...)
        b₂ = min_allocated(f, sol, int, 2N; kw...)
        (b₁, b₂)
    end
    run!(sol, int, N; kw...) = integrate!(sol, int, 1, N; kw...)
    @test min_allocated(collect, 1:4) > 0
    # the solution steps of the PODE and HODE hold two variables of one type, and those of
    # the IODE and LODE three variables of two types
    for (f, m, kw) in ((run!, ImplicitMidpoint(), (;)),
        (run!, ImplicitMidpoint(), (; record = sentinels(100))),
        (run!, ImplicitMidpoint(), (; callback = nop)),
        (run!, ExplicitEuler(), (;)),
        (steps!, ImplicitMidpoint(), (;)),
        (run!, SymplecticEulerA(), (; problem = podeproblem)),
        (run!, ImplicitMidpoint(), (; problem = hodeproblem)),
        (run!, ImplicitMidpoint(), (; problem = iodeproblem)),
        (run!, ImplicitMidpoint(), (; problem = lodeproblem)))
        b₁, b₂ = bytes(f, m, 50; kw...)
        # 16 B is the quantum of `@allocated` on Windows, which rounds in both directions
        @test abs(b₂ - b₁) ≤ 16
    end
end

# the states, `retcode` and `stats` of two solutions agree bitwise
function same(a, b)
    all(k -> isequal(a.q[k], b.q[k]), 0:ntime(a)) && a.retcode === b.retcode &&
        a.stats === b.stats
end

# the value of `f()`, with the warnings it logs collected
quiet(f) = Test.collect_test_logs(f; min_level = WARN)[2]

const EMPTY = IntegrationStats{Float64}()

# the type of a method's argument is owned by GeometricIntegratorsBase
function owned(T)
    T isa Type || return false
    b = Base.unwrap_unionall(T)
    b isa DataType && b !== Any && parentmodule(b) === GeometricIntegratorsBase
end

@testset "The names init, step! and solve!" begin
    CS = parentmodule(GS.init)
    for f in (:init, :step!, :solve!)
        @test getfield(GeometricIntegratorsBase, f) === getfield(CS, f)
        @test Base.ispublic(GeometricIntegratorsBase, f)
        @test !Base.isexported(GeometricIntegratorsBase, f)
        # no piracy: each method that this package adds takes a type that it owns
        ms = [m
              for m in methods(getfield(CS, f))
              if parentmodule(m) === GeometricIntegratorsBase]
        @test !isempty(ms)
        for m in ms
            @test any(owned, Base.unwrap_unionall(m.sig).parameters[2:end])
        end
    end
    @test GS.init === GeometricIntegratorsBase.init
    @test GS.solve! === GeometricIntegratorsBase.solve!
    for s in (:IntegratorRun, :step_parameters)
        @test Base.ispublic(GeometricIntegratorsBase, s)
        @test !Base.isexported(GeometricIntegratorsBase, s)
        @test Docs.hasdoc(GeometricIntegratorsBase, s)
    end
end

@testset "init" begin
    prob = nonlinear_pode_odeproblem()
    int = GeometricIntegrator(prob, ImplicitMidpoint(); max_iterations = 1, TOL0...)
    sol = GeometricSolution(prob)
    quiet(() -> integrate!(sol, int))
    old = sol.stats
    q5 = copy(sol.q[5])
    @test sol.retcode === RC.MaxIters
    @test old.nmaxiters == 10
    @test !all(iszero, q5)
    # each refused keyword and range leaves the fields of the earlier run
    for (args, kw, phrase) in (
        ((), (; on_failure = :stop), "ArgumentError: on_failure = :stop is refused: "),
        ((), (; record = zeros(10)), "ArgumentError: record is refused: "),
        ((0, 10), (;), "ArgumentError: n₁ must be ≥ 1"),
        ((5, 4), (;), "ArgumentError: n₂ must be ≥ n₁"),
        ((1, 11), (;), "ArgumentError: n₂ must be ≤ ntime(sol)"))
        e = thrown(() -> init(sol, int, args...; kw...))
        @test e isa ArgumentError
        @test startswith(message(e), phrase)
        @test sol.retcode === RC.MaxIters
        @test sol.stats === old
    end
    run = init(sol, int)
    @test run isa IntegratorRun
    @test run.solution === sol
    @test run.integrator === int
    @test run.n == 0
    @test !run.done
    @test run.retcode === RC.Default
    @test run.stats === EMPTY
    @test sol.retcode === RC.Default
    @test sol.stats === EMPTY
    # init takes no step
    @test sol.q[5] == q5
    @test init(sol, int, 5, 10).n == 4
    # init(int) builds a new solution, init(problem, method) a new integrator
    run = init(int)
    @test run.integrator === int
    @test run.solution !== sol
    @test all(iszero, run.solution.q[1])
    # init takes any AbstractGeometricIntegrator, and no other AbstractIntegrator
    @test GeometricIntegrator <: AbstractGeometricIntegrator
    @test !applicable(init, sol, AnyValue(int))
    @test !applicable(init, AnyValue(int))
    w = Wrapped(int)
    run = init(sol, w, 5, 10)
    @test run.integrator === w
    @test run.solution === sol
    @test run.n == 4
    run = init(w)
    @test run.integrator === w
    @test run.solution !== sol
    @test run.solution.t == sol.t
    @test run.n == 0
    # the run of the wrapper takes the steps of the wrapped integrator
    good = GeometricIntegrator(prob, ImplicitMidpoint())
    ref = solve!(init(good))
    wsol = solve!(init(Wrapped(good)))
    @test ref.retcode === RC.Success
    @test wsol.retcode === RC.Success
    @test counts(wsol.stats) == counts(ref.stats)
    @test wsol.stats.naccept == ntime(wsol)
    @test isapprox(wsol.q[end], ref.q[end]; rtol = 8 * eps())
    @test wsol.q[end] != wsol.q[0]
    run = init(prob, ImplicitMidpoint(); max_iterations = 1, TOL0...)
    @test run.integrator isa GeometricIntegrator
    @test run.n == 0
    @test quiet(() -> step!(run)).code == GS.MAXITERS
end

@testset "step!" begin
    for (m, S) in ((ImplicitMidpoint(), GS.SolverStatus{Float64}), (
        ExplicitEuler(), Nothing))
        prob = odeproblem()
        full = integrate(prob, m)
        run = init(prob, m)
        ss = [step!(run) for _ in 1:3]
        @test all(s -> s isa S, ss)
        S === Nothing || @test all(s -> s.code == GS.SUCCESS, ss)
        @test run.n == 3
        @test !run.done
        @test run.retcode === RC.Success
        @test run.stats.naccept == 3
        S === Nothing ||
            @test run.stats.nnonliniter == sum(s -> Int(s.iterations), ss)
        # the solution keeps Default until the run ends
        @test run.solution.retcode === RC.Default
        @test run.solution.stats === EMPTY
        @test all(k -> run.solution.q[k] == full.q[k], 0:3)
        @test all(iszero, run.solution.q[4])
        @test (@inferred step!(init(prob, m))) isa S
    end
    run = init(nonlinear_pode_odeproblem(), ImplicitMidpoint(); max_iterations = 1, TOL0...)
    ss = quiet(() -> [step!(run) for _ in 1:3])
    @test all(s -> s.code == GS.MAXITERS, ss)
    @test run.retcode === RC.MaxIters
    @test run.stats.nmaxiters == 3
    @test run.stats.naccept == 3
    @test run.solution.retcode === RC.Default
    let run = init(osc32(), ImplicitMidpoint()), s = step!(run)
        @test s isa GS.SolverStatus{Float32}
        @test run.stats isa IntegrationStats{Float32}
        @test eltype(run.solution.q[1]) === Float32
    end
end

@testset "solve!" begin
    for (mkprob, kw) in ((odeproblem, (;)),
        (nonlinear_pode_odeproblem, (; max_iterations = 1, TOL0...)), (nanprob, (;)))
        plain = quiet(() -> solve!(init(mkprob(), ImplicitMidpoint(); kw...)))
        @test same(plain, quiet(() -> integrate(mkprob(), ImplicitMidpoint(); kw...)))
        @test same(plain,
            quiet(() -> integrate!(GeometricSolution(mkprob()),
                GeometricIntegrator(mkprob(), ImplicitMidpoint(); kw...))))
        for k in (0, 1, 3, 10)
            run = init(mkprob(), ImplicitMidpoint(); kw...)
            quiet(() -> foreach(_ -> run.done || step!(run), 1:k))
            sol = quiet(() -> solve!(run))
            @test sol === run.solution
            @test run.done
            @test same(sol, plain)
        end
        # a second solve! takes no step, calls no callback and writes no field
        calls = Ref(0)
        run = init(mkprob(), ImplicitMidpoint(); callback = (r, n, s) -> (calls[] += 1),
            kw...)
        sol = quiet(() -> solve!(run))
        c = calls[]
        @test c == sol.stats.naccept
        marker = IntegrationStats{Float64}(99, 0, 0, 0, 0, 0, 0, 0, 0, 0.0)
        sol.stats = marker
        sol.retcode = RC.Default
        @test solve!(run) === sol
        @test calls[] == c
        @test sol.stats === marker
        @test sol.retcode === RC.Default
    end
    let sol = quiet(() -> solve!(init(nanprob(), ImplicitMidpoint())))
        @test sol.retcode === RC.Unstable
        @test sol.stats.naccept == 2
    end
end

struct Boom <: Exception end

@testset "The end of a run" begin
    ENDED = "ArgumentError: step! is refused: the run has ended at n="
    INTERRUPTED = "ArgumentError: step! is refused: the run was interrupted by an exception at n="
    let run = init(odeproblem(), ImplicitMidpoint())
        foreach(_ -> step!(run), 1:10)
        @test run.done
        @test run.n == 10
        @test run.solution.retcode === RC.Success
        @test run.solution.stats === run.stats
        @test run.stats.naccept == 10
        st = run.stats
        e = thrown(() -> step!(run))
        @test e isa ArgumentError
        @test startswith(message(e), ENDED * "10")
        @test run.n == 10
        @test run.stats === st
        @test run.solution.stats === st
        @test run.solution.retcode === RC.Success
    end
    # a NONFINITE status ends the run before the copy, the NaN check after it
    for (m, naccept) in ((ImplicitEuler(), 2), (ExplicitEuler(), 3))
        run = init(nanprob(), m)
        k = 0
        quiet() do
            while !run.done
                step!(run)
                k += 1
            end
        end
        @test k == 3
        @test run.n == 3
        @test run.retcode === RC.Unstable
        @test run.solution.retcode === RC.Unstable
        @test run.solution.stats === run.stats
        @test run.stats.naccept == naccept
        @test startswith(message(thrown(() -> step!(run))), ENDED * "3")
    end
    # under :error the step that ends the run writes both fields, then throws
    let run = init(nonlinear_pode_odeproblem(), ImplicitMidpoint(); on_failure = :error,
            max_iterations = 1, TOL0...)
        e = thrown(() -> step!(run))
        @test e isa ErrorException
        @test startswith(message(e), "Nonlinear solver failed at timestep n=1")
        @test run.done
        @test run.n == 1
        @test run.solution.retcode === RC.MaxIters
        @test run.solution.stats.naccept == 0
        @test run.solution.stats.nmaxiters == 1
        @test startswith(message(thrown(() -> step!(run))), ENDED * "1")
    end
    let run = init(nanprob(), ExplicitEuler(); on_failure = :error)
        e = thrown(() -> solve!(run))
        @test message(e) == "Solver encountered NaNs in solution at timestep n=3."
        @test run.done
        @test run.solution.retcode === RC.Unstable
        @test run.solution.stats.naccept == 3
        @test startswith(message(thrown(() -> step!(run))), ENDED * "3")
        @test solve!(run) === run.solution
    end
    # an exception out of the callback interrupts the run
    let full = integrate(odeproblem(), ImplicitMidpoint()),
        run = init(odeproblem(), ImplicitMidpoint();
            callback = (r, n, s) -> (n == 4 && throw(Boom()); nothing))

        @test thrown(() -> solve!(run)) isa Boom
        @test !run.done
        @test run.n == 4
        @test run.solution.retcode === RC.Default
        @test run.solution.stats === EMPTY
        @test all(k -> run.solution.q[k] == full.q[k], 0:4)
        @test all(iszero, run.solution.q[5])
        for f in (step!, solve!)
            e = thrown(() -> f(run))
            @test e isa ArgumentError
            @test startswith(message(e), INTERRUPTED * "4")
        end
        @test run.n == 4
        @test all(iszero, run.solution.q[5])
    end
    # an exception at the last step interrupts the run too: in a run of the steps 1:10, and in
    # a run of the one step 4
    for (n₁, n₂) in ((1, 10), (4, 4))
        sol = GeometricSolution(odeproblem())
        run = init(sol, GeometricIntegrator(odeproblem(), ImplicitMidpoint()), n₁, n₂;
            callback = (r, n, s) -> (n == n₂ && throw(Boom()); nothing))
        @test thrown(() -> solve!(run)) isa Boom
        @test !run.done
        @test run.n == n₂
        for f in (step!, solve!)
            e = thrown(() -> f(run))
            @test e isa ArgumentError
            @test startswith(message(e), INTERRUPTED * string(n₂))
        end
        @test sol.retcode === RC.Default
        @test sol.stats === EMPTY
    end
    # an exception out of the integrator interrupts the run
    let w = Raises(GeometricIntegrator(odeproblem(), ImplicitMidpoint())),
        sol = GeometricSolution(odeproblem()), run = IntegratorRun(sol, w, 1, ntime(sol))

        step!(run)
        step!(run)
        @test thrown(() -> step!(run)) isa ErrorException
        @test startswith(message(thrown(() -> step!(run))), INTERRUPTED * "3")
        @test w.calls[] == 3
        @test sol.retcode === RC.Default
        @test sol.stats === EMPTY
    end
end

@testset "The callback" begin
    for (mkprob, m, ns) in ((odeproblem, ImplicitMidpoint(), 1:10),
        (odeproblem, ExplicitEuler(), 1:10),
        (nanprob, ImplicitEuler(), 1:2),
        (nanprob, ExplicitEuler(), 1:3))
        seen = []
        function cb(run, n, s)
            push!(seen, (n, run.n, run.stats.naccept, s, copy(run.solution.q[n])))
            return :stop
        end
        sol = quiet(() -> integrate(mkprob(), m; callback = cb))
        @test [x[1] for x in seen] == collect(ns)
        @test all(x -> x[2] == x[1] && x[3] == x[1], seen)
        @test all(x -> isequal(x[5], sol.q[x[1]]), seen)
        if m isa ExplicitEuler
            @test all(x -> x[4] === nothing, seen)
        else
            @test all(x -> x[4] isa GS.SolverStatus{Float64} && x[4].code == GS.SUCCESS,
                seen)
        end
        # the returned value changes nothing
        @test same(sol, quiet(() -> integrate(mkprob(), m)))
    end
    # every route takes the keyword
    calls = Ref(0)
    count_calls(run, n, s) = (calls[] += 1; nothing)
    int = GeometricIntegrator(odeproblem(), ImplicitMidpoint())
    integrate!(GeometricSolution(odeproblem()), int; callback = count_calls)
    integrate!(GeometricSolution(odeproblem()), int, 2, 5; callback = count_calls)
    integrate(int; callback = count_calls)
    @test calls[] == 24
end

@testset "The status of a step with a solver" begin
    @testset "on_failure = :$(on_failure)" for on_failure in (:warn, :error)
        w = NoStatus(GeometricIntegrator(odeproblem(), ImplicitMidpoint()))
        sol = GeometricSolution(odeproblem())
        e = thrown(() -> integrate!(sol, w; on_failure))
        @test e isa ErrorException
        @test startswith(message(e), "integrate_step! of ImplicitMidpoint returned a Nothing")
        @test occursin("GeometricSolvers.SolverStatus", message(e))
        @test w.calls[] == 3
        @test !all(iszero, sol.q[2])
        @test all(iszero, sol.q[3])
        @test sol.retcode === RC.Default
        @test sol.stats === EMPTY
    end
    let e = thrown(() -> integrate!(GeometricSolution(odeproblem()),
            AnyValue(GeometricIntegrator(odeproblem(), ImplicitMidpoint()))))
        @test startswith(message(e), "integrate_step! of ImplicitMidpoint returned a Int64")
    end
    # an integrator with no method of `method` is named by its type; `solutionstep` takes the
    # method, so the step runs on a solution step of the inner integrator
    let int = GeometricIntegrator(odeproblem(), ImplicitMidpoint()), w = NoMethod(int),
        solstep = GeometricIntegratorsBase.solutionstep(int, GeometricSolution(odeproblem())[0]),
        e = thrown(() -> integrate!(solstep, w))

        @test !applicable(GeometricIntegratorsBase.method, w)
        @test e isa ErrorException
        @test startswith(message(e), "integrate_step! of NoMethod returned a Int64")
    end
    # an integrator without a solver may return any value: it is no status
    let sol = GeometricSolution(odeproblem())
        integrate!(sol, AnyValue(GeometricIntegrator(odeproblem(), ExplicitEuler())))
        @test sol.retcode === RC.Success
        @test sol.stats.naccept == 10
        @test same(sol, integrate(odeproblem(), ExplicitEuler()))
    end
end

# an explicit midpoint method whose cache carries a state from one step to the next: each step
# adds `carry` to its update and then sets `carry` to a quarter of the update, so a run that
# starts from a stale `carry` gives other states; `reset!` of its cache sets `carry` to zero and
# counts its calls, per cache and in `CARRY_RESETS` over all caches
struct CarryMidpoint <: GeometricIntegratorsBase.ODEMethod end
struct CarryCache{DT} <: GeometricIntegratorsBase.ODEIntegratorCache{DT}
    v::Vector{DT}
    carry::Vector{DT}
    resets::Base.RefValue{Int}

    function CarryCache{DT}(ics) where {DT}
        new(zeros(DT, axes(ics.q)), zeros(DT, axes(ics.q)), Ref(0))
    end
end
function GeometricIntegratorsBase.Cache{ST}(
        problem::GeometricEquations.ODEProblem, ::CarryMidpoint; kwargs...) where {ST}
    CarryCache{ST}(GeometricEquations.initial_conditions(problem))
end
function GeometricIntegratorsBase.CacheType(
        ST, ::GeometricEquations.ODEProblem, ::CarryMidpoint)
    CarryCache{ST}
end
const CARRY_RESETS = Ref(0)
function GeometricIntegratorsBase.reset!(c::CarryCache)
    c.carry .= 0
    c.resets[] += 1
    CARRY_RESETS[] += 1
    nothing
end
function GeometricIntegratorsBase.integrate_step!(
        sol, history, params, int::GeometricIntegrator{<:CarryMidpoint})
    c = GeometricIntegratorsBase.cache(int)
    h = GeometricIntegratorsBase.timestep(int)
    v = GeometricIntegratorsBase.equations(int).v
    # on entry, sol.t holds tₙ₊₁ while sol.q still holds qₙ
    t̄ = sol.t - h
    v(c.v, t̄, sol.q, params)
    q̄ = sol.q .+ (h / 2) .* c.v
    v(c.v, t̄ + h / 2, q̄, params)
    Δ = h .* c.v .+ c.carry
    sol.q .+= Δ
    c.carry .= Δ ./ 4
    nothing
end

# a non-linear, time-dependent vector field with factors other than 1
function carry_v(v, t, q, params)
    v[1] = -params.k * q[1]^2 + cos(2t) * q[2]
    v[2] = params.k * q[1] - 0.3 * t * q[2]
    nothing
end
carryproblem() = ODEProblem(carry_v, (0.0, 1.0), 0.1, [1.0, 0.5]; parameters = (k = 0.7,))
# the tests bind its value to a name before `@test`, so that a failure prints `false` and not
# the two solutions
function sameapprox(a, b)
    ntime(a) == ntime(b) &&
        all(n -> isapprox(a.q[n], b.q[n]; rtol = 8 * eps()), 0:ntime(a))
end

# an integrator of this package's protocol with no method of `reset!` of its own
struct BareGeometric <: AbstractGeometricIntegrator end

# a wrapper integrator that is no `AbstractGeometricIntegrator`: it forwards every function that
# the wrappers above forward except `reset!`, so it has no method of `reset!`
struct Bare{I <: GeometricIntegrator} <: GeometricIntegratorsBase.AbstractIntegrator
    int::I
end
for f in Forwarded
    f === reset! && continue
    @eval (::typeof($f))(b::Bare) = $f(b.int)
end
function GeometricIntegratorsBase.initial_guess!(x, h, p, b::Bare)
    GeometricIntegratorsBase.initial_guess!(x, h, p, b.int)
end
function GeometricIntegratorsBase.integrate_step!(x, h, p, b::Bare)
    GeometricIntegratorsBase.integrate_step!(x, h, p, b.int)
end

@testset "A run from the first step resets the caches" begin
    @testset "A second run on one integrator equals the first" begin
        int = GeometricIntegrator(carryproblem(), CarryMidpoint())
        CARRY_RESETS[] = 0
        sol₁ = integrate(int)
        sol₂ = integrate(int)
        @test CARRY_RESETS[] == 2
        equal = sameapprox(sol₁, sol₂)
        @test equal
        # a run leaves a carry in the cache, which the next run starts from without the reset
        @test !iszero(GeometricIntegratorsBase.cache(int).carry)
    end

    @testset "A run from step 1 clears a carry set by hand" begin
        int = GeometricIntegrator(carryproblem(), CarryMidpoint())
        sol₁ = integrate(int)
        GeometricIntegratorsBase.cache(int).carry .= 0.1
        sol₂ = GeometricSolution(carryproblem())
        integrate!(sol₂, int, 1, ntime(sol₂))
        equal = sameapprox(sol₁, sol₂)
        @test equal
    end

    @testset "A continued run resets nothing" begin
        int = GeometricIntegrator(carryproblem(), CarryMidpoint())
        sol = GeometricSolution(carryproblem())
        CARRY_RESETS[] = 0
        integrate!(sol, int, 1, 5)
        integrate!(sol, int, 6, ntime(sol))
        @test CARRY_RESETS[] == 1
        sol₂ = GeometricSolution(carryproblem())
        integrate!(sol₂, int, 1, ntime(sol₂))
        @test CARRY_RESETS[] == 2
        equal = sameapprox(sol, sol₂)
        @test equal
    end

    @testset "init and integrate(problem, method) are runs from step 1" begin
        int = GeometricIntegrator(carryproblem(), CarryMidpoint())
        CARRY_RESETS[] = 0
        run = init(int)
        @test CARRY_RESETS[] == 1
        @test run.n == 0
        integrate(carryproblem(), CarryMidpoint())
        @test CARRY_RESETS[] == 2
    end

    @testset "A refused run resets nothing" begin
        int = GeometricIntegrator(carryproblem(), CarryMidpoint())
        sol = GeometricSolution(carryproblem())
        CARRY_RESETS[] = 0
        for refused in (() -> integrate!(sol, int, 1, ntime(sol) + 1),
            () -> integrate!(sol, int; on_failure = :stop),
            () -> integrate!(sol, int; record = sentinels(10)))
            @test thrown(refused) isa ArgumentError
            @test CARRY_RESETS[] == 0
        end
    end

    @testset "A refused run keeps the caches" begin
        int = GeometricIntegrator(carryproblem(), CarryMidpoint())
        sol = GeometricSolution(carryproblem())
        integrate!(sol, int, 1, 5)
        CARRY_RESETS[] = 0
        # `solutionstep` passes the keyword to `SolutionStep`, which rejects it
        @test thrown(() -> integrate!(sol, int; no_such_keyword = 1)) isa MethodError
        @test CARRY_RESETS[] == 0
        integrate!(sol, int, 6, ntime(sol))
        sol₂ = GeometricSolution(carryproblem())
        integrate!(sol₂, int, 1, ntime(sol₂))
        equal = sameapprox(sol, sol₂)
        @test equal
    end

    @testset "An ensemble resets the shared caches for each member" begin
        ens = ODEEnsemble(carry_v, (0.0, 1.0), 0.1, [(q = [1.0, 0.5],), (q = [1.0, 0.5],)];
            parameters = [(k = 0.7,), (k = 0.7,)])
        CARRY_RESETS[] = 0
        sols = integrate(ens, CarryMidpoint())
        @test CARRY_RESETS[] == 2
        @test length(sols) == 2
        for i in 1:2
            own = integrate(GeometricIntegrator(
                GeometricEquations.problem(ens, i), CarryMidpoint()))
            equal = sameapprox(sols[i], own)
            @test equal
        end
    end

    @testset "Every cache of the dictionary is reset" begin
        int = GeometricIntegrator(carryproblem(), CarryMidpoint())
        c64 = GeometricIntegratorsBase.cache(int)
        c32 = GeometricIntegratorsBase.caches(int)[Float32]
        @test c32 isa CarryCache{Float32}
        c64.carry .= 1
        c32.carry .= 1
        CARRY_RESETS[] = 0
        @test reset!(GeometricIntegratorsBase.caches(int)) === nothing
        @test c64.resets[] == 1
        @test c32.resets[] == 1
        @test CARRY_RESETS[] == 2
        @test iszero(c64.carry) && iszero(c32.carry)
        # a dictionary with no cache of another type resets the working cache alone
        int₂ = GeometricIntegrator(carryproblem(), CarryMidpoint())
        @test reset!(int₂) === nothing
        @test GeometricIntegratorsBase.cache(int₂).resets[] == 1
    end

    @testset "A run of an AbstractGeometricIntegrator that is no GeometricIntegrator resets" begin
        # `Wrapped` reaches the reset of its inner integrator through the forwarding loop
        w = Wrapped(GeometricIntegrator(carryproblem(), CarryMidpoint()))
        @test !(w isa GeometricIntegrator)
        CARRY_RESETS[] = 0
        sol₁ = integrate(w)
        sol₂ = integrate(w)
        @test CARRY_RESETS[] == 2
        equal = sameapprox(sol₁, sol₂)
        @test equal
    end

    @testset "An integrator type without a method" begin
        # an integrator of this package's protocol takes the no-op
        @test !(BareGeometric() isa GeometricIntegrator)
        @test !(BareGeometric() isa Union{Wrappers, NoMethod})
        @test which(reset!, Tuple{BareGeometric}).sig ==
              Tuple{typeof(reset!), AbstractGeometricIntegrator}
        @test reset!(BareGeometric()) === nothing

        # any other integrator type has no method, and a run of it calls none: the run keeps the
        # carry that the cache of the wrapped integrator holds
        inner = GeometricIntegrator(carryproblem(), CarryMidpoint())
        bare = Bare(inner)
        @test !(bare isa AbstractGeometricIntegrator)
        @test !(bare isa Union{Wrappers, NoMethod})
        @test !applicable(reset!, bare)
        sol₁ = integrate(inner)
        CARRY_RESETS[] = 0
        sol₂ = GeometricSolution(carryproblem())
        e = thrown(() -> integrate!(sol₂, bare))
        @test e === nothing
        @test CARRY_RESETS[] == 0
        @test sol₂.retcode === RC.Success
        equal = sameapprox(sol₁, sol₂)
        @test !equal
    end

    @testset "A cache without a method" begin
        int = GeometricIntegrator(carryproblem(), ExplicitEuler())
        @test reset!(int) === nothing
    end

    @testset "The integrator method is documented" begin
        d = string(Docs.doc(Docs.Binding(GeometricIntegratorsBase, :reset!),
            Tuple{GeometricIntegrator}))
        @test occursin("reset!(int::GeometricIntegrator)", d)
        @test occursin("first step", d)
    end
end

# A minimal method that advances q without using `initialguess(prob).v` and leaves a non-zero /
# NaN sentinel in `sol.q̇` so `integrate!` must overwrite it via `_update_vectorfields!`.
struct SentinelStepMethod <: GeometricMethod end
function GeometricIntegratorsBase.integrate_step!(
        sol, history, params, int::GeometricIntegrator{<:SentinelStepMethod})
    h = GeometricIntegratorsBase.timestep(int)
    sol.q[1] = history[1].q[1] + h * 0.3
    sol.q[2] = history[1].q[2] - h * 0.2
    sol.q̇[1] = 9.0
    sol.q̇[2] = NaN
    return nothing
end

@testset "Integration without initial guess vector field" begin
    S = [0.0 1.0; -1.0 0.0]
    G = [-0.4 0.0; 0.0 -0.4]
    H(t, q, p) = (p.k * q[1]^2 + q[2]^2 / p.m) / 2
    ∇H(g, t, q, p) = (g[1] = p.k * q[1]; g[2] = q[2] / p.m; nothing)
    Ent(t, q, p) = (q[1]^2 + q[2]^2) / 2
    pars = (k = 0.7, m = 1.3)
    q_init = [0.5, 0.3]

    mk_poisson_noig(; timespan = (0.0, 1.0), timestep = 0.1) = PoissonODEProblem(
        S, H, timespan, timestep, q_init; v̄ = nothing, parameters = pars)
    mk_metriplectic_noig(; timespan = (0.0, 1.0), timestep = 0.1) = MetriplecticODEProblem(
        S, G, H, Ent, timespan, timestep, q_init; v̄ = nothing, parameters = pars)
    mk_poisson_with(; timespan = (0.0, 1.0), timestep = 0.1) = PoissonODEProblem(
        S, H, timespan, timestep, q_init; ∇H, parameters = pars)

    for (label, mkprob) in (
        ("PoissonODEProblem (!hasinitialguess)", mk_poisson_noig),
        ("MetriplecticODEProblem (!hasinitialguess)", mk_metriplectic_noig))
        @testset "$label" begin
            prob = mkprob()
            @test !hasinitialguess(prob)
            int = GeometricIntegrator(prob, SentinelStepMethod())
            sol = GeometricSolution(prob)
            logs, _ = Test.collect_test_logs(min_level = WARN) do
                integrate!(sol, int)
            end
            @test isempty(warnings(logs))
            @test sol.retcode === RC.Success
            @test sol.stats.naccept == ntime(sol)
            @test sol.q[end] != sol.q[0]
            @test isapprox(sol.q[end], q_init .+ [0.3, -0.2]; rtol = 8 * eps(Float64))
            @test all(n -> all(iszero, sol.q̇[n]), 0:ntime(sol))

            # Zero per-step allocations
            N = 50
            p_alloc = mkprob(; timespan = (0.0, 2N * 0.1), timestep = 0.1)
            i_alloc = GeometricIntegrator(p_alloc, SentinelStepMethod())
            s_alloc = GeometricSolution(p_alloc)
            run_noig!(s, i, n) = integrate!(s, i, 1, n)
            b₁ = min_allocated(run_noig!, s_alloc, i_alloc, N)
            b₂ = min_allocated(run_noig!, s_alloc, i_alloc, 2N)
            @test abs(b₂ - b₁) ≤ 16
        end
    end

    # When hasinitialguess is true, integrate! populates q̇ with the actual vector field
    prob_ig = mk_poisson_with()
    @test hasinitialguess(prob_ig)
    sol_ig = GeometricSolution(prob_ig)
    integrate!(sol_ig, GeometricIntegrator(prob_ig, SentinelStepMethod()))
    @test sol_ig.retcode === RC.Success
    q_end = sol_ig.q[end]
    @test isapprox(sol_ig.q̇[end], [q_end[2] / pars.m, -pars.k * q_end[1]];
        rtol = 8 * eps(Float64))
end

# A method that reads no vector field of the problem: it moves q by a constant and writes `NaN`
# into the vector fields of the state, which the run must clear.
struct OptOutMethod <: GeometricMethod end
GeometricIntegratorsBase.needs_vectorfields(::OptOutMethod) = false
GeometricIntegratorsBase.default_extrapolation(::OptOutMethod) = NoExtrapolation()
function GeometricIntegratorsBase.integrate_step!(
        sol, history, params, int::GeometricIntegrator{<:OptOutMethod})
    sol.q .+= GeometricIntegratorsBase.timestep(int)
    foreach(v -> fill!(v, NaN), values(GeometricIntegratorsBase.vectorfield(sol)))
    return nothing
end

@testset "The vector fields that a run evaluates" begin
    calls = Ref(0)
    ode_v(v, t, q, params) = (calls[] += 1; v[1] = -q[1]; nothing)
    hode_v(v, t, q, p, params) = (calls[] += 1; v[1] = p[1]; nothing)
    hode_f(f, t, q, p, params) = (calls[] += 1; f[1] = -q[1]; nothing)
    energy(t, q, p, params) = (q[1]^2 + p[1]^2) / 2
    N = 10
    ode(T; n = N) = ODEProblem(ode_v, (zero(T), n * T(0.1)), T(0.1), [one(T)])
    hode(T; n = N) = HODEProblem(
        hode_v, hode_f, energy, (zero(T), n * T(0.1)), T(0.1), [one(T)], [T(0.5)])
    function counted(prob, m)
        calls[] = 0
        sol = integrate(prob, m)
        return calls[], sol
    end

    @testset "None for a method that opts out in $(T)" for T in (Float64, Float32)
        n, sol = counted(ode(T), OptOutMethod())
        @test n == 0
        @test sol.retcode === RC.Success
        @test ntime(sol) == N
        @test sol.q[end] ≈ [T(2)]
        @test eltype(sol.q[end]) === T
        @test all(i -> all(iszero, sol.q̇[i]), 0:ntime(sol))

        n, sol = counted(hode(T), OptOutMethod())
        @test n == 0
        @test sol.retcode === RC.Success
        @test ntime(sol) == N
        @test sol.q[end] ≈ [T(2)]
        @test all(i -> all(iszero, sol.q̇[i]) && all(iszero, sol.ṗ[i]), 0:ntime(sol))

        # zero allocations per step
        for mkprob in (ode, hode)
            prob = mkprob(T; n = 100)
            int = GeometricIntegrator(prob, OptOutMethod())
            sol = GeometricSolution(prob)
            steps!(s, i, n) = integrate!(s, i, 1, n)
            b₁ = min_allocated(steps!, sol, int, 50)
            b₂ = min_allocated(steps!, sol, int, 100)
            @test abs(b₂ - b₁) ≤ 16
        end
    end

    # an explicit method evaluates the vector field at the initial state, at the two states of the
    # history, and in and after each step, and none in an extrapolation
    n, sol = counted(ode(Float64), ExplicitEuler())
    @test n == 2N + 3
    @test all(i -> isapprox(sol.q̇[i], -sol.q[i]; rtol = 8 * eps(Float64)), 1:ntime(sol))
    for m in (SymplecticEulerA(), SymplecticEulerB())
        n, sol = counted(hode(Float64), m)
        @test n == 2 * (2N + 3)
        @test all(i -> isapprox(sol.q̇[i], sol.p[i]; rtol = 8 * eps(Float64)), 1:ntime(sol))
        @test all(i -> isapprox(sol.ṗ[i], -sol.q[i]; rtol = 8 * eps(Float64)), 1:ntime(sol))
    end

    # an integrator to which no method of `method` applies takes the default
    int = GeometricIntegrator(ode(Float64), OptOutMethod())
    @test GeometricIntegratorsBase._needs_vectorfields(int) === false
    @test GeometricIntegratorsBase._needs_vectorfields(NoMethod(int)) === true
end
