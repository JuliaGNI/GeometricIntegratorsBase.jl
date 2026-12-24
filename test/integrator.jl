using GeometricIntegratorsBase
using Test

using GeometricIntegratorsBase: ODEMethod
using GeometricIntegratorsBase: equations, method, timestep
using GeometricIntegratorsBase: current, history, parameters, withoutsolver
using GeometricEquations: GeometricProblem, ODEProblem, SubstepProblem
using GeometricEquations: EnsembleProblem, ODE, ODEEnsemble
using GeometricIntegratorsBase: Solution
using GeometricIntegratorsBase.OffsetArrays: OffsetVector
using GeometricSolutions: ntime

import GeometricEquations

import GeometricIntegratorsBase: integrate_step!
import GeometricSolvers

include("helpers/allocations.jl")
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

# a status that no solve returns marks an entry that a run must not write
const MARK = GeometricSolvers.SolverStatus{Float64}(GeometricSolvers.STALLED, Int16(-7),
    Int32(-7), -7.0, -7.0, Int32(-7), true, true, Int16(-7), Int32(-7), -7.0, -7.0, -7.0,
    true, true)
marks(n = 10) = fill(MARK, n)
unwritten(r) = all(s -> s === MARK, r)

const fieldcalls = Ref(0)
counted_v(v, t, q, params) = (fieldcalls[] += 1; v[1] = -params.k * q[1]^2; nothing)
function ensc()
    ODEEnsemble(counted_v, (0.0, 1.0), 0.1, [(q = [1 + i / 10],) for i in 1:3];
        parameters = [(k = 0.5 + i / 10,) for i in 1:3])
end
# member 2 fails at step 3 with NONFINITE
late_nan_v(v, t, q, params) = (v[1] = t > params.a ? NaN : -q[1]; nothing)
function ensfail()
    ODEEnsemble(late_nan_v, (0.0, 1.0), 0.1, [1.0];
        parameters = [(a = 9.0,), (a = 0.22,), (a = 9.0,)])
end

@testset "An ensemble takes a record per member" begin
    @testset "The records of $(nameof(typeof(m)))" for m in (ImplicitMidpoint(), ImplicitEuler())
        plain = integrate(ensn(3), m)
        owns = map(1:3) do i
            r = marks()
            integrate(GeometricEquations.problem(ensn(3), i), m; record = r)
            r
        end
        @test allunique(owns)
        records = [marks(), marks(12), marks()]
        sols = integrate(ensn(3), m; record = records)
        for i in 1:3
            @test records[i][1:10] == owns[i]
            @test all(n -> sols[i].q[n] == plain[i].q[n], 0:10)
            @test sols[i].stats === plain[i].stats
        end
        @test unwritten(records[2][11:12])
        # an entry of `nothing` writes nothing, and the other members keep their records
        records = [marks(), nothing, marks()]
        integrate(ensn(3), m; record = records)
        @test records[1] == owns[1]
        @test records[3] == owns[3]
        sols = integrate(ensn(3), m; record = [nothing, nothing, nothing])
        @test all(i -> sols[i].stats === plain[i].stats, 1:3)
        # the columns of a matrix are distinct views
        table = fill(MARK, 10, 3)
        integrate(ensn(3), m; record = eachcol(table))
        @test table == reduce(hcat, owns)
    end

    @testset "Refused before the first step" begin
        good, same = marks(), marks()
        container = "ArgumentError: record is refused: an ensemble takes nothing or an " *
                    "AbstractVector with one record per member"
        for (record, phrases) in (
            (marks(), (container, "1:3")),
            ([good, same], (container, "1:3")),
            ([good, same, marks(), marks()], (container, "1:3")),
            ((good, same, marks()), (container, "1:3")),
            (OffsetVector([good, same, marks()], 0:2), (container, "1:3")),
            (marks(3), ("ArgumentError: record[1] is refused: it takes nothing or an ",)),
            ([good, same, marks(9)],
            ("ArgumentError: record[3] is refused: its axes ", "1:10")),
            ([good, zeros(10), same],
            ("ArgumentError: record[2] is refused: it takes nothing or an ",
                "SolverStatus{Float64}")),
            ([same, good, same], ("ArgumentError: record[3] is refused: ", "record[1]")))
            fieldcalls[] = 0
            e = thrown(() -> integrate(ensc(), ImplicitMidpoint(); record))
            @test e isa ArgumentError
            @test startswith(message(e), first(phrases))
            @test all(p -> occursin(p, message(e)), phrases)
            @test fieldcalls[] == 0
        end
        @test unwritten(good) && unwritten(same)
        # the count of the calls sees a step
        integrate(ensc(), ImplicitMidpoint(); record = [good, same, nothing])
        @test fieldcalls[] > 0
        @test !unwritten(good) && !unwritten(same)
    end

    @testset "A method without a solver" begin
        records = [marks() for _ in 1:3]
        for (record, i) in ((records, 1), ([nothing, records[2], nothing], 2))
            e = thrown(() -> integrate(ensn(3), ExplicitEuler(); record))
            @test e isa ArgumentError
            @test startswith(message(e),
                "ArgumentError: record[$i] is refused: the integrator has no solver")
        end
        @test all(unwritten, records)
        plain = integrate(ensn(3), ExplicitEuler())
        sols = integrate(ensn(3), ExplicitEuler(); record = [nothing, nothing, nothing])
        @test all(i -> all(n -> sols[i].q[n] == plain[i].q[n], 0:10), 1:3)
    end

    @testset "A member that fails" begin
        own = marks()
        integrate(GeometricEquations.problem(ensfail(), 1), ImplicitEuler(); record = own)
        records = [marks() for _ in 1:3]
        sols = @test_logs (:warn, r"^Nonlinear solver failed at timestep n=3") integrate(
            ensfail(), ImplicitEuler(); record = records)
        @test records[1] == own
        @test records[2][3].code == GeometricSolvers.NONFINITE
        @test unwritten(records[2][4:10])
        @test records[3] == own
        @test [sols[i].stats.naccept for i in 1:3] == [10, 2, 10]

        records = [marks() for _ in 1:3]
        e = thrown(() -> integrate(ensfail(), ImplicitEuler(); record = records,
            on_failure = :error))
        @test e isa ErrorException
        @test startswith(message(e), "Nonlinear solver failed at timestep n=3")
        @test records[1] == own
        @test records[2][3].code == GeometricSolvers.NONFINITE
        @test unwritten(records[2][4:10])
        @test unwritten(records[3])
    end
end

@testset "An ensemble refuses a flat record, a callback and init" begin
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

# A vector field that yields: tasks interleave inside a step, on one thread too, so two tasks on
# one integrator overwrite each other's caches.
yield_v(v, t, q, params) = (yield(); v[1] = -params.k * q[1]^2; nothing)
function ensy(n)
    ODEEnsemble(yield_v, (0.0, 1.0), 0.1, [(q = [1 + i / 10],) for i in 1:n];
        parameters = [(k = 0.5 + i / 10,) for i in 1:n])
end
const YieldInt = GeometricIntegrator{<:GeometricIntegratorsBase.GeometricMethod,
    <:typeof(GeometricEquations.problem(ensy(1), 1))}

# the parameter, the task and the caches of each member's run, and the number of solvers built
const memberruns = Channel{Any}(Inf)
const yieldbuilds = Threads.Atomic{Int}(0)
function GeometricIntegratorsBase.memberintegrator(int::YieldInt, member)
    put!(memberruns,
        (k = parameters(member).k, task = current_task(),
            caches = GeometricIntegratorsBase.caches(int).caches))
    invoke(GeometricIntegratorsBase.memberintegrator, Tuple{GeometricIntegrator, Any},
        int, member)
end
function GeometricIntegratorsBase.step_parameters(s::GeometricSolvers.NonlinearMethod,
        view::YieldInt)
    Threads.atomic_add!(yieldbuilds, 1)
    invoke(GeometricIntegratorsBase.step_parameters,
        Tuple{GeometricSolvers.NonlinearMethod, GeometricIntegrator}, s, view)
end
# the solutions of `f()`, with the member runs and the number of solvers built that it logs
function logged(f)
    yieldbuilds[] = 0
    sols = f()
    return sols, [take!(memberruns) for _ in 1:Base.n_avail(memberruns)], yieldbuilds[]
end
distinct(runs, name) = length(IdDict(getfield(r, name) => nothing for r in runs))

# `integrate(ensemble, m; threads = true)` with a given number of tasks, whatever the number of
# threads
function integrate_tasks(ge, m, ntasks; on_failure = :warn, record = nothing, kwargs...)
    members = collect(ge)
    sols = Solution(ge)
    build() = GeometricIntegrator(first(members), m; kwargs...)
    GeometricIntegratorsBase.integrate_tasks!(
        sols, members, build(), build, ntasks; on_failure, record)
    return sols
end

function same_runs(a, b)
    length(a) == length(b) && all(1:length(a)) do i
        isequal(a[i].stats, b[i].stats) && a[i].retcode === b[i].retcode &&
            all(n -> isequal(a[i].q[n], b[i].q[n]), 0:ntime(b[i]))
    end
end

struct Boom <: Exception
    member::Int
end
# member `i` throws after `tfail`; `ExplicitEuler` evaluates the field at t = 1 in the last step
const ended = [Threads.Atomic{Bool}(false) for _ in 1:7]
function boom_v(v, t, q, params)
    yield()
    t > params.tfail && throw(Boom(params.i))
    t > 0.95 && (ended[params.i][] = true)
    v[1] = -q[1]
    nothing
end
function ensboom(tfail::Pair...)
    d = Dict(tfail...)
    ODEEnsemble(boom_v, (0.0, 1.0), 0.1, [1.0];
        parameters = [(i = i, tfail = get(d, i, 9.0)) for i in 1:7])
end

# members 2 and 4 fail with NONFINITE at the steps 3 and 2
function ensfail2()
    ODEEnsemble(late_nan_v, (0.0, 1.0), 0.1, [1.0];
        parameters = [(a = 9.0,), (a = 0.22,), (a = 9.0,), (a = 0.12,)])
end

# Each member spins without a yield until the other one has started, which needs two threads. The
# number of spins is bounded, so that members that run one after another fail the test and do not
# hang it.
const started = Threads.Atomic{Int}(0)
const met = Threads.Atomic{Int}(0)
function meet_v(v, t, q, params)
    if t < 0.15 && Threads.atomic_xchg!(params.first, false)
        Threads.atomic_add!(started, 1)
        spins = 0
        while started[] < 2 && spins < 2_000_000_000
            spins += 1
            GC.safepoint()
        end
        started[] == 2 && Threads.atomic_add!(met, 1)
    end
    v[1] = -q[1]
    nothing
end

@testset "An ensemble on several tasks" begin
    @testset "$(nameof(typeof(m))), $n members" for m in (ImplicitMidpoint(), ImplicitEuler(),
            CrankNicolson(), ExplicitEuler()),
        n in (1, 2, 3, 7, 16)

        serial, runs, _ = logged(() -> integrate(ensy(n), m))
        @test length(runs) == n
        @test all(r -> r.task === current_task(), runs)
        @test distinct(runs, :caches) == 1
        off, runs, _ = logged(() -> integrate(ensy(n), m; threads = false))
        @test same_runs(off, serial)
        @test all(r -> r.task === current_task(), runs)

        # the keyword takes one task per thread, and no more tasks than members
        sols, runs, builds = logged(() -> integrate(ensy(n), m; threads = true))
        @test same_runs(sols, serial)
        ntasks = min(Threads.nthreads(), n)
        @test distinct(runs, :task) == distinct(runs, :caches) == ntasks
        @test all(r -> r.task !== current_task(), runs)
        @test builds == (m isa ExplicitEuler ? 0 : ntasks)

        for k in filter(≤(n), (1, 2, 3, 7))
            sols, runs, builds = logged(() -> integrate_tasks(ensy(n), m, k))
            @test same_runs(sols, serial)
            @test distinct(runs, :task) == distinct(runs, :caches) == k
            @test builds == (m isa ExplicitEuler ? 0 : k)
            # each member runs once, in order within its task, and the chunks have nearly one length
            ks = [[r.k for r in runs if r.task === task]
                  for task in unique(r.task for r in runs)]
            @test sort(reduce(vcat, ks)) == [0.5 + i / 10 for i in 1:n]
            @test all(issorted, ks)
            @test maximum(length, ks) - minimum(length, ks) ≤ 1
        end
    end

    @testset "A solve that starts from the state of the last one" begin
        # the solutions can differ by round-off: the serial run carries the state between the members
        for kw in ((; initialguess = GeometricIntegratorsBase.NoInitialGuess()),
            (; solver = GeometricSolvers.Newton(; reuse = 3, keep_factor = true)))
            serial = integrate(ensy(7), ImplicitMidpoint(); kw...)
            sols = integrate_tasks(ensy(7), ImplicitMidpoint(), 3; kw...)
            @test all(
                i -> all(n -> isapprox(sols[i].q[n], serial[i].q[n]; rtol = 32eps()), 0:10), 1:7)
        end
    end

    @testset "The records" begin
        serial = [marks() for _ in 1:7]
        integrate(ensy(7), ImplicitMidpoint(); record = serial)
        for run in (r -> integrate_tasks(ensy(7), ImplicitMidpoint(), 3; record = r),
            r -> integrate(ensy(7), ImplicitMidpoint(); threads = true, record = r))
            records = Any[i == 4 ? nothing : marks() for i in 1:7]
            run(records)
            @test all(i -> i == 4 || records[i] == serial[i], 1:7)
        end
    end

    @testset "The exception of the first failed member" begin
        # member 3 fails at a late step, member 6 at an early one
        for m in (ImplicitMidpoint(), ExplicitEuler())
            for k in (1, 2, 3, 7)
                @test thrown(() -> integrate_tasks(ensboom(3 => 0.85, 6 => 0.15), m, k)) ===
                      Boom(3)
            end
            @test thrown(() -> integrate(ensboom(3 => 0.85, 6 => 0.15), m; threads = true)) ===
                  Boom(3)
        end
        # the other tasks end before the call throws, and a failed task runs no later member
        for (k, skipped) in ((7, (3,)), (3, (3, 4)))
            foreach(e -> e[] = false, ended)
            e = thrown(() -> integrate_tasks(ensboom(3 => 0.15), ExplicitEuler(), k))
            @test [e[] for e in ended] == [i ∉ skipped for i in 1:7]
            @test e === Boom(3)
        end
        # the failure of the task is the cause of the exception
        stack = try
            integrate(ensboom(3 => 0.15), ExplicitEuler(); threads = true)
            []
        catch
            [s.exception for s in current_exceptions()]
        end
        @test length(stack) == 2
        @test first(stack) isa TaskFailedException
        @test last(stack) === Boom(3)
    end

    @testset "on_failure" begin
        serial = @test_logs (:warn, r"timestep n=3") (:warn, r"timestep n=2") integrate(
            ensfail2(), ImplicitEuler())
        failed = r"^Nonlinear solver failed at timestep n="
        for k in (2, 4)
            sols = @test_logs (:warn, failed) (:warn, failed) integrate_tasks(
                ensfail2(), ImplicitEuler(), k)
            @test same_runs(sols, serial)
        end
        e₁ = thrown(() -> integrate(ensfail2(), ImplicitEuler(); on_failure = :error))
        @test startswith(message(e₁), "Nonlinear solver failed at timestep n=3")
        for run in (kw -> integrate_tasks(ensfail2(), ImplicitEuler(), 4; kw...),
            kw -> integrate(ensfail2(), ImplicitEuler(); threads = true, kw...))
            e₂ = thrown(() -> run((; on_failure = :error)))
            @test e₂ isa ErrorException
            @test message(e₂) == message(e₁)
        end

        # with `record` and `on_failure = :error`, each task writes up to its failed step and
        # leaves the later members of that task unwritten; with `:warn`, records match serial
        ge = ODEEnsemble(late_nan_v, (0.0, 1.0), 0.1, [1.0];
            parameters = [(a = a,) for a in (9.0, 0.22, 9.0, 9.0, 0.12, 9.0)])
        serial_rec = [marks() for _ in 1:6]
        @test_logs (:warn, r"timestep n=3") (:warn, r"timestep n=2") integrate(
            ge, ImplicitEuler(); record = serial_rec)
        for run in (r -> integrate_tasks(ge, ImplicitEuler(), 2; record = r),
            r -> integrate(ge, ImplicitEuler(); threads = true, record = r))
            records = [marks() for _ in 1:6]
            @test_logs (:warn, failed) (:warn, failed) run(records)
            @test records == serial_rec
        end
        # two tasks hold the chunks 1:3 and 4:6; member 2 fails at step 3, member 5 at step 2
        records = [marks() for _ in 1:6]
        e = thrown(() -> integrate_tasks(
            ge, ImplicitEuler(), 2; on_failure = :error, record = records))
        @test e isa ErrorException
        @test startswith(message(e), "Nonlinear solver failed at timestep n=3")
        @test records[1] == serial_rec[1]
        @test records[2][1:3] == serial_rec[2][1:3]
        @test records[2][3].code == GeometricSolvers.NONFINITE
        @test unwritten(records[2][4:10])
        @test unwritten(records[3])
        @test records[4] == serial_rec[4]
        @test records[5][1:2] == serial_rec[5][1:2]
        @test records[5][2].code == GeometricSolvers.NONFINITE
        @test unwritten(records[5][3:10])
        @test unwritten(records[6])
        # the public `threads = true` path writes member 2 up to step 3 and skips the rest of its
        # chunk regardless of `Threads.nthreads()`
        records = [marks() for _ in 1:6]
        e = thrown(() -> integrate(
            ge, ImplicitEuler(); threads = true, on_failure = :error, record = records))
        @test e isa ErrorException
        @test startswith(message(e), "Nonlinear solver failed at timestep n=3")
        @test records[1] == serial_rec[1]
        @test records[2][1:3] == serial_rec[2][1:3]
        @test records[2][3].code == GeometricSolvers.NONFINITE
        @test unwritten(records[2][4:10])
        ntasks = min(Threads.nthreads(), 6)
        chunks = [((k - 1) * 6 ÷ ntasks + 1):(k * 6 ÷ ntasks) for k in 1:ntasks]
        c₂ = only(filter(c -> 2 in c, chunks))
        @test all(i -> unwritten(records[i]), filter(>(2), c₂))
    end

    @testset "Refused before the first step" begin
        c = GeometricIntegratorsBase.CacheDict(
            GeometricEquations.problem(ensc(), 1), ImplicitMidpoint())
        for (kw, phrase) in (
            ((; threads = 1), "ArgumentError: threads = 1 is refused: "),
            ((; threads = nothing), "ArgumentError: threads = nothing is refused: "),
            ((; threads = true, caches = c), "ArgumentError: caches is refused: "),
            ((; threads = true, record = marks()), "ArgumentError: record is refused: "))
            fieldcalls[] = 0
            e = thrown(() -> integrate(ensc(), ImplicitMidpoint(); kw...))
            @test e isa ArgumentError
            @test startswith(message(e), phrase)
            @test fieldcalls[] == 0
        end
        # the serial run takes the caches of the caller
        @test same_runs(integrate(ensc(), ImplicitMidpoint(); threads = false, caches = c),
            integrate(ensc(), ImplicitMidpoint()))
        # an unknown option raises the error of the serial run, not that of a task
        for threads in (false, true)
            @test thrown(() -> integrate(
                ensc(), ImplicitMidpoint(); threads, no_such_option = 1)) isa MethodError
        end
    end

    if Threads.nthreads() > 1
        @testset "Two members run at the same time" begin
            pair = ODEEnsemble(meet_v, (0.0, 1.0), 0.1, [1.0];
                parameters = [(first = Threads.Atomic{Bool}(true),) for _ in 1:2])
            integrate(pair, ExplicitEuler(); threads = true)
            @test met[] == 2
        end
    end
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
    @test min_allocated(collect, 1:4) > 0
    b2, b6 = min_allocated(integrate, e2, m), min_allocated(integrate, e6, m)
    l2, l6 = min_allocated(loop_per_member, e2, m), min_allocated(loop_per_member, e6, m)
    p = GeometricEquations.problem(e2, 1)
    bi = min_allocated(GeometricIntegrator, p, m)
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
