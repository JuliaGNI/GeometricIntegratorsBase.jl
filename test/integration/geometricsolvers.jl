using GeometricIntegratorsBase
using GeometricEquations
using GeometricSolutions
using Test

import GeometricBase
import GeometricSolvers
import SimpleSolvers

using GeometricIntegratorsBase: CacheType, GeometricMethod, ImplicitEulerCache, ODEMethod
using GeometricIntegratorsBase: default_solver, equations, nlsolution, solutionstep, solver,
                                solverstate, solversize, timestep
using SimpleSolvers: NonlinearSolver, config, status

include("../helpers/harmonic_oscillator.jl")
using .HarmonicOscillator
include("../helpers/nonlinear.jl")
using .NonlinearProblems

const GS = GeometricSolvers
const Ext = Base.get_extension(GeometricIntegratorsBase, :GeometricIntegratorsBaseGeometricSolversExt)
const WARN = Base.CoreLogging.Warn

# A minimal implicit Euler method with its own type, so that a test can narrow
# `check_solver_status` to it without changing the policy of the methods of the package. Its
# override records every status it receives. `GSDefaultMethod` is the same method, with a
# GeometricSolvers method as its `default_solver`.
struct TestMethod <: ODEMethod end
struct GSDefaultMethod <: ODEMethod end
GeometricIntegratorsBase.default_solver(::GSDefaultMethod) = GS.Newton()

const TestMethods = Union{TestMethod, GSDefaultMethod}

const RECORDED = Any[]

function GeometricIntegratorsBase.Cache{ST}(problem::ODEProblem, ::TestMethods; kwargs...) where {ST}
    ImplicitEulerCache{ST}(initial_conditions(problem))
end
GeometricIntegratorsBase.CacheType(ST, ::ODEProblem, ::TestMethods) = ImplicitEulerCache{ST}
function GeometricIntegratorsBase.solversize(::TestMethods, problem::ODEProblem)
    length(initial_conditions(problem).q)
end

# b = v(q̄ + Δt x) - x, with x the velocity of the step
function GeometricIntegratorsBase.residual!(
        b::AbstractVector{ST}, x::AbstractVector{ST}, sol,
        params, int::GeometricIntegrator{<:TestMethods}) where {ST}
    c = GeometricIntegratorsBase.cache(int, ST)
    c.q .= sol.q .+ timestep(int) .* x
    equations(int).v(c.v, sol.t, c.q, params)
    b .= c.v .- x
end

function GeometricIntegratorsBase.integrate_step!(sol, history, params,
        int::GeometricIntegrator{<:TestMethods, <:ODEProblem})
    solverstatus = SimpleSolvers.solve_with_status!(
        nlsolution(int), solver(int), solverstate(int), (sol, params, int))
    check_solver_status(solverstatus, int)
    sol.q .+= timestep(int) .* nlsolution(int)
end

function GeometricIntegratorsBase.check_solver_status(status, int::GeometricIntegrator{<:TestMethods})
    push!(RECORDED, status)
    status
end

# A dependent package's step solve, which names the step solve and its exception through
# GeometricIntegratorsBase alone and names no SimpleSolvers. `caught` returns the exception that
# the step throws when it is a `NonlinearSolverException`, and rethrows any other.
module StepSolveDependent
import GeometricIntegratorsBase: NonlinearSolverException, solve_with_status!
import GeometricIntegratorsBase: nlsolution, solver, solverstate

function step!(sol, params, int)
    solve_with_status!(nlsolution(int), solver(int), solverstate(int), (sol, params, int))
end

function caught(sol, params, int)
    try
        step!(sol, params, int)
        nothing
    catch e
        e isa NonlinearSolverException || rethrow()
        e
    end
end
end

# the largest difference in q between two solutions, over every time step
maxdiff(a, b) = maximum(maximum(abs.(a.q[n] .- b.q[n])) for n in eachindex(a.t))

# the integration with no record at Warn or above
quiet_integrate(int) = @test_logs min_level=WARN integrate(int)

@testset "The extension is loaded" begin
    @test Ext isa Module
end

@testset "Newton on the three implicit methods" begin
    ode = odeproblem()
    for method in (ImplicitEuler(), ImplicitMidpoint(), CrankNicolson())
        int = GeometricIntegrator(ode, method; solver = GS.Newton())
        @test solver(int) isa Ext.GeometricSolver
        @test solver(int).method === GS.Newton()
        sol = quiet_integrate(int)

        ref = quiet_integrate(GeometricIntegrator(ode, method; solver = SimpleSolvers.Newton()))
        @test maxdiff(sol, ref) <= 1e-12
    end
end

@testset "A method of another kind" begin
    ode = odeproblem()
    m = GS.Fallback(GS.Anderson(4), GS.Newton())
    int = GeometricIntegrator(ode, ImplicitMidpoint(); solver = m)
    @test solver(int) isa Ext.GeometricSolver
    @test solver(int).method === m

    sol = GeometricSolution(ode)
    for n in 1:ntime(sol)
        integrate!(sol, int, n, n)
        @test status(solver(int), solverstate(int)).code == GS.SUCCESS
    end

    ref = quiet_integrate(GeometricIntegrator(ode, ImplicitMidpoint(); solver = SimpleSolvers.Newton()))
    @test maxdiff(sol, ref) <= 1e-12
end

@testset "One solver for all steps" begin
    ode = odeproblem()
    int = GeometricIntegrator(ode, ImplicitMidpoint(); solver = GS.Newton())
    sol = GeometricSolution(ode)

    integrate!(sol, int, 1, 1)
    first = solver(int).held[]
    @test first isa GS.NonlinearSolver
    integrate!(sol, int, 2, 2)
    @test solver(int).held[] === first
end

@testset "An explicit method with a GeometricSolvers method" begin
    ode = odeproblem()
    msg(s) =
        try
            GeometricIntegrator(ode, ExplicitEuler(); solver = s)
            nothing
        catch e
            e
        end
    e_gs = msg(GS.Newton())
    e_ss = msg(SimpleSolvers.Newton())
    @test e_ss isa ArgumentError
    @test e_gs isa ArgumentError
    @test e_gs.msg == e_ss.msg
end

@testset "An object that is no method" begin
    @test_throws r"^MethodError: no method matching initsolver\(::Int64, " GeometricIntegrator(
        odeproblem(), ImplicitMidpoint(); solver = 1)
end

@testset "The default stays SimpleSolvers" begin
    @test default_solver(ImplicitMidpoint()) isa SimpleSolvers.Newton
    @test default_solver(ImplicitEuler()) isa SimpleSolvers.Newton
    @test default_solver(CrankNicolson()) isa SimpleSolvers.Newton
    int = GeometricIntegrator(odeproblem(), ImplicitMidpoint())
    @test solver(int) isa NonlinearSolver
    @test integrate(odeproblem(), ImplicitMidpoint()) isa GeometricSolution
end

@testset "The sized absolute tolerance" begin
    ode = odeproblem()
    lin10_v(v, t, q, params) = (v .= -0.5 .* q; nothing)
    ode10 = ODEProblem(lin10_v, (0.0, 1.0), 0.1, collect(range(0.1, 1.0; length = 10)))

    opt2 = config(solver(GeometricIntegrator(ode, ImplicitMidpoint(); solver = GS.Newton())))
    opt10 = config(solver(GeometricIntegrator(ode10, ImplicitMidpoint(); solver = GS.Newton())))
    optu = config(solver(GeometricIntegrator(
        ode, ImplicitMidpoint(); solver = GS.Newton(), f_abstol = 1e-10)))

    for opt in (opt2, opt10, optu)
        @test opt isa GS.Options{Float64}
        @test opt.min_iterations == 1
        @test opt.max_iterations == 100
        @test opt.f_reltol == sqrt(eps())
        @test opt.max_stalls == 2
        @test opt.rate_test
    end
    @test opt2.f_abstol == 8eps()
    @test opt10.f_abstol == 10eps()
    @test optu.f_abstol == 1e-10
end

@testset "Float32" begin
    ode = odeproblem(Float32.(HarmonicOscillator.x₀))
    int = GeometricIntegrator(ode, ImplicitMidpoint(); solver = GS.Newton())
    opt = config(solver(int))
    @test opt isa GS.Options{Float32}
    @test opt.f_abstol == 8eps(Float32)

    sol = GeometricSolution(ode)
    for n in 1:ntime(sol)
        @test_logs integrate!(sol, int, n, n)
        @test status(solver(int), solverstate(int)).code == GS.SUCCESS
    end
    @test eltype(sol.q[end]) == Float32
end

# The solver is held as a `RefValue{Any}`, so the status of a step is inferred only from the
# assertion on the value that `GS.solve!` returns.
@testset "The status of a step is inferred in the real type of $T" for T in (Float64, Float32)
    ode = odeproblem(T.(HarmonicOscillator.x₀))
    int = GeometricIntegrator(ode, ImplicitMidpoint(); solver = GS.Newton())
    sol = GeometricSolution(ode)
    integrate!(sol, int, 1, 1)
    argtypes = (typeof(nlsolution(int)), typeof(solver(int)), typeof(solverstate(int)),
        Tuple{Any, Any, typeof(int)})
    @test Base.return_types(SimpleSolvers.solve_with_status!, argtypes) ==
          [GS.SolverStatus{T}]
end

@testset "The stall window" begin
    ode = odeproblem()
    @test GeometricIntegrator(ode, ImplicitMidpoint(); solver = GS.Newton()) isa
          GeometricIntegrator
    for w in (10, missing)
        @test_throws r"^ArgumentError: f_stall_window" GeometricIntegrator(
            ode, ImplicitMidpoint(); solver = GS.Newton(), f_stall_window = w)
    end
end

@testset "Keys and values that are refused" begin
    ode = odeproblem()
    build(; kwargs...) = GeometricIntegrator(ode, ImplicitMidpoint(); solver = GS.Newton(), kwargs...)
    @test_throws r"^MethodError: no method matching (GeometricSolvers\.)?Options\(.*regularization_factor::Float64\)" build(regularization_factor = 1e-5)
    for a in (-1.0, NaN, missing)
        @test_throws Regex("^ArgumentError: f_abstol = $(a) is refused: ") build(f_abstol = a)
    end
    int = build(f_abstol = 0.0)
    @test config(solver(int)).f_abstol == 0
end

@testset "The warnings back off" begin
    prob = riccati_problem()
    int = GeometricIntegrator(prob, TestMethod(); solver = GS.Newton(), max_iterations = 1)
    sol = GeometricSolution(prob)
    empty!(RECORDED)

    @test_logs (:warn, r"MAXITERS") integrate!(sol, int, 1, 1)
    @test_logs (:warn, r"MAXITERS") integrate!(sol, int, 2, 2)
    @test_logs integrate!(sol, int, 3, 3)
    @test_logs (:warn, r"MAXITERS") integrate!(sol, int, 4, 4)

    @test length(RECORDED) == 4
    @test all(st -> st isa GS.SolverStatus && st.code == GS.MAXITERS, RECORDED)
    @test RECORDED[end] === status(solver(int), solverstate(int))

    # each step's status is the one the state holds after that step
    int2 = GeometricIntegrator(prob, TestMethod(); solver = GS.Newton(), max_iterations = 1)
    sol2 = GeometricSolution(prob)
    empty!(RECORDED)
    for n in 1:4
        Base.CoreLogging.with_logger(() -> integrate!(sol2, int2, n, n),
            Base.CoreLogging.NullLogger())
        @test length(RECORDED) == n
        @test RECORDED[n] === status(solver(int2), solverstate(int2))
    end
end

@testset "A converging step does not count" begin
    # one Newton iteration solves the step at t = 0.3, where the field is linear, and no other
    mix_v(v, t, q, params) = (v[1] = abs(t - 0.3) < 0.05 ? -q[1] : -q[1]^2; nothing)
    prob = ODEProblem(mix_v, (0.0, 1.0), 0.1, [1.0])
    int = GeometricIntegrator(prob, ImplicitEuler(); solver = GS.Newton(), max_iterations = 1)
    sol = GeometricSolution(prob)

    @test_logs (:warn, r"MAXITERS \(occurrence 1 ") integrate!(sol, int, 1, 1)
    @test_logs (:warn, r"MAXITERS \(occurrence 2 ") integrate!(sol, int, 2, 2)
    @test_logs integrate!(sol, int, 3, 3)
    @test status(solver(int), solverstate(int)).code == GS.SUCCESS
    @test_logs integrate!(sol, int, 4, 4)
    @test_logs (:warn, r"MAXITERS \(occurrence 4 ") integrate!(sol, int, 5, 5)
end

@testset "The warning carries the iterations and the residual norm" begin
    prob = riccati_problem()
    int = GeometricIntegrator(prob, ImplicitEuler(); solver = GS.Newton(), max_iterations = 1)
    sol = GeometricSolution(prob)
    logs, _ = Test.collect_test_logs(() -> integrate!(sol, int, 1, 1))
    st = status(solver(int), solverstate(int))
    @test length(logs) == 1
    @test logs[1].kwargs[Symbol("st.iterations")] == st.iterations == 1
    @test logs[1].kwargs[Symbol("st.fnorm")] == st.fnorm
    @test st.fnorm > 0
end

@testset "STALLED and LINESEARCH_FAILED warn" begin
    # v = 20 + q² has no root under implicit Euler, so every backtracking line search fails
    noroot_v(v, t, q, params) = (v[1] = 20 + q[1]^2; nothing)
    prob = ODEProblem(noroot_v, (0.0, 1.0), 0.1, [1.0])
    int = GeometricIntegrator(
        prob, ImplicitEuler(); solver = GS.Newton(; globalization = GS.Backtracking()))
    sol = GeometricSolution(prob)

    @test_logs (:warn, r"LINESEARCH_FAILED \(occurrence 1 ") integrate!(sol, int, 1, 1)
    @test status(solver(int), solverstate(int)).code == GS.LINESEARCH_FAILED
    @test_logs (:warn, r"LINESEARCH_FAILED \(occurrence 2 ") integrate!(sol, int, 2, 2)
    @test_logs integrate!(sol, int, 3, 3)
    @test_logs (:warn, r"LINESEARCH_FAILED \(occurrence 4 ") integrate!(sol, int, 4, 4)

    # no problem here stalls, so `report` gets a status of the last step with the code replaced
    prev = status(solver(int), solverstate(int))
    stalled = GS.SolverStatus(GS.STALLED,
        (getfield(prev, k) for k in 2:fieldcount(typeof(prev)))...)
    s = solver(GeometricIntegrator(prob, ImplicitEuler(); solver = GS.Newton()))
    @test (@test_logs (:warn, r"STALLED \(occurrence 1 ") Ext.report(s, stalled)) ===
          stalled
end

@testset "A converging step is silent" begin
    ode = odeproblem()
    int = GeometricIntegrator(ode, ImplicitMidpoint(); solver = GS.Newton())
    sol = GeometricSolution(ode)
    @test_logs integrate!(sol, int, 1, 1)
    @test status(solver(int), solverstate(int)).code == GS.SUCCESS
end

@testset "NONFINITE and SINGULAR throw" begin
    # a residual that is NaN everywhere
    allnan_v(v, t, q, params) = (v[1] = NaN; nothing)
    allnanprob = ODEProblem(allnan_v, (0.0, 0.5), 0.1, [1.0])
    int = GeometricIntegrator(allnanprob, TestMethod(); solver = GS.Newton())
    solstep = solutionstep(int, GeometricSolution(allnanprob)[0])
    @test_throws r"^Nonlinear Solver Exception: GeometricSolvers returned NONFINITE after " integrate!(
        solstep, int)
    @test status(solver(int), solverstate(int)).code == GS.NONFINITE

    # TestMethod evaluates the vector field at the time of the new step, so the residual is NaN
    # from step 3 on, at t = 0.3
    nan_v(v, t, q, params) = (v[1] = t > 0.25 ? NaN : -q[1]; nothing)
    lin_v(v, t, q, params) = (v[1] = -q[1]; nothing)
    nanprob = ODEProblem(nan_v, (0.0, 0.5), 0.1, [1.0])
    linprob = ODEProblem(lin_v, (0.0, 0.5), 0.1, [1.0])

    nansol = @test_logs (:warn, r"Nonlinear solver failed at timestep n=3") integrate(
        nanprob, TestMethod(); solver = GS.Newton())
    linsol = integrate(linprob, TestMethod(); solver = GS.Newton())
    @test all(n -> nansol.q[n] == linsol.q[n], 0:2)
    @test all(isfinite, nansol.q[2])

    # the residual 10 (q̄ + Δt x) - x has the Jacobian 10 Δt - 1 = 0
    sing_v(v, t, q, params) = (v[1] = 10 * q[1]; nothing)
    singprob = ODEProblem(sing_v, (0.0, 0.5), 0.1, [1.0])
    int = GeometricIntegrator(singprob, TestMethod(); solver = GS.Newton())
    solstep = solutionstep(int, GeometricSolution(singprob)[0])
    @test_throws r"^Nonlinear Solver Exception: GeometricSolvers returned SINGULAR after " integrate!(
        solstep, int)
    @test status(solver(int), solverstate(int)).code == GS.SINGULAR
end

# A method under no family whose `default_solver` answers `s`
struct DefaultSolverMethod{S} <: GeometricMethod
    s::S
end
GeometricIntegratorsBase.default_solver(m::DefaultSolverMethod) = m.s

const NO_SOLVER_METHODS = (1, nothing, GS.Newton, GS.SVDFactorization())

@testset "A GeometricSolvers method passes the contract" begin
    for s in (GS.Newton(), GS.Fallback(GS.Anderson(4), GS.Newton()))
        @test isempty(GeometricBase.interface_violations(DefaultSolverMethod(s)))
    end
    @test isempty(GeometricBase.interface_violations(GSDefaultMethod()))
end

@testset "A value that is no solver method keeps its violation" begin
    for s in NO_SOLVER_METHODS
        v = GeometricBase.interface_violations(DefaultSolverMethod(s))
        @test [(e.f, e.kind) for e in v] == [(:default_solver, :type)]
        @test only(v).detail == "answers a value of type $(typeof(s))"
    end
    @test only(GeometricBase.interface_violations(DefaultSolverMethod(1))).detail ==
          "answers a value of type Int64"
    @test only(GeometricBase.interface_violations(DefaultSolverMethod(nothing))).detail ==
          "answers a value of type Nothing"
end

@testset "The predicate of a solver method" begin
    issolvermethod = GeometricIntegratorsBase.issolvermethod
    for s in (SimpleSolvers.Newton(), GS.Newton(), GS.Anderson(4),
        GS.Fallback(GS.Anderson(4), GS.Newton()))
        @test issolvermethod(s) === true
    end
    for s in NO_SOLVER_METHODS
        @test issolvermethod(s) === false
    end
    @test :issolvermethod ∉ names(GeometricIntegratorsBase)
end

@testset "A GeometricSolvers default reaches the solve" begin
    ode = odeproblem()
    int = GeometricIntegrator(ode, GSDefaultMethod())
    @test solver(int) isa Ext.GeometricSolver
    @test solver(int).method === GS.Newton()

    sol = GeometricSolution(ode)
    @test ntime(sol) == 10
    empty!(RECORDED)
    for n in 1:ntime(sol)
        @test_logs integrate!(sol, int, n, n)
    end
    @test length(RECORDED) == 10
    @test all(st -> st isa GS.SolverStatus && st.code == GS.SUCCESS, RECORDED)
    @test sol.q[10] != sol.q[0]

    ref = quiet_integrate(GeometricIntegrator(ode, GSDefaultMethod(); solver = GS.Newton()))
    @test all(n -> isapprox(sol.q[n], ref.q[n]; rtol = 8 * eps(Float64)), 0:10)
end

@testset "An override of the status hook still applies" begin
    ode = odeproblem()
    int = GeometricIntegrator(ode, TestMethod(); solver = GS.Newton())
    sol = GeometricSolution(ode)
    empty!(RECORDED)
    integrate!(sol, int, 1, 1)
    @test length(RECORDED) == 1
    @test RECORDED[1] isa GS.SolverStatus
    @test RECORDED[1] === status(solver(int), solverstate(int))
end

@testset "The step solve and its exception are public names" begin
    @test Base.ispublic(GeometricIntegratorsBase, :solve_with_status!)
    @test Base.ispublic(GeometricIntegratorsBase, :NonlinearSolverException)
    @test !Base.isexported(GeometricIntegratorsBase, :solve_with_status!)
    @test !Base.isexported(GeometricIntegratorsBase, :NonlinearSolverException)
    @test GeometricIntegratorsBase.solve_with_status! === SimpleSolvers.solve_with_status!
    @test GeometricIntegratorsBase.NonlinearSolverException ===
          SimpleSolvers.NonlinearSolverException
    @test any(m -> m.module === Ext, methods(GeometricIntegratorsBase.solve_with_status!))
end

@testset "A dependent calls the step solve through GeometricIntegratorsBase alone" begin
    @test !isdefined(StepSolveDependent, :SimpleSolvers)

    ode = odeproblem()
    int = GeometricIntegrator(ode, TestMethod(); solver = GS.Newton())
    solstep = solutionstep(int, GeometricSolution(ode)[0])
    st = StepSolveDependent.step!(current(solstep), parameters(solstep), int)
    @test st isa GS.SolverStatus
    @test st.code == GS.SUCCESS

    allnan_v(v, t, q, params) = (v[1] = NaN; nothing)
    allnanprob = ODEProblem(allnan_v, (0.0, 0.5), 0.1, [1.0])
    int = GeometricIntegrator(allnanprob, TestMethod(); solver = GS.Newton())
    solstep = solutionstep(int, GeometricSolution(allnanprob)[0])
    e = StepSolveDependent.caught(current(solstep), parameters(solstep), int)
    @test e isa SimpleSolvers.NonlinearSolverException
    @test startswith(e.msg, "GeometricSolvers returned NONFINITE after ")
    @test status(solver(int), solverstate(int)).code == GS.NONFINITE
end
