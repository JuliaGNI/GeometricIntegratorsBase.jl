using GeometricIntegratorsBase
using GeometricEquations
using Test

using Base.CoreLogging: NullLogger, with_logger

import GeometricSolvers

using GeometricIntegratorsBase.Conformance: conformance_violations, test_conformance
using GeometricSolutions: ReturnCode

include("helpers/harmonic_oscillator.jl")
using .HarmonicOscillator

const GIB = GeometricIntegratorsBase

kinds(v) = [x.check for x in v]

# The oscillator of the test helpers, of one kind, in `Float64` or in `Float32`.
function oscillator(kind, T)
    build = getfield(HarmonicOscillator, Symbol(kind, :problem))
    T === Float64 && return build()
    kind === :ode ? build(T.(HarmonicOscillator.x₀)) :
    build(T.(HarmonicOscillator.q₀), T.(HarmonicOscillator.p₀))
end

function convergence_of(kind; order)
    (; order,
        problem = Δt -> getfield(HarmonicOscillator, Symbol(kind, :problem))(;
            timestep = Δt),
        reference = exact_solution)
end

const ODES = [oscillator(:ode, Float64), oscillator(:ode, Float32)]
const KINDS = (:ode, :pode, :hode, :iode, :lode, :dae, :idae)

# A method with a solver whose step returns no status.
struct NoStatus <: GIB.ODEMethod end
GIB.default_solver(::NoStatus) = GeometricSolvers.Newton()
function GIB.Cache{ST}(problem::GIB.ProblemODE, ::NoStatus; kwargs...) where {ST}
    GIB.Cache{ST}(problem, ImplicitEuler(); kwargs...)
end
function GIB.CacheType(ST, problem::GIB.ProblemODE, ::NoStatus)
    GIB.CacheType(ST, problem, ImplicitEuler())
end
GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:NoStatus}) = nothing

# A method without a solver that integrates an ODE and refuses a PODE without naming either.
struct Mute <: GIB.ODEMethod end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:Mute, <:ODEProblem})
    nothing
end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:Mute, <:PODEProblem})
    throw(ArgumentError("refused"))
end

# A method that `initmethod` replaces by ImplicitMidpoint, whose refusals name ImplicitMidpoint.
struct Wrapped <: GIB.ODEMethod end
GIB.initmethod(::Wrapped, ::GIB.GeometricProblem) = ImplicitMidpoint()

# A method that `initmethod` replaces by a method without a solver, which integrates an ODE and
# refuses a PODE with the message that the outer method holds.
struct Outer <: GIB.ODEMethod
    refusal::String
end
struct Inner <: GIB.ODEMethod
    refusal::String
end
GIB.initmethod(method::Outer, ::GIB.GeometricProblem) = Inner(method.refusal)
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:Inner, <:ODEProblem})
    nothing
end
function GIB.integrate_step!(sol, history, params, int::GeometricIntegrator{
        <:Inner, <:PODEProblem})
    throw(ArgumentError(GIB.method(int).refusal))
end

# A method without a solver whose `initmethod` refuses a PODE, and which integrates an ODE.
struct Gate <: GIB.ODEMethod end
function GIB.initmethod(::Gate, ::PODEProblem)
    throw(ArgumentError("Gate does not support problems of type PODE."))
end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:Gate, <:ODEProblem})
    nothing
end

# A method without a solver that integrates an ODE and refuses the other kinds with a message that
# names the method or the equation, but not both as whole words.
struct HalfNamed <: GIB.ODEMethod end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:HalfNamed, <:ODEProblem})
    nothing
end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:HalfNamed, <:PODEProblem})
    throw(ArgumentError("HalfNamed refuses this"))
end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:HalfNamed, <:HODEProblem})
    throw(ArgumentError("refuses HODE"))
end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:HalfNamed, <:IODEProblem})
    throw(ArgumentError("HalfNamedMethod refuses IODE"))
end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:HalfNamed, <:LODEProblem})
    throw(ArgumentError("HalfNamed refuses ILODE"))
end

# A method without a solver whose step writes `NaN`.
struct NaNStep <: GIB.ODEMethod end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:NaNStep})
    sol.q .= NaN
    return nothing
end

# A method whose `default_solver` breaks the contract of `GeometricMethod`.
struct BadDefault <: GIB.ODEMethod end
GIB.default_solver(::BadDefault) = 1

# A method without a solver whose step returns a status, here that of a step of ImplicitEuler.
const A_STATUS = GIB.step!(GIB.init(oscillator(:ode, Float64), ImplicitEuler()))
struct StatusWithoutSolver <: GIB.ODEMethod end
function GIB.integrate_step!(sol, history, params,
        ::GeometricIntegrator{<:StatusWithoutSolver})
    A_STATUS
end

# A method with a solver whose step returns the Float64 status above, whatever the data type.
struct Float64Status <: GIB.ODEMethod end
GIB.default_solver(::Float64Status) = GeometricSolvers.Newton()
function GIB.Cache{ST}(problem::GIB.ProblemODE, ::Float64Status; kwargs...) where {ST}
    GIB.Cache{ST}(problem, ImplicitEuler(); kwargs...)
end
function GIB.CacheType(ST, problem::GIB.ProblemODE, ::Float64Status)
    GIB.CacheType(ST, problem, ImplicitEuler())
end
GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:Float64Status}) = A_STATUS

# A method without a solver whose step throws an exception other than an ArgumentError.
struct Throws <: GIB.ODEMethod end
GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:Throws}) = error("boom")

# A method without a solver whose step throws an exception whose message begins with the name of
# its type inside a longer word.
struct Boom <: Exception end
Base.showerror(io::IO, ::Boom) = print(io, "Boomed")
struct ThrowsBoom <: GIB.ODEMethod end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:ThrowsBoom})
    throw(Boom())
end

# A method without a solver whose step throws an exception of a type in a module, whose message
# begins with the module-qualified name of its type.
module Faults
struct Plain <: Exception
    code::Int
end
struct Named <: Exception
    code::Int
end
Base.showerror(io::IO, e::Named) = print(io, "Named: code ", e.code)
end
struct ThrowsPlain <: GIB.ODEMethod end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:ThrowsPlain})
    throw(Faults.Plain(1))
end

# A method whose own `integrate` returns a solution in Float32 for a problem in Float64.
struct OwnSolution <: GIB.ODEMethod end
GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:OwnSolution}) = nothing
function GIB.integrate(::ODEProblem, ::OwnSolution; kwargs...)
    integrate(
        oscillator(:ode, Float32), ExplicitEuler())
end
function GIB.integrate(::PODEProblem, ::OwnSolution; kwargs...)
    integrate(
        oscillator(:pode, Float32), SymplecticEulerA())
end

# A method whose own `integrate` returns a successful solution without `q`.
struct NoQ <: GIB.ODEMethod end
GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:NoQ}) = nothing
GIB.integrate(::ODEProblem, ::NoQ; kwargs...) = (; retcode = ReturnCode.Success)

# A method without a solver that counts its steps and leaves the state unchanged.
const STEPS = Ref(0)
struct Counted <: GIB.ODEMethod end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{<:Counted})
    STEPS[] += 1
    return nothing
end

# A method without a solver whose step is interrupted on a PODE and does nothing on an ODE.
struct Interrupted <: GIB.ODEMethod end
function GIB.integrate_step!(sol, history, params, ::GeometricIntegrator{
        <:Interrupted, <:ODEProblem})
    nothing
end
function GIB.integrate_step!(sol, history, params,
        ::GeometricIntegrator{<:Interrupted, <:PODEProblem})
    throw(InterruptException())
end

# Counts of the results that `f` records under a probe testset, which neither fails this process
# nor the enclosing testset, and prints nothing.
function probe_counts(f)
    ts = Test.DefaultTestSet("probe")
    Base.ScopedValues.@with Test.TESTSET_PRINT_ENABLE=>false Test.@with_testset ts f()
    c = Test.get_test_counts(ts)
    (pass = c.passes + c.cumulative_passes, fail = c.fails + c.cumulative_fails,
        error = c.errors + c.cumulative_errors)
end

@testset "The methods of the package conform" begin
    for (method, order, supported) in (
        (ExplicitEuler(), 1, (:ode,)),
        (ImplicitEuler(), 1, (:ode,)),
        (SymplecticEulerA(), 1, (:pode, :hode)),
        (SymplecticEulerB(), 1, (:pode, :hode)),
        (ImplicitMidpoint(), 2, (:ode, :pode, :hode, :iode, :lode)),
        (CrankNicolson(), 2, (:ode, :pode, :hode, :iode, :lode)))
        v = conformance_violations(method,
            [oscillator(k, T) for k in supported for T in (Float64, Float32)];
            unsupported = [oscillator(k, Float64) for k in KINDS if k ∉ supported],
            convergence = convergence_of(first(supported); order))
        @test v == []
    end
end

@testset "The splitting and composition methods conform" begin
    split32 = sodeproblem(Float32.(HarmonicOscillator.x₀))
    implicit = Composition((ImplicitMidpoint(), ImplicitMidpoint()), Strang())
    for (method, order) in ((LieA(), 1), (LieB(), 1), (Strang(), 2), (Marchuk(), 2),
        (Splitting([1, 2], [1.0, 1.0]), 1), (Composition(Strang()), 2), (implicit, 2))
        v = conformance_violations(method, [sodeproblem(), split32];
            unsupported = [oscillator(k, Float64) for k in KINDS],
            convergence = (; order, problem = Δt -> sodeproblem(; timestep = Δt),
                reference = prob -> exact_solution(odeproblem(; timestep = timestep(prob)))))
        @test v == []
    end
end

@testset "Each defect gives its violation" begin
    @test kinds(conformance_violations(ExplicitEuler(), ODES;
        convergence = convergence_of(:ode; order = 2))) == [:order]

    # a problem that integrates although it is declared unsupported
    @test kinds(conformance_violations(ExplicitEuler(), ODES;
        unsupported = [oscillator(:ode, Float64)])) == [:refused]

    # a refusal that names neither the method nor the equation
    @test kinds(conformance_violations(Mute(), ODES;
        unsupported = [oscillator(:pode, Float64)])) == [:refused]

    # a refusal that names the method that `initmethod` returns, the method that the caller
    # passes, or neither of the two
    @test kinds(conformance_violations(Wrapped(), ODES;
        unsupported = [oscillator(:dae, Float64)])) == []
    refusal = "Outer does not support problems of type PODE."
    @test kinds(conformance_violations(Outer(refusal), ODES;
        unsupported = [oscillator(:pode, Float64)])) == []
    v = conformance_violations(Outer("refused"), ODES;
        unsupported = [oscillator(:pode, Float64)])
    @test kinds(v) == [:refused]
    @test only(v).detail ==
          "the ArgumentError does not name Outer or Inner and PODE: refused"

    # a refusal by `initmethod`, which names the method that the caller passes
    @test kinds(conformance_violations(Gate(), ODES;
        unsupported = [oscillator(:pode, Float64)])) == []

    # a refusal that names the method alone, the equation alone, or one of them only inside a
    # longer word
    for (kind, unnamed) in ((:pode, "PODE"), (:hode, "HalfNamed"), (:iode, "HalfNamed"),
        (:lode, "LODE"))
        v = conformance_violations(HalfNamed(), ODES; unsupported = [oscillator(kind, Float64)])
        @test kinds(v) == [:refused]
        @test startswith(only(v).detail, "the ArgumentError does not name $(unnamed): ")
    end

    # an order of convergence of p other than that of q: a reference whose p is off by a
    # constant leaves an error of p that does not shrink with the timestep
    shifted_p = function (prob)
        ref = exact_solution(prob)
        for i in eachindex(ref.p)
            ref.p[i] .+= 0.1
        end
        ref
    end
    v = conformance_violations(SymplecticEulerA(),
        [oscillator(:pode, Float64), oscillator(:pode, Float32)];
        convergence = (; convergence_of(:pode; order = 1)..., reference = shifted_p))
    @test kinds(v) == [:order]

    # a step that writes NaN ends each run Unstable, without an exception
    v = with_logger(NullLogger()) do
        conformance_violations(NaNStep(), ODES)
    end
    @test kinds(v) == [:solution, :solution]
    @test all(x -> occursin("the retcode is Unstable", x.detail), v)
    @test all(x -> occursin("q is not finite", x.detail), v)

    # a step with a solver that returns no status: `integrate` and `step!` both raise
    v = conformance_violations(NoStatus(), ODES)
    @test kinds(v) == [:solution, :solution, :status, :status]
    @test all(x -> occursin("ErrorException", x.detail), v)

    @test kinds(conformance_violations(ImplicitMidpoint(), [oscillator(:ode, Float64)])) ==
          [:float32]

    # the solver `1` is refused by `initsolver` too, so no problem integrates
    v = conformance_violations(BadDefault(), ODES)
    @test kinds(v) == [:interface, :solution, :solution, :status, :status]
    @test v[1].detail == "default_solver: type: answers a value of type Int64"
    @test all(
        x -> startswith(x.detail, "throws ArgumentError: ") &&
             !occursin("ArgumentError: ArgumentError", x.detail),
        v[2:end])

    @test v isa
          Vector{NamedTuple{(:check, :problem, :detail), Tuple{Symbol, String, String}}}
end

@testset "Each branch of a check" begin
    # a status from a step without a solver
    v = conformance_violations(StatusWithoutSolver(), [oscillator(:ode, Float64)])
    @test kinds(v) == [:status, :float32]
    @test occursin("without a solver, not nothing", v[1].detail)

    # a status of another element type than the problem's, from a step with a solver
    v = conformance_violations(Float64Status(), ODES)
    @test kinds(v) == [:status]
    @test occursin("Float32", v[1].problem)
    @test occursin("with a solver, not a GeometricSolvers.SolverStatus{Float32}", v[1].detail)

    # an exception other than an ArgumentError, as a refusal and in the other checks
    v = conformance_violations(Throws(), ODES; unsupported = [oscillator(:ode, Float64)])
    @test kinds(v) == [:refused, :solution, :solution, :status, :status]
    @test v[1].detail == "throws ErrorException: boom; a refusal is an ArgumentError"
    @test all(x -> x.detail == "throws ErrorException: boom", v[2:end])

    # the type of the exception, once, before a message that begins with its name, before one
    # that begins with a longer word, and before one that begins with its qualified name
    v = conformance_violations(ExplicitEuler(), ODES;
        convergence = (; convergence_of(:ode; order = 1)...,
            reference = prob -> throw(DomainError(-1))))
    @test kinds(v) == [:order]
    @test only(v).detail == "throws DomainError with -1:"
    v = conformance_violations(ThrowsBoom(), ODES)
    @test kinds(v) == [:solution, :solution, :status, :status]
    @test all(x -> x.detail == "throws $(Boom): Boomed", v)
    v = conformance_violations(ThrowsPlain(), ODES)
    @test kinds(v) == [:solution, :solution, :status, :status]
    @test all(x -> x.detail == "throws $(Faults.Plain)(1)", v)
    @test GIB.Conformance.threw(Faults.Named(1)) == "throws Named: code 1"

    # a solution of another element type than the problem's, in q and in p
    v = conformance_violations(OwnSolution(), [oscillator(:ode, Float64)])
    @test kinds(v) == [:solution, :float32]
    @test v[1].detail == "q is not of the element type Float64"
    v = conformance_violations(OwnSolution(), [oscillator(:pode, Float64)])
    @test occursin("p is not of the element type Float64", v[1].detail)

    # a successful solution without q
    v = conformance_violations(NoQ(), [oscillator(:ode, Float64)])
    @test kinds(v) == [:solution, :float32]
    @test v[1].detail == "the solution has no q"

    # each ratio lies within atol of (Δtᵢ/Δtᵢ₊₁)^order: one ratio outside is a violation
    @test kinds(conformance_violations(ExplicitEuler(), ODES;
        convergence = (; convergence_of(:ode; order = 1)..., atol = 0.03))) == [:order]

    # steps that do not halve: the step ratio 4 gives an error ratio near 4 at order 1, which
    # lies within atol of 4^1 and not of 4^2
    quarter = (; convergence_of(:ode; order = 1)..., timesteps = (0.1, 0.025))
    single = [oscillator(:ode, Float32)]
    @test conformance_violations(ExplicitEuler(), single; convergence = quarter) == []
    @test kinds(conformance_violations(ExplicitEuler(), single;
        convergence = (; quarter..., order = 2))) == [:order]
    # a later ratio outside is a violation where the first lies inside: at order 2, the steps
    # 0.1, 0.1 give the ratio 1 = 1^2, and the steps 0.1, 0.05 a ratio near 2, far from 2^2
    @test kinds(conformance_violations(ExplicitEuler(), single;
        convergence = (; quarter..., order = 2, timesteps = (0.1, 0.1, 0.05)))) == [:order]

    # the default tolerance is 0.2, and the default timesteps are 0.1, 0.05 and 0.025: the
    # ratios 2.05 and 2.03 lie more than 0.2 and less than 0.3 from 2.3
    builds = Float64[]
    c = (; order = log2(2.3), reference = exact_solution,
        problem = Δt -> (push!(builds, Δt); odeproblem(; timestep = Δt)))
    @test kinds(conformance_violations(ExplicitEuler(), ODES; convergence = c)) == [:order]
    @test builds == [0.1, 0.05, 0.025]
    @test conformance_violations(ExplicitEuler(), ODES; convergence = (;
        c..., atol = 0.3)) == []
end

@testset "Each problem has its own entry" begin
    v = conformance_violations(Mute(), ODES;
        unsupported = [oscillator(:pode, Float64), oscillator(:ode, Float64)])
    @test kinds(v) == [:refused, :refused]
    @test v[1].problem != v[2].problem
    @test occursin("PODE", v[1].problem) && occursin("ODE", v[2].problem)
    @test occursin("does not name", v[1].detail)
    @test occursin("returns", v[2].detail)
end

@testset "The arguments at their edges" begin
    # no supported problem: refused before any problem is integrated
    nothing_supported = r"^ArgumentError: conformance_violations takes at least one supported problem"
    @test_throws nothing_supported conformance_violations(ImplicitMidpoint(), ())
    @test_throws nothing_supported conformance_violations(ImplicitMidpoint(), [])
    @test_throws nothing_supported test_conformance(ImplicitMidpoint(), ())

    # a convergence without one of its three keys names the key
    full = convergence_of(:ode; order = 2)
    for key in (:order, :problem, :reference)
        c = Base.structdiff(full, NamedTuple{(key,)})
        @test_throws Regex("^ArgumentError: convergence lacks `$(key)`") conformance_violations(
            ImplicitMidpoint(), ODES; convergence = c)
    end
    @test_throws r"^ArgumentError: convergence takes no key `orders`" conformance_violations(
        ImplicitMidpoint(), ODES; convergence = (; full..., orders = 2))
    @test_throws r"^ArgumentError: convergence takes at least two timesteps" conformance_violations(
        ImplicitMidpoint(), ODES; convergence = (; full..., timesteps = (0.1,)))
    @test_throws r"^ArgumentError: convergence is a NamedTuple" conformance_violations(
        ImplicitMidpoint(), ODES; convergence = 2)

    # the refusals come before the first step and the first call of the problem builder
    STEPS[] = 0
    builds = Ref(0)
    counting = (; order = 1, problem = Δt -> (builds[] += 1; oscillator(:ode, Float64)))
    @test_throws r"^ArgumentError: convergence lacks `reference`" conformance_violations(
        Counted(), ODES; convergence = counting)
    @test STEPS[] == 0 && builds[] == 0
    @test kinds(conformance_violations(Counted(), ODES)) == []
    @test STEPS[] > 0

    # an empty list of unsupported problems gives no :refused entry
    @test conformance_violations(ImplicitMidpoint(), ODES; unsupported = ()) == []

    # an exception out of the problem or the reference is an :order violation naming its type
    v = conformance_violations(ExplicitEuler(), ODES;
        convergence = (; full..., problem = Δt -> error("no problem")))
    @test kinds(v) == [:order] && occursin("ErrorException", only(v).detail)
end

@testset "An interrupt is thrown again" begin
    @test conformance_violations(Interrupted(), ODES) == []
    @test_throws InterruptException conformance_violations(Interrupted(), ODES;
        unsupported = [oscillator(:pode, Float64)])
    @test_throws InterruptException conformance_violations(Interrupted(),
        [oscillator(:pode, Float64), oscillator(:pode, Float32)])
    @test_throws InterruptException conformance_violations(ExplicitEuler(), ODES;
        convergence = (; convergence_of(:ode; order = 1)...,
            reference = _ -> throw(InterruptException())))
end

@testset "test_conformance records one test per check and problem" begin
    good = probe_counts(() -> test_conformance(ImplicitMidpoint(), ODES))
    # :interface, two :solution, two :status, :float32
    @test good == (pass = 6, fail = 0, error = 0)

    good = probe_counts(() -> test_conformance(ExplicitEuler(), ODES;
        unsupported = [oscillator(:pode, Float64)],
        convergence = convergence_of(:ode; order = 1)))
    @test good == (pass = 8, fail = 0, error = 0)

    bad = with_logger(NullLogger()) do
        probe_counts(() -> test_conformance(NaNStep(), ODES))
    end
    @test bad == (pass = 4, fail = 2, error = 0)

    # it returns its testset, named after the method
    ts = Test.DefaultTestSet("probe")
    returned = Test.@with_testset ts test_conformance(ImplicitMidpoint(), ODES)
    @test returned isa Test.DefaultTestSet
    @test returned.description == "ImplicitMidpoint"
end

@testset "author hooks" begin
    @test Base.ispublic(GeometricIntegratorsBase, :Conformance)
    @test !Base.isexported(GeometricIntegratorsBase, :Conformance)
    @test Base.ispublic(GeometricIntegratorsBase, :initsolver)
    @test !Base.isexported(GeometricIntegratorsBase, :initsolver)
    @test Base.Docs.hasdoc(GeometricIntegratorsBase, :initsolver)
    @test occursin("initsolver(solver, method, caches, p; options...)",
        string(Base.Docs.doc(GIB.initsolver)))
end
