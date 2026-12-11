"""
    GeometricIntegratorsBase.Conformance

The conformance test of a `GeometricMethod` against the protocol of this package, for the author
of a method: `conformance_violations` returns the violations of a method on the author's problems,
and `test_conformance` runs one `@test` per check and problem. `using
GeometricIntegratorsBase.Conformance` brings both names.
"""
module Conformance

using Test: @test, @testset

import GeometricBase
import GeometricSolvers
using GeometricBase: datatype, equation
using GeometricSolutions: ReturnCode, relative_maximum_error

using ..GeometricIntegratorsBase: GeometricMethod, hassolver, init, initmethod, integrate,
                                  step!

export conformance_violations, test_conformance

const Violation = NamedTuple{(:check, :problem, :detail), Tuple{Symbol, String, String}}

const CONVERGENCE_REQUIRED = (:order, :problem, :reference)
const CONVERGENCE_DEFAULTS = (; timesteps = (0.1, 0.05, 0.025), atol = 0.2)
const CONVERGENCE_KEYS = (CONVERGENCE_REQUIRED..., keys(CONVERGENCE_DEFAULTS)...)

"""
    conformance_violations(method, supported; unsupported = (), convergence = nothing)

The violations of the protocol of this package by `method` on the problems `supported`, which
`method` implements, and `unsupported`, which it does not. The answer is a
`Vector{NamedTuple{(:check, :problem, :detail), Tuple{Symbol, String, String}}}`, empty for a
conforming method. `problem` names the list, the position, the equation and the data type of
the problem of an entry; it is empty for `:interface` and `:float32`, and `"convergence"` for
`:order`. A check per problem gives at most one entry per problem. The entries come in the order
of the checks:

- `:interface`, once: one entry per entry of `GeometricBase.interface_violations(method)`.
- `:refused`, per problem of `unsupported`: `integrate(prob, method)` raises an `ArgumentError`
  whose message names the method, as `nameof(typeof(method))` or as
  `nameof(typeof(initmethod(method, prob)))`, and `nameof(typeof(equation(prob)))`, each as a
  whole word. An exception out of `initmethod(method, prob)` is the refusal, and then only
  `nameof(typeof(method))` names the method.
- `:solution`, per problem of `supported`: `integrate(prob, method)` returns a solution whose
  `retcode` is `ReturnCode.Success`, and whose `q`, and `p` where the solution has it, are finite
  and of the element type `datatype(prob)`.
- `:status`, per problem of `supported`: `step!(init(prob, method))` returns a
  `GeometricSolvers.SolverStatus{datatype(prob)}` for an integrator with a solver, and `nothing`
  for an integrator without one.
- `:float32`, once: a problem of `supported` has the data type `Float32`.
- `:order`, once, where `convergence` is given: the order of convergence of `method`.

An exception out of `integrate`, `init` or `step!` in a check, or out of `problem` or
`reference` of `convergence`, is a violation of that check whose `detail` names the exception's
type. An `InterruptException` is thrown again. A problem in both lists is checked as each list
says.

`convergence` is `nothing` or a `NamedTuple`
`(; order, problem, reference, timesteps = (0.1, 0.05, 0.025), atol = 0.2)`. For each `Δt` of
`timesteps`, `problem(Δt)` builds a problem and `reference(prob)` its reference solution; the
error of a run is the larger of the maximum relative errors of `q` and `p`
(`GeometricSolutions.relative_maximum_error`), and each ratio `errᵢ / errᵢ₊₁` of the errors of
consecutive timesteps lies within `atol` of `(Δtᵢ / Δtᵢ₊₁)^order`, which is `2^order` for the
default timesteps.

An empty `supported`, a `convergence` that lacks `order`, `problem` or `reference`, has another
key or fewer than two `timesteps`, and a `convergence` that is no `NamedTuple` raise an
`ArgumentError` before any problem is integrated.
"""
function conformance_violations(method::GeometricMethod, supported;
        unsupported = (), convergence = nothing)
    Violation[(; check, problem, detail)
              for (check, problem, details) in outcomes(method, supported; unsupported, convergence)
              for detail in details]
end

"""
    test_conformance(method, supported; unsupported = (), convergence = nothing)

Run the checks of [`conformance_violations`](@ref) on `method` in one `@testset` named after
`method`, with one `@test` per check and problem, and return the testset. A violation fails its
`@test`, and the test shows the check, the problem and the details. Inside another testset, the
testset nests, and its failures fail the enclosing testset. The arguments are refused as
`conformance_violations` refuses them, before the testset begins.
"""
function test_conformance(method::GeometricMethod, supported;
        unsupported = (), convergence = nothing)
    results = outcomes(method, supported; unsupported, convergence)
    @testset "$(nameof(typeof(method)))" begin
        for (check, problem, details) in results
            @test (check, problem, details) == (check, problem, String[])
        end
    end
end

# The checks of `conformance_violations`, one `(check, problem, details)` per check and problem,
# with an empty `details` for a check that holds.
function outcomes(method::GeometricMethod, supported; unsupported, convergence)
    supported, unsupported = collect(supported), collect(unsupported)
    isempty(supported) && throw(ArgumentError(
        "conformance_violations takes at least one supported problem: a check that integrates " *
        "nothing proves nothing"))
    convergence = convergence_settings(convergence)

    results = Tuple{Symbol, String, Vector{String}}[]
    push!(results, (:interface, "", guarded(() -> interface_details(method))))
    for (i, prob) in enumerate(unsupported)
        push!(results, (:refused, label("unsupported", i, prob),
            guarded(() -> refused_details(method, prob))))
    end
    for (i, prob) in enumerate(supported)
        push!(results, (:solution, label("supported", i, prob),
            guarded(() -> solution_details(method, prob))))
    end
    for (i, prob) in enumerate(supported)
        push!(results, (:status, label("supported", i, prob),
            guarded(() -> status_details(method, prob))))
    end
    push!(results,
        (:float32, "",
            any(prob -> datatype(prob) === Float32, supported) ? String[] :
            ["no supported problem has the data type Float32"]))
    convergence === nothing ||
        push!(results, (
            :order, "convergence", guarded(() -> order_details(method, convergence))))
    return results
end

# `convergence` with its defaults, or `nothing`; refuses a missing, an unknown key and fewer than
# two timesteps.
convergence_settings(::Nothing) = nothing

function convergence_settings(convergence::NamedTuple)
    for key in CONVERGENCE_REQUIRED
        haskey(convergence, key) || throw(ArgumentError("convergence lacks `$(key)`"))
    end
    for key in keys(convergence)
        key in CONVERGENCE_KEYS || throw(ArgumentError(
            "convergence takes no key `$(key)`; its keys are $(join(CONVERGENCE_KEYS, ", "))"))
    end
    settings = merge(CONVERGENCE_DEFAULTS, convergence)
    length(settings.timesteps) ≥ 2 || throw(ArgumentError(
        "convergence takes at least two timesteps, got $(repr(settings.timesteps))"))
    return settings
end

function convergence_settings(convergence)
    throw(ArgumentError("convergence is a NamedTuple (; order, problem, reference) or nothing, " *
                        "got a $(typeof(convergence))"))
end

# The name of a problem in an entry: its list, its position there, its equation and data type.
function label(list, i, prob)
    "$(list)[$(i)]: $(nameof(typeof(equation(prob)))) in $(datatype(prob))"
end

# The details of `f()`; an exception is one detail that names its type. An `InterruptException`
# is thrown again.
function guarded(f)
    try
        return f()
    catch e
        e isa InterruptException && rethrow()
        return [threw(e)]
    end
end

# The first line of the message of `e`, after its type where the message does not begin with the
# type's name or its qualified name.
function threw(e)
    text = first(split(sprint(showerror, e), '\n'))
    names = (string(nameof(typeof(e))), string(typeof(e)))
    any(name -> startswith(text, name * r"(?!\w)"), names) ? "throws $(text)" :
    "throws $(typeof(e)): $(text)"
end

function interface_details(method)
    ["$(v.f): $(v.kind): $(v.detail)" for v in GeometricBase.interface_violations(method)]
end

# The refusal names the method as the caller passes it or as `initmethod` returns it, and the
# equation. Where `initmethod` throws, its exception is the refusal, and only the caller's name
# counts.
function refused_details(method, prob)
    caller = inner = string(nameof(typeof(method)))
    equation_name = string(nameof(typeof(equation(prob))))
    e = try
        inner = string(nameof(typeof(initmethod(method, prob))))
        integrate(prob, method)
        return ["integrate returns a solution of a problem that the method does not support"]
    catch e
        e isa InterruptException && rethrow()
        e
    end
    e isa ArgumentError || return [threw(e) * "; a refusal is an ArgumentError"]
    wanted = (unique([caller, inner]), [equation_name])
    named = name -> occursin(r"(?<!\w)" * name * r"(?!\w)", e.msg)
    unnamed = [join(names, " or ") for names in wanted if !any(named, names)]
    isempty(unnamed) ? String[] :
    ["the ArgumentError does not name $(join(unnamed, " and ")): $(e.msg)"]
end

function solution_details(method, prob)
    sol = integrate(prob, method)
    T = datatype(prob)
    details = String[]
    sol.retcode == ReturnCode.Success || push!(details, "the retcode is $(sol.retcode)")
    hasproperty(sol, :q) || push!(details, "the solution has no q")
    for key in (:q, :p)
        hasproperty(sol, key) || continue
        series = getproperty(sol, key)
        all(x -> eltype(x) == T, series) ||
            push!(details, "$(key) is not of the element type $(T)")
        all(x -> all(isfinite, x), series) || push!(details, "$(key) is not finite")
    end
    return isempty(details) ? details : [join(details, "; ")]
end

function status_details(method, prob)
    run = init(prob, method)
    status = step!(run)
    T = datatype(prob)
    if hassolver(run.integrator)
        status isa GeometricSolvers.SolverStatus{T} ? String[] :
        ["step! returns a $(typeof(status)) for an integrator with a solver, not a " *
         "GeometricSolvers.SolverStatus{$(T)}"]
    else
        status === nothing ? String[] :
        ["step! returns a $(typeof(status)) for an integrator without a solver, not nothing"]
    end
end

function order_details(method, convergence)
    (; order, problem, reference, timesteps, atol) = convergence
    errors = map(timesteps) do Δt
        prob = problem(Δt)
        maxerror(integrate(prob, method), reference(prob))
    end
    ratios = [errors[i] / errors[i + 1] for i in 1:(length(errors) - 1)]
    expected = [(timesteps[i] / timesteps[i + 1])^order for i in 1:(length(timesteps) - 1)]
    all(abs.(ratios .- expected) .≤ atol) ? String[] :
    ["the error ratios $(ratios) at the timesteps $(timesteps) do not all lie within $(atol) " *
     "of the step ratios to the power $(order), $(expected)"]
end

function maxerror(sol, ref)
    err = relative_maximum_error(sol, ref)
    hasproperty(err, :p) ? max(err.q, err.p) : err.q
end

end
