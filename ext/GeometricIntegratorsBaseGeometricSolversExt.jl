module GeometricIntegratorsBaseGeometricSolversExt

# Solves the nonlinear system of a time step with a method of GeometricSolvers, selected by
# passing it as the `solver` of `GeometricIntegrator` or as the `default_solver` of a method. The
# SimpleSolvers path stays the default of `ImplicitEuler`, `ImplicitMidpoint` and
# `CrankNicolson`: their `default_solver` returns a SimpleSolvers method.

using GeometricIntegratorsBase: CacheDict, DEFAULT_F_STALL_WINDOW, GeometricMethod,
                                nlsolution,
                                residual!
using GeometricBase: GeometricBase, AbstractSolver, AbstractSolverState
using GeometricEquations: equation
using SimpleSolvers: SimpleSolvers, NonlinearSolverException

import GeometricIntegratorsBase: initsolver, issolvermethod
import GeometricSolvers as GS

# a GeometricSolvers method is a `default_solver` that the contract of `GeometricMethod` accepts
issolvermethod(::GS.NonlinearMethod) = true

# The solver of an integrator for a GeometricSolvers method `method`, with its `options`.
#
# `GS.init` needs the iterate and the parameters `(sol, params, int)` of a step, so the
# `GS.NonlinearSolver` is built at the first step and held in `held` for every later step. Its
# type holds the type of the parameters, which holds the integrator, which holds this solver, so
# a typed field would make a type cycle: `held` is a `RefValue{Any}`, and `GS.solve!` dispatches
# on the type of the solver it holds. The status it returns is asserted as a
# `GS.SolverStatus{R}`, so the status of a step is inferred. `failures` counts the steps that
# returned a code that warns.
struct GeometricSolver{M <: GS.NonlinearMethod, R <: Real, O <: GS.Options{R}} <:
       AbstractSolver
    method::M
    options::O
    held::Base.RefValue{Any}
    failures::Base.RefValue{Int}
end

# The status of the last step of a `GeometricSolver`; `nothing` before the first step.
mutable struct GeometricSolverState{R <: Real} <: AbstractSolverState
    status::Union{Nothing, GS.SolverStatus{R}}
end

function GeometricBase.SolverState(::GeometricSolver{M, R}) where {M, R}
    GeometricSolverState{R}(nothing)
end

SimpleSolvers.config(s::GeometricSolver) = s.options
SimpleSolvers.status(::GeometricSolver, state::GeometricSolverState) = state.status

function initsolver(solvermethod::GS.NonlinearMethod, method::GeometricMethod,
        caches::CacheDict; f_stall_window = DEFAULT_F_STALL_WINDOW, kwargs...)
    # the same check, and the same text, as the SimpleSolvers method of `initsolver`
    x = nlsolution(caches)
    ismissing(x) && throw(ArgumentError(string(
        nameof(typeof(method)), " does not support problems of type ",
        nameof(typeof(equation(caches.problem))), ".")))

    # GeometricSolvers has no stall window; its `max_stalls` stops a solve after that many
    # consecutive stalled steps. The default window is dropped, and a window that the caller sets
    # is refused rather than ignored.
    isequal(f_stall_window, DEFAULT_F_STALL_WINDOW) || throw(ArgumentError(
        "f_stall_window = $(f_stall_window) has no counterpart in GeometricSolvers; " *
        "a GeometricSolvers method takes only the default"))

    # an `f_abstol` that is no non-negative number is refused here, before `Options`, with this
    # package's message
    f_abstol = get(kwargs, :f_abstol, 0)
    f_abstol isa Real && f_abstol >= 0 || throw(ArgumentError(
        "f_abstol = $(f_abstol) is refused: a GeometricSolvers method needs a non-negative number"))

    # every other option passes on: `Options` raises a `MethodError` on a key it does not know
    GeometricSolver(solvermethod, GS.Options(real(eltype(x)); kwargs...), Ref{Any}(nothing), Ref(0))
end

function SimpleSolvers.solve_with_status!(
        x, s::GeometricSolver{M, R}, state::GeometricSolverState, params) where {M, R}
    held = s.held[]
    if held === nothing
        held = GS.init(
            GS.NonlinearProblem(residual!), x, s.method, params; options = s.options)
        s.held[] = held
    end
    st = last(GS.solve!(held, x, params))::GS.SolverStatus{R}
    state.status = st
    return report(s, st)
end

# `NONFINITE` and `SINGULAR` throw the exception that `integrate!` catches, so the solution stays
# valid up to the step before. The other codes but `SUCCESS` warn at the occurrences
# 1, 2, 4, 8, … of any of them in one solver, and return the status.
function report(s::GeometricSolver, st::GS.SolverStatus)
    st.code == GS.SUCCESS && return st
    if st.code == GS.NONFINITE || st.code == GS.SINGULAR
        throw(NonlinearSolverException(
            "GeometricSolvers returned $(st.code) after $(st.iterations) iterations, " *
            "with residual norm $(st.fnorm)"))
    end
    n = (s.failures[] += 1)
    ispow2(n) &&
        @warn "GeometricSolvers returned $(st.code) (occurrence $(n) of this solver)" st.iterations st.fnorm
    return st
end

end
