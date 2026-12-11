
"""
    default_options(method, problem)

The options a `method` is solved with unless the caller says otherwise. They reach the nonlinear
solver as the keyword arguments of `initsolver`, which builds `GeometricSolvers.Options` from
them in the real type of the solver's iterate.

`GeometricIntegrator` *merges* them with the options it is handed —
`merge(default_options(method, problem), options)` in `src/integrator.jl` — so a caller who sets
one of them keeps the rest.

The bundle is queried on the `initmethod`-specialised method, so `solversize` below sees the
concrete integrator rather than the method the caller named: `LobattoIIIA(2)` on a 2-dof ODE
arrives here as a `DIRK` with `solversize == 2`, `RadauIIA(2)` as an `IRK` with `solversize == 4`.

* `min_iterations = 1` — without it, a solve whose initial guess already satisfies the stopping
  criteria takes no step at all, and the extrapolated initial guesses used throughout this package
  are regularly that good.
* `f_abstol` scales with the size of the solver system: `max(8, solversize(method, problem))`
  residual components at `eps(datatype(problem))` apiece, because the norm of a residual sitting
  on its round-off floor grows with the number of components it sums. `f_reltol` is no substitute
  — it is anchored at the *initial* residual, so a good initial guess makes the relative gate
  tighter rather than looser. The floor is 8 and not 2 because the smallest solver systems are
  genuinely tiny: at `2eps ≈ 4.4e-16` the `DIRK` case above sits below its own round-off floor
  and stagnates, whereas `8eps ≈ 1.78e-15` clears every floor measured downstream.
* `f_reltol = zero(datatype(problem))` — GeometricSolvers stops a solve once the residual norm is
  at most `max(f_abstol, f_reltol * fnorm₀)`, with `fnorm₀` the residual norm of the initial
  guess. At its default, `√eps`, the relative bound lies above an `f_abstol` of `8eps` unless
  `fnorm₀` is below about 1.2e-7, so the relative test can end a solve long before `f_abstol`
  does: in the integrators of GeometricIntegrators, Newton then stops after about two iterations
  near a residual norm of 1e-12, and the solutions miss their accuracy bounds. With
  `f_reltol = 0`, `f_abstol` alone ends a solve.

A key that neither the caller nor `default_options` sets keeps the default of GeometricSolvers,
such as `max_iterations = 100` and `max_stalls = 2`. An `f_abstol` that is no non-negative number
is refused with an `ArgumentError`. An option of SimpleSolvers that GeometricSolvers does not
share, such as `linesearch` or `f_stall_window`, is refused with an `ArgumentError` that names its
replacement; any other key passes to `GeometricSolvers.Options`, which raises a `MethodError` on a
key it does not know. Options are ignored when the solver is `nothing`.

Overriding this is how a downstream family of methods changes solver options in one place rather
than at every call site.
"""
function default_options(method::GeometricMethod, problem::GeometricProblem)
    (
        min_iterations = 1,
        f_abstol = max(8, solversize(method, problem)) * eps(datatype(problem)),
        f_reltol = zero(datatype(problem))
    )
end

# The options of SimpleSolvers 0.14 (its `Options` and the solver keywords `linesearch`,
# `jacobian` and `linear_solver_method`) that GeometricSolvers' `Options` does not share, each with
# the replacement that the message of its refusal names.
const REMOVED_OPTIONS = (
    linesearch = "use solver = Newton(; globalization = Backtracking()) or another globalization",
    linesearch_max_iterations = "set the maxiter of Backtracking(; maxiter)",
    linear_solver_method = "use solver = Newton(; linsolve = LUFactorization()) or another linear method",
    jacobian = "use solver = Newton(; jacobian = AutoForwardDiff()) or another ADTypes back end",
    regularization_factor = "use solver = Newton(; globalization = LevenbergMarquardt()), the closest counterpart",
    f_stall_window = "use max_stalls, the number of consecutive stalled steps after which GeometricSolvers stops",
    f_stall_factor = "use max_stalls, the number of consecutive stalled steps after which GeometricSolvers stops",
    dogleg_radius_initial = "use solver = Newton(; globalization = DogLeg(; radius))",
    dogleg_radius_shrink = "it has no counterpart in GeometricSolvers",
    dogleg_radius_expand = "it has no counterpart in GeometricSolvers",
    dogleg_radius_max = "it has no counterpart in GeometricSolvers",
    verbosity = "it has no counterpart in GeometricSolvers",
    warn_iterations = "it has no counterpart in GeometricSolvers",
    show_trace = "it has no counterpart in GeometricSolvers",
    store_trace = "it has no counterpart in GeometricSolvers",
    extended_trace = "it has no counterpart in GeometricSolvers",
    show_every = "it has no counterpart in GeometricSolvers",
    x_suctol = "it has no counterpart in GeometricSolvers",
    f_suctol = "it has no counterpart in GeometricSolvers",
    f_mindec = "it has no counterpart in GeometricSolvers",
    f_abstol_break = "it has no counterpart in GeometricSolvers",
    allow_f_increases = "it has no counterpart in GeometricSolvers",
    nan_max_iterations = "it has no counterpart in GeometricSolvers",
    nan_factor = "it has no counterpart in GeometricSolvers"
)

# `GeometricSolvers.Options` in the real type `T` from the merged options of an integrator
function solver_options(::Type{T}; options...) where {T <: Real}
    for key in keys(options)
        replacement = get(REMOVED_OPTIONS, key, nothing)
        replacement === nothing || throw(ArgumentError(
            "$(key) is a SimpleSolvers option, removed in GeometricIntegratorsBase 0.8; $(replacement)"))
    end

    # an `f_abstol` that is no non-negative number is refused here, with this package's message
    f_abstol = get(options, :f_abstol, zero(T))
    f_abstol isa Real && f_abstol >= 0 || throw(ArgumentError(
        "f_abstol = $(f_abstol) is refused: a GeometricSolvers method needs a non-negative number"))

    # every other key passes on: `Options` raises a `MethodError` on a key it does not know
    GeometricSolvers.Options(T; options...)
end

"""
    initsolver(solver, method, caches, p; options...)

Build the solver of an integrator of `method` from `solver`, the solver method that the
integrator is built with, the `CacheDict` `caches` and the options `options`, and return it. The
constructor of `GeometricIntegrator` calls it once, with the options of `default_options` merged
with the caller's. For a GeometricSolvers method, `p` is a prototype of the parameters of a step,
`(sol, params, withoutsolver(int))`, as `step_parameters` gives it: GeometricSolvers types its
solver by the type of `p` and refuses a step whose parameters have another type. For any other
`solver`, `p` is `nothing`.

The generic methods take `nothing` or a `GeometricSolvers.NonlinearMethod`, and refuse any other
`solver` with an `ArgumentError`. A method that solves no nonlinear system has no `nlsolution`
in its caches, and takes `nothing`; a method that solves one refuses `nothing`. A method that has
no cache for the problem at hand does not implement it, and a `GeometricSolvers.NonlinearMethod`
raises an `ArgumentError` that names the method and the equation: without the check the generic
`NoCache` fallback of `Cache` propagates a `missing` solution vector into the solver constructor,
where it fails with an error that gives no hint as to why.

`initsolver` is public and not exported. A package adds a method for its own method type where
the solver depends on the element type of the problem or on an option, and writes
`GeometricIntegratorsBase.initsolver(…) = …`; a solver that depends on the method alone is the
answer of `default_solver`. Such a method types `solver` as well as `method`, for example as
`solver::GeometricSolvers.NonlinearMethod`: with an untyped `solver` it is ambiguous with the
generic methods.
"""
function initsolver(::Nothing, method::GeometricMethod, caches::CacheDict, p; options...)
    ismissing(nlsolution(caches)) || throw(ArgumentError(
        "$(nameof(typeof(method))) solves a nonlinear system; solver = nothing is refused"))
    return nothing
end

function initsolver(
        solvermethod::GeometricSolvers.NonlinearMethod, method::GeometricMethod,
        caches::CacheDict, p; options...)
    x = nlsolution(caches)
    ismissing(x) && throw(ArgumentError(string(
        nameof(typeof(method)), " does not support problems of type ",
        nameof(typeof(equation(caches.problem))), ".")))

    GeometricSolvers.init(GeometricSolvers.NonlinearProblem(residual!), x, solvermethod, p;
        options = solver_options(real(eltype(x)); options...))
end

function initsolver(s, ::GeometricMethod, ::CacheDict, p; options...)
    throw(ArgumentError(
        "solver = $(repr(s)) is refused: an integrator takes nothing or a GeometricSolvers.NonlinearMethod"))
end

"""
    withoutsolver(int::GeometricIntegrator)

The integrator `int` without its solver: a `GeometricIntegrator` with the problem, the method,
the caches and the initial guess of `int`, and the solver `nothing`. It is the last of the
parameters `(sol, params, withoutsolver(int))` that the residual of a step receives. Every
`residual!`, `components!` and `update!` dispatches on `GeometricIntegrator{<:M, <:P}` and accepts
the view unchanged. The view holds four references and is built at each step at no cost.
"""
function withoutsolver(int::GeometricIntegrator)
    GeometricIntegrator(problem(int), method(int), caches(int), nothing, iguess(int))
end

"""
    solve_step!(int::GeometricIntegrator, sol, params)

Solve the nonlinear system of one step of `int` in `nlsolution(int)`, with `solver(int)` and the
parameters `(sol, params, withoutsolver(int))`, and return the step's
`GeometricSolvers.SolverStatus`. Parameters `params` of another type than the problem's raise
GeometricSolvers' `ArgumentError`.

The generic `integrate_step!` calls it before `update!`; a method whose step does more than
solve and update calls it in its own `integrate_step!`.
"""
function solve_step!(int::GeometricIntegrator, sol, params)
    last(GeometricSolvers.solve!(solver(int), nlsolution(int), (
        sol, params, withoutsolver(int))))
end

# GeometricSolvers calls the residual with a single parameter argument, whereas the `residual!`
# methods of the integrators take the parameters of a step, `(sol, params, int)`, one by one.
residual!(y, x, parameters::Union{Tuple, NamedTuple}) = residual!(y, x, parameters...)
