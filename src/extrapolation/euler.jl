@doc raw"""
Euler extrapolation method with arbitrary order p.

Solves the ordinary differential equation
```math
\begin{aligned}
\dot{x} &= v(t, x) , &
x(t_0) &= x_0 ,
\end{aligned}
```

for $x_1 = x(t_1)$, and is called with

```julia
extrapolate!(t₀, x₀, t₁, x₁, problem, EulerExtrapolation(s))
```

where

* `t₀`: initial time
* `t₁`: final   time
* `x₀`: initial value $x_0 = x(t_0)$
* `x₁`: final   value $x_1 = x(t_1)$
* `problem`: [`ODEProblem`](@extref GeometricEquations.ODEProblem),
  [`SODEProblem`](@extref GeometricEquations.SODEProblem), `PoissonODEProblem`, or
  `MetriplecticODEProblem` whose solution to extrapolate
* `s`:  number of interpolations (order $p=s+1$)

When `!hasinitialguess(problem)`, `extrapolate!` copies `x₀` into `x₁` (after checking that
`axes(x₀) == axes(x₁)`) and `solutionstep!` copies `history[1].q` into `sol.q` and zero-fills
`sol.q̇`.

"""
struct EulerExtrapolation <: Extrapolation
    s::Int
    function EulerExtrapolation(s = default_extrapolation_stages)
        s ≥ 0 || throw(ArgumentError("Number of stages s must be non-negative, got $s"))
        new(s)
    end
end

function extrapolate!(t₀::TT, x₀::AbstractArray{DT},
        t₁::TT, x₁::AbstractArray{DT},
        problem::ExtrapolationProblemODE,
        extrap::EulerExtrapolation) where {DT, TT}
    axes(x₀) == axes(x₁) || throw(ArgumentError("x₀ and x₁ must have the same axes"))

    if !hasinitialguess(problem)
        x₁ .= x₀
        return x₁
    end

    F = collect(1:(extrap.s + 1))
    σ = (t₁ - t₀) ./ F
    pts = [copy(x₀) for _ in F]

    vᵢ = zero(x₀)

    for i in F
        for k in 0:(F[i] - 1)
            initialguess(problem).v(vᵢ, t₀ + k * σ[i], pts[i], parameters(problem))
            pts[i] .+= σ[i] * vᵢ
        end
    end

    aitken_neville!(x₁, zero(TT), σ, pts)

    return x₁
end

_time_value(t::TimeVariable) = value(t)
_time_value(t) = t

function extrapolate!(sol, history, problem::ExtrapolationProblemODE, extrap::EulerExtrapolation)
    extrapolate!(
        _time_value(history.t), history.q, _time_value(sol.t), sol.q, problem, extrap)
    return sol
end

function solutionstep!(sol, history, problem::ExtrapolationProblemODE,
        extrap::EulerExtrapolation)
    extrapolate!(history[1].t, history[1].q, sol.t, sol.q, problem, extrap)
    if hasinitialguess(problem)
        initialguess(problem).v(sol.q̇, sol.t, sol.q, parameters(problem))
    else
        fill!(sol.q̇, zero(eltype(sol.q̇)))
    end
    return sol
end
