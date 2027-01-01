using GeometricIntegratorsBase

import GeometricBase
import GeometricSolvers

const GIB = GeometricIntegratorsBase
const GS = GeometricSolvers

# The oscillator with its data, its time and its parameters in `T`. The test file includes
# `harmonic_oscillator.jl` first.
function oscillator(::Type{T}; timestep = T(1) / 10) where {T}
    sodeproblem(T.(HarmonicOscillator.x₀); timespan = (zero(T), one(T)), timestep,
        parameters = (m = one(T), k = one(T) / 2, ω = sqrt(one(T) / 2)))
end

# a splitting method that returns the stages it holds, for every number of pieces
struct FixedStages <: AbstractSplittingMethod
    f::Vector{Int}
    c::Vector{Float64}
end
function GeometricBase.coefficients(m::FixedStages, ::Int, ::Type{T} = Float64) where {T}
    (m.f, T.(m.c))
end

quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())

# A status of the code `code` with `iterations` iterations; the other fields are set so that the
# kept status of a merge shows in its `stepnorm`.
function status(code, iterations, ::Type{R} = Float64; f_calls = 1, fnorm = 0,
        step_failures = 0, jvp_calls = 0) where {R}
    GS.SolverStatus{R}(code, Int16(f_calls), Int32(iterations), R(fnorm), R(iterations),
        Int32(step_failures), false, false, Int16(jvp_calls), Int32(-1), R(NaN), R(NaN),
        R(NaN), false, false)
end

# an explicit Euler method whose cache carries a quarter of the last update into the next step,
# so that a run from a stale carry gives other states
struct CarryEuler <: GIB.ODEMethod end
struct CarryCache{DT} <: GIB.ODEIntegratorCache{DT}
    v::Vector{DT}
    carry::Vector{DT}
end
function GIB.Cache{ST}(problem::GIB.ProblemODE, ::CarryEuler; kwargs...) where {ST}
    q = initial_conditions(problem).q
    CarryCache{ST}(zeros(ST, axes(q)), zeros(ST, axes(q)))
end
GIB.CacheType(ST, ::GIB.ProblemODE, ::CarryEuler) = CarryCache{ST}
GIB.reset!(c::CarryCache) = (c.carry .= 0; nothing)
function GIB.integrate_step!(sol, history, params, int::GeometricIntegrator{<:CarryEuler})
    c, h = GIB.cache(int), timestep(int)
    GIB.equations(int).v(c.v, sol.t - h, sol.q, params)
    c.carry .= h .* c.v .+ c.carry
    sol.q .+= c.carry
    c.carry ./= 4
    return nothing
end
