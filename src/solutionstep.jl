"""
Holds the solution of a geometric equation at a single time step.

It stores all the information that is passed from one time step to the next.
This includes the current state, solution variables, vector fields, and state
data from previous time steps.

## Type Parameters

* `equationType <: GeometricEquation`: type of the geometric equation
* `nHistory`: number of previous time steps to store
* `stateType <: OffsetArray`: type of the `OffsetVector` of [`State`](@extref GeometricBase.State) objects
* `solutionType <: OffsetArray`: type of the `OffsetVector` of solution `NamedTuple`s
* `vectorfieldType <: OffsetArray`: type of the `OffsetVector` of vectorfield `NamedTuple`s
* `internalType <: NamedTuple`: type of the internal variables tuple
* `paramsType <: OptionalParameters`: type of the parameters
* `currentType <: State`: type of the current state
* `previousType <: State`: type of the previous history-state wrapper

## Fields

* `state`: an `OffsetVector` (indexed `0:nHistory`) of [`State`](@extref GeometricBase.State)
  objects holding the state of the current (`state[0]`) and previous `nHistory` time steps.
* `solution`: an `OffsetVector` (indexed `0:nHistory`) of `NamedTuple`s holding the solution
  of the current and previous `nHistory` time steps. `solution[0][k]` is the current solution
  for variable `k`, `solution[1][k]` the solution at the previous time step, and so on.
* `vectorfield`: an `OffsetVector` (indexed `0:nHistory`) of `NamedTuple`s holding the vector
  field of the current and previous `nHistory` time steps, indexed time-first as
  `vectorfield[0][k]`, `vectorfield[1][k]`, and so on.
* `internal`: a `NamedTuple` for integrator-specific internal variables.
* `parameters`: the parameters of the equation.
* `current`: the current [`State`](@extref GeometricBase.State) (`state[0]`).
* `previous`: a `HistoryState` wrapper around `state[1]` providing barred property access
  (such as `solstep.q̄`, `solstep.t̄`).

## Constructors

```julia
SolutionStep{equType}(ics::State, parameters::OptionalParameters = NullParameters(); nhistory = 2, internal = NamedTuple())
SolutionStep(problem::GeometricProblem; kwargs...)
```

The constructor `SolutionStep{equType}(...)` automatically constructs the appropriate
solution step object from the given initial conditions `ics` and `parameters`.
The `internal` field of the solution step is for integrator-specific internal state.
The `solutionstep(integrator, ...)` function is a convenient wrapper to construct
a `SolutionStep` with the correct internal variables for a given integrator.
"""
struct SolutionStep{
    equationType <: GeometricEquation,
    nHistory,
    stateType <: OffsetArray,
    solutionType <: OffsetArray,
    vectorfieldType <: OffsetArray,
    internalType <: NamedTuple,
    paramsType <: OptionalParameters,
    currentType <: State,
    previousType <: State
}
    state::stateType
    solution::solutionType
    vectorfield::vectorfieldType

    internal::internalType
    parameters::paramsType

    current::currentType
    previous::previousType

    function SolutionStep{equType}(
            ics::State, parameters::OptionalParameters = NullParameters();
            nhistory = 2, internal = NamedTuple()) where {equType}
        nhistory ≥ 1 || throw(ArgumentError("nhistory must be at least 1, got $nhistory"))

        # create state vector according to the variables in ics
        states = OffsetVector([State(ics; initialize = false) for _ in 0:nhistory], 0:nhistory)

        # create solution vector from the solution variables in states
        solutions = OffsetVector([solution(st) for st in states], 0:nhistory)

        # create vectorfield vector from the vectorfield variables in states
        vectorfields = OffsetVector([vectorfield(st) for st in states], 0:nhistory)

        # create wrappers for current and previous state
        current = states[0]
        previous = HistoryState(states[1])

        # create solstep
        solstep = new{equType, nhistory,
            typeof(states),
            typeof(solutions),
            typeof(vectorfields),
            typeof(internal),
            typeof(parameters),
            typeof(current),
            typeof(previous)}(
            states, solutions, vectorfields, internal, parameters, current, previous
        )

        # copy initial conditions to current solution of solstep
        copy!(solstep, ics)

        return solstep
    end
end

function SolutionStep(problem::GeometricProblem{superType}; kwargs...) where {superType <:
                                                                              GeometricEquation}
    SolutionStep{superType}(initialstate(problem), parameters(problem); kwargs...)
end

# function SolutionStep(problem::GeometricProblem, extrap::Extrapolation = default_extrapolation(); kwargs...)
#     solstep = SolutionStep(initial_conditions(problem), parameters(problem); kwargs...)
#     initialize!(solstep, problem, extrap)
#     return solstep
# end

function _compute_vectorfields!(st::State, prob::GeometricProblem)
    if hasinitialguess(prob) || prob isa DELEProblem
        compute_vectorfields!(st, prob)
    else
        _zero_vectorfields!(st)
    end
    return nothing
end

function _zero_vectorfields!(st::State)
    foreach(v -> fill!(v, zero(eltype(v))), values(vectorfield(st)))
    return nothing
end

# Evaluates the vector fields of `st` where `compute_vf` is `true`, and sets them to zero where it
# is `false`.
function _update_vectorfields!(st::State, prob::GeometricProblem, compute_vf::Bool)
    compute_vf ? _compute_vectorfields!(st, prob) : _zero_vectorfields!(st)
end

# An integrator to which no method of `method` applies takes the default of `needs_vectorfields`.
function _needs_vectorfields(int::AbstractIntegrator)
    !applicable(method, int) || needs_vectorfields(method(int))
end

function solutionstep(int::AbstractIntegrator, sol;
        extrap::Extrapolation = default_extrapolation(method(int)), kwargs...)
    # create solutionstep
    solstep = SolutionStep(problem(int); internal = internal_variables(method(int), problem(int)), kwargs...)

    # copy initial conditions from sol
    copy!(solstep, sol)

    # compute vector fields for initial conditions, or set them to zero
    compute_vf = _needs_vectorfields(int)
    _update_vectorfields!(state(solstep, 0), problem(int), compute_vf)

    # initialize solution step history
    initialize!(solstep, problem(int), extrap; compute_vf)

    return solstep
end

function hasstatevariable(::SolutionStep{ET, NH, ST, SOLT, VT, IT, PT, CT, HT},
        s::Symbol) where {TT, CST, HST, ET, NH, ST, SOLT, VT, IT, PT,
        CT <: State{TT, CST}, HT <: State{TT, HST}}
    hasfield(CST, s)
end
function hashistoryvariable(::SolutionStep{ET, NH, ST, SOLT, VT, IT, PT, CT, HT},
        s::Symbol) where {TT, CST, HST, ET, NH, ST, SOLT, VT, IT, PT,
        CT <: State{TT, CST}, HT <: State{TT, HST}}
    hasfield(HST, s)
end
function stateType(::SolutionStep{
        ET, NH, ST, SOLT, VT, IT, PT, CT, HT}) where {ET, NH, ST, SOLT, VT, IT, PT, CT, HT}
    CT
end

function Base.hasproperty(sol::SolutionStep, s::Symbol)
    hasfield(SolutionStep, s) || s === :t || s === :t̄ || hasstatevariable(sol, s) ||
        hashistoryvariable(sol, s)
end

function Base.getproperty(sol::SolutionStep, s::Symbol)
    if hasstatevariable(sol, s)
        return getfield(sol, :current)[Val(s)]
    elseif hashistoryvariable(sol, s)
        return getfield(sol, :previous)[Val(s)]
    elseif s === :t
        return getfield(sol, :current).time
    elseif s === :t̄
        return getfield(sol, :previous).time
    else
        return getfield(sol, s)
    end
end

function Base.setproperty!(sol::SolutionStep, s::Symbol, x)
    if hasstatevariable(sol, s)
        return copy!(getfield(sol, :current)[Val(s)], x)
    elseif hashistoryvariable(sol, s)
        return copy!(getfield(sol, :previous)[Val(s)], x)
    elseif s === :t
        return copy!(getfield(sol, :current).time, x)
    elseif s === :t̄
        return copy!(getfield(sol, :previous).time, x)
    else
        return setfield!(sol, s, x)
    end
end

"""
    keys(solstep::SolutionStep)

Return the keys of the state variables in the solution step.
"""
Base.keys(solstep::SolutionStep) = keys(current(solstep))

"""
    solutionkeys(solstep::SolutionStep)

Return the keys of the solution variables in the solution step.
"""
solutionkeys(solstep::SolutionStep) = solutionkeys(current(solstep))

"""
    nhistory(solstep::SolutionStep)

Return the number of previous time steps stored in the solution step.
"""
nhistory(::SolutionStep{ET, NT}) where {ET, NT} = NT

"""
    state(solstep::SolutionStep)

Return the state field of the solution step, which contains the state
vectors for all variables at the current and previous time steps.
"""
state(solstep::SolutionStep) = solstep.state

history(solstep::SolutionStep) = state(solstep)

"""
    solution(solstep::SolutionStep)

Return the solution field of the solution step, which contains the solution
vectors for all variables at the current and previous time steps.
"""
solution(solstep::SolutionStep) = solstep.solution

"""
    vectorfield(solstep::SolutionStep)

Return the vectorfield field of the solution step, which contains the
vectorfield evaluations for all variables at the current and previous time steps.
"""
vectorfield(solstep::SolutionStep) = solstep.vectorfield

"""
    internal(solstep::SolutionStep)

Return the internal field of the solution step, which contains integrator-specific
internal variables.
"""
internal(solstep::SolutionStep) = solstep.internal

"""
    parameters(solstep::SolutionStep)

Return the parameters field of the solution step, which contains the parameters
of the geometric equation.
"""
parameters(solstep::SolutionStep) = solstep.parameters

"""
    state(solstep::SolutionStep, i::Int)

Return a [`State`](@extref GeometricBase.State) with the state at time step `i`, where `i=0` is the current
time step, `i=1` is the previous time step, etc.
"""
state(solstep::SolutionStep, i::Int) = state(solstep)[i]

"""
    solution(solstep::SolutionStep, i::Int)

Return a `NamedTuple` with the solution at time step `i`, where `i=0` is the current
time step, `i=1` is the previous time step, etc.
"""
solution(solstep::SolutionStep, i::Int) = solution(solstep)[i]
# solution(solstep::SolutionStep, i::Int) = solution(state(solstep, i))

"""
    vectorfield(solstep::SolutionStep, i::Int)

Return a NamedTuple with the vectorfield at time step `i`, where `i=0` is the current
time step, `i=1` is the previous time step, etc.
"""
vectorfield(solstep::SolutionStep, i::Int) = vectorfield(solstep)[i]
# vectorfield(solstep::SolutionStep, i::Int) = vectorfield(state(solstep, i))

"""
    current(solstep::SolutionStep)

Return the [`State`](@extref GeometricBase.State) of the current time step (`state(solstep, 0)`).
"""
current(solstep::SolutionStep) = solstep.current

"""
    previous(solstep::SolutionStep)

Return the [`State`](@extref GeometricBase.State) of the previous time step (`state(solstep, 1)`).
"""
previous(solstep::SolutionStep) = state(solstep, 1)

eachsolution(sol::SolutionStep) = 1:nhistory(sol)
backwardhistory(sol::SolutionStep) = nhistory(sol):-1:1

"""
    reset!(solstep::SolutionStep, t)

Reset the solution step for the next time step by shifting the solution history
backward and setting the current time to `t`.

This function moves the current state to the previous time step position,
the previous state to the one before that, and so on, and assigns `t` to
`current(solstep).t`. This prepares the solution step for computing the
next time step.

# Arguments
- `solstep`: the solution step to reset
- `t`: the time of the next time step
"""
function GeometricBase.reset!(solstep::SolutionStep, t)
    for i in backwardhistory(solstep)
        copy!(state(solstep, i), state(solstep, i - 1))
    end

    # add!(solstep.t, Δt)
    current(solstep).t = t

    return solstep
end

"""
    copy!(solstep::SolutionStep, sol::NamedTuple)

Copy the values from a `NamedTuple` `sol` to the current time step of the solution step.

The keys of `sol` must be a subset of the keys of the solution step. Only the
current time step (index 0) of the solution step is modified.

# Arguments
- `solstep`: the solution step to copy into
- `sol`: the named tuple containing the solution values to copy
"""
function Base.copy!(solstep::SolutionStep, st::NamedTuple)
    copy!(current(solstep), st)
    return solstep
end

function Base.copy!(solstep::SolutionStep, t::Union{Real, TimeVariable}, st::NamedTuple)
    copy!(current(solstep), t, st)
    return solstep
end

function Base.copy!(solstep::SolutionStep, st::State)
    copy!(current(solstep), st)
    return solstep
end

"""
Copy the initial conditions of a `EquationProblem` to the current state of a solution step.
"""
function Base.copy!(solstep::SolutionStep, prob::EquationProblem)
    copy!(solstep, initialstate(prob))
end

# The following is a workaround for scalar solution entries that are
# stored as plain Julia numbers instead of AbstractScalarVariable.
# Typically, this concerns the time which should be a TimeVariable.
# _update!(x::OffsetVector{DT, <:AbstractArray{DT}}, y::OffsetVector{DT, <:AbstractArray{DT}}, i, j) where {DT} = x[i] = y[j]
# _update!(x::OffsetVector{<:AbstractScalarVariable}, Δx) = x += Δx

_update!(x::AbstractStateVariable, Δx) = add!(x, Δx)
_update!(x::AlgebraicVariable, y) = copy!(x, y)

"""
    update!(solstep::SolutionStep, Δ::NamedTuple)

Update the current solution in the solution step by adding increments.

This function applies increments to the current solution variables (at index 0)
in the solution step. The increments are added using the appropriate `add!`
method for each variable type, which handles different variable types correctly
(e.g., compensated summation for StateWithError variables).

# Arguments
- `solstep::SolutionStep`: The solution step to update
- `Δ::NamedTuple`: Named tuple containing increments for each variable to update.
  Keys must be a subset of the solution step's variable keys.

# Returns
- `solstep`: The updated solution step (for method chaining)

# Throws
- `ArgumentError`: If any key in `Δ` is not present in the solution step

# Examples
```julia
# Create a solution step
solstep = SolutionStep{MyEquation}(initial_conditions, parameters)

# Update with increments
update!(solstep, (q = [0.1, 0.2], p = [0.05, 0.1]))
```
"""
function update!(solstep::SolutionStep, Δ::NamedTuple)
    for k in keys(Δ)
        k ∈ keys(solstep) ||
            throw(ArgumentError("Key $(k) is not present in the solution step"))
    end

    sol = current(solstep)

    for k in keys(Δ)
        _update!(sol[Val(k)], Δ[k])
    end

    return solstep
end

"""
    enforce_periodicity!(solstep::SolutionStep)

Enforce periodic boundary conditions on a state variable.

This function checks each component of the state variable for periodic
boundary conditions and adjusts values that fall outside the specified
range by adding or subtracting the range size. The adjustment is applied
to both the current solution and all historical values to maintain
consistency for initial guesses in iterative solvers.

# Arguments
- `solstep::SolutionStep`: The solution step to enforce periodicity on

# Details
This function iterates through all variables in the solution step and
treats each one in a call of its own, so that the variable's type is
concrete and the step allocates nothing. Variables that support
periodicity will have their boundary conditions enforced, while others
will be unaffected.

For each component `i` of the state variable:
- If `isperiodic(current(solstep)[s], i)` is true, check if `current(solstep)[s][i]` is within `range(current(solstep)[s], i)`
- If below the range, add the range size until within bounds
- If above the range, subtract the range size until within bounds
- Apply the same adjustment to all historical values `state(solstep, j)[s][i]` for consistency
"""
@noinline function enforce_periodicity!(solstep::SolutionStep)
    # the keys are a tuple of `Val`s of variables of different types; one call per key
    # makes the type of each variable concrete inside `_enforce_periodicity!`
    foreach(s -> _enforce_periodicity!(solstep, s), solutionkeys(solstep))
    return nothing
end

function _enforce_periodicity!(solstep::SolutionStep, s)
    v = state(solstep, 0)[s]
    # loop through all components of state variable v
    for i in eachindex(v)
        # check if component i is periodic and if so outside of its range
        if isperiodic(v, i)# && !verifyrange(s[0], i)
            # compute range size Δs
            Δs = (range(v, i)[end] - range(v, i)[begin])
            # add Δs as long as value is below range
            while v[i] < range(v, i)[begin]
                v[i] += Δs
                # add Δs for all entries of history to allow for consistent initial guesses
                for j in eachsolution(solstep)
                    state(solstep, j)[s][i] += Δs
                end
            end
            # subtract Δs as long as value is above range
            while v[i] > range(v, i)[end]
                v[i] -= Δs
                # subtract Δs for all entries of history to allow for consistent initial guesses
                for j in eachsolution(solstep)
                    state(solstep, j)[s][i] -= Δs
                end
            end
        end
    end
    return nothing
end

# Fills the history of `solstep` by `extrap`. With `compute_vf = false`, its vector fields are zero.
function initialize!(solstep::SolutionStep, problem::GeometricProblem,
        extrap::Extrapolation = default_extrapolation(); compute_vf::Bool = true)
    for i in eachsolution(solstep)
        state(solstep, i).time .= state(solstep, i - 1).t .- timestep(problem)
        extrapolate!(state(solstep, i), state(solstep, i - 1), problem, extrap)
        _update_vectorfields!(state(solstep, i), problem, compute_vf)
    end
    return solstep
end

# The history of a `DELEProblem` is its second initial condition, whose vector fields are not
# evaluated for either value of `compute_vf`.
function initialize!(solstep::SolutionStep, problem::DELEProblem,
        extrap::Extrapolation = default_extrapolation(); compute_vf::Bool = true)
    state(solstep, 1).time .= state(solstep, 0).t .- timestep(problem)
    state(solstep, 1).q .= initial_conditions(problem).q̄

    return solstep
end
