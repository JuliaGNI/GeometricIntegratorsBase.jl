```@meta
CurrentModule = GeometricIntegratorsBase
```

# Output during a Run

A callback reports on a run while it computes. `integrate` and [`integrate!`](@ref) take it as the
keyword `callback` and call it as `callback(run, n, status)` once for each step `n` that the run
copies into the solution, after the copy. `run` is the [`IntegratorRun`](@ref), with `run.n == n`,
and `status` is the `GeometricSolvers.SolverStatus` of the step, or `nothing` for a step that
reports none. A method without a solver can give either one, so a callback must be ready for both.
The return value of the callback is ignored.

## A progress bar

The function `progressbar` returns a callback that draws a bar on `io`. `n₂` is the last step of
the run. Each step writes one frame: the carriage return `\r` moves the cursor back to the start of
the line, so that on a terminal each frame overwrites the one before. Step `n₂` also writes a
newline.

```@example progress
function progressbar(io, n₂; width = 40)
    return function (run, n, status)
        bar = rpad("="^div(width * n, n₂), width)
        percent = lpad(div(100 * n, n₂), 3)
        print(io, "\r[", bar, "] ", percent, " %")
        n == n₂ && println(io)
        flush(io)
    end
end
nothing # hide
```

This run takes 10 steps and writes the bar to an `IOBuffer`, so that this page can show its last
frame:

```@example progress
using GeometricIntegratorsBase
using GeometricEquations

v(v, t, q, params) = (v[1] = -q[1]; nothing)
problem = ODEProblem(v, (0.0, 1.0), 0.1, [1.0])

io = IOBuffer()
integrate(problem, ImplicitMidpoint(); callback = progressbar(io, 10))
print(last(split(String(take!(io)), '\r')))
```

In a terminal, pass `stdout`:

```julia
integrate(problem, ImplicitMidpoint(); callback = progressbar(stdout, 10))
```

The run starts at step 1, so `n₂` is also the number of its steps. The bar stays unfinished when a
failed step ends the run, because that step calls no callback, or when a `NaN` in the solution ends
the run before step `n₂`. An ensemble takes no callback: `integrate(ensemble, method)` refuses one
with an `ArgumentError`.
