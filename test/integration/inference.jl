using Test

# Inference of `integrate` for an abstract problem type looks up the default constructor of
# `GeometricIntegrator` with abstract argument types. When a second constructor method matches
# that call, as the methods of a package that converts a method for partitioned problems do,
# the lookup checks the two for ambiguity by type intersection. With the parameter bound
# `CT <: CacheDict{PT, MT}`, that intersection does not finish on Julia 1.14. The query runs in
# a child process, so that a stall fails this test instead of hanging the suite; it takes well
# under a second where it finishes.
const QUERY = raw"""
using GeometricBase: AbstractProblem
using GeometricEquations: AbstractProblemPODE, EquationProblem
using GeometricIntegratorsBase
using GeometricIntegratorsBase: ODEMethod
import GeometricIntegratorsBase: GeometricIntegrator, initmethod

struct TestTableau{T, N, R}
    a::T
end
struct TestMethod{TT <: TestTableau} <: ODEMethod
    tableau::TT
end
struct TestSeed <: ODEMethod end

# The method that `integrate` builds is typed by the time type of the problem.
initmethod(::TestSeed, ::EquationProblem{ST, DT, TT}) where {ST, DT, TT} = TestMethod(
    TestTableau{TT, Any, Float64}(one(TT)))

# A second constructor method that the default constructor's call matches.
GeometricIntegrator(::AbstractProblemPODE{DT, TT}, ::TestMethod, args...;
    kwargs...) where {DT, TT} = nothing

Base.infer_return_type(integrate, Tuple{AbstractProblem, TestSeed})
"""

const TIME_LIMIT = 120

cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(Base.active_project()) -e $QUERY`
proc = run(cmd; wait = false)
deadline = time() + TIME_LIMIT
while process_running(proc) && time() < deadline
    sleep(0.2)
end
finished = !process_running(proc)
finished || kill(proc)
wait(proc)

@test finished
@test success(proc)
