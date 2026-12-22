using ExplicitImports
using GeometricIntegratorsBase

const NON_PUBLIC_IMPORTS = (
    :AbstractStateVariable,  # GeometricBase
    :isenergypreserving,     # GeometricBase
    :isexplicit,             # GeometricBase
    :isimplicit,             # GeometricBase
    :isstifflyaccurate,      # GeometricBase
    :issymmetric,            # GeometricBase
    :issymplectic,           # GeometricBase
    :solutionkeys           # GeometricBase
)

const NON_PUBLIC_QUALIFIED = (
    :Default,                   # GeometricSolutions.ReturnCode
    :InternalLineSearchFailed,  # GeometricSolutions.ReturnCode
    :InternalLinearSolveFailed, # GeometricSolutions.ReturnCode
    :MaxIters,                  # GeometricSolutions.ReturnCode
    :Stalled,                   # GeometricSolutions.ReturnCode
    :Success,                   # GeometricSolutions.ReturnCode
    :T,                         # GeometricSolutions.ReturnCode
    :Unstable                  # GeometricSolutions.ReturnCode
)

test_explicit_imports(
    GeometricIntegratorsBase;
    # Package uses unqualified `using` for GeometricBase, GeometricEquations,
    # GeometricSolutions, LinearAlgebra and OffsetArrays.
    no_implicit_imports = false,
    all_explicit_imports_are_public = (; ignore = NON_PUBLIC_IMPORTS),
    all_qualified_accesses_are_public = (; ignore = NON_PUBLIC_QUALIFIED)
)
