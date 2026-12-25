using Documenter
using DocumenterInterLinks
using GeometricIntegratorsBase

DocMeta.setdocmeta!(GeometricIntegratorsBase, :DocTestSetup,
    :(using GeometricIntegratorsBase); recursive = true)

cp(normpath(@__FILE__, "../../CHANGELOG.md"), normpath(@__FILE__, "../src/releasenotes.md"); force = true)

links = InterLinks(
    "GeometricBase" => "https://JuliaGNI.github.io/GeometricBase.jl/stable/",
    "GeometricEquations" => "https://JuliaGNI.github.io/GeometricEquations.jl/stable/",
    "GeometricSolutions" => "https://JuliaGNI.github.io/GeometricSolutions.jl/stable/"
)

makedocs(;
    sitename = "GeometricIntegratorsBase.jl",
    plugins = [links,],
    warnonly = [:missing_docs],
    authors = "Michael Kraus <michael.kraus@ipp.mpg.de> and contributors",
    format = Documenter.HTML(;
        canonical = "https://JuliaGNI.github.io/GeometricIntegratorsBase.jl",
        edit_link = "main",
        assets = String[]
    ),
    pages = [
        "Home" => "index.md",
        "Extrapolation Methods" => "extrapolation.md",
        "Integrators" => "integrators.md",
        "Output during a Run" => "callbacks.md",
        "Solvers" => "solvers.md",
        "Writing an Integrator" => "authors.md",
        "Dependencies" => [
            "Equations" => "deps/equations.md",
            "Problems" => "deps/problems.md",
            "Solutions" => "deps/solutions.md"
        ],
        "Release Notes" => "releasenotes.md"
    ],
    modules = [
        GeometricIntegratorsBase
    ]
)

deploydocs(;
    repo = "github.com/JuliaGNI/GeometricIntegratorsBase.jl",
    devbranch = "main"
)
