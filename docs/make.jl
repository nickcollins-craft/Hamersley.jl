#=
YYYY
Build script for the Hamersley documentation.

Documenter renders the pages in `docs/src` (and the docstrings they reference), runs the
doctests with `using Hamersley` in scope, and deploys the result to GitHub Pages.
=#


using Hamersley
using Documenter

# Every doctest needs the package loaded, so we set that up once for the whole module.
DocMeta.setdocmeta!(Hamersley, :DocTestSetup, :(using Hamersley); recursive = true)

# We build the HTML site from the pages listed here, in this order. The reference is split
# into one page per source directory (rather than a single `@autodocs` block) because a
# single page of every docstring exceeds Documenter's HTML size threshold. The check for
# missing docstrings covers the submodules of `Hamersley` (such as `Meshing`) too, so their
# docstrings must also appear on some page, and a new source file must be added to the
# `Pages` list of its directory's page.
makedocs(;
    modules = [Hamersley],
    authors = "Nicholas Anton Collins-Craft",
    sitename = "Hamersley.jl",
    format = Documenter.HTML(;
        canonical = "https://nickcollins-craft.github.io/Hamersley.jl",
        edit_link = "main",
        assets = String[],
    ),
    pages = [
        "Home" => "index.md",
        "Reference" => [
            "Core vocabulary" => "reference/core.md",
            "Time steps and integrators" => "reference/time.md",
            "Constitutive laws" => "reference/constitutive.md",
            "Expressions" => "reference/expressions.md",
            "Formulation" => "reference/formulation.md",
            "Discretisation" => "reference/discretisation.md",
            "Internal state" => "reference/state.md",
            "Compilation" => "reference/compile.md",
            "Assembly" => "reference/assembly.md",
            "Solvers" => "reference/solvers.md",
            "Output" => "reference/io.md",
            "Meshing" => "reference/meshing.md",
        ],
        "Index" => "docstring_index.md",
    ],
)

# We deploy only from the main branch.
deploydocs(;
    repo = "github.com/nickcollins-craft/Hamersley.jl",
    devbranch = "main",
)
