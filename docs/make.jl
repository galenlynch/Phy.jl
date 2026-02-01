using Phy
using Documenter

DocMeta.setdocmeta!(Phy, :DocTestSetup, :(using Phy); recursive=true)

makedocs(;
    modules=[Phy],
    authors="Galen Lynch <galen@galenlynch.com>",
    sitename="Phy.jl",
    format=Documenter.HTML(;
        canonical="https://galenlynch.github.io/Phy.jl",
        edit_link="main",
        assets=String[],
    ),
    pages=[
        "Home" => "index.md",
    ],
)

deploydocs(;
    repo="github.com/galenlynch/Phy.jl",
    devbranch="main",
)
