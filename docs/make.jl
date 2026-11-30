using Documenter
using MixedModelsPermutations

makedocs(; sitename="MixedModelsPermutations",
         doctest=true,
         pages=["index.md", "api.md"])

deploydocs(; repo="github.com/JuliaMixedModels/MixedModelsPermutations.jl.git",
           push_preview=true,
           devbranch="main")
