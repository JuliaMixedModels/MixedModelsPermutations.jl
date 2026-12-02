"""
    PermSim

Type-I error and power simulations for MixedModelsPermutations.jl.

Ported from the LMMPerm simulation study by Benedikt Ehinger
(<https://github.com/behinger/LMMPerm>).
See `sim/README.md` for usage.
"""
module PermSim

using Arrow
using DataFrames
using Distributions
using LinearAlgebra
using Logging
using MixedModels
using MixedModelsPermutations
using MixedModelsSim
using Random
using StableRNGs

using MixedModelsPermutations: inflation_factor
using MixedModelsSim: createθ

export task_grid, run_cell, run_task, flatten_cell, summarise_task

include("grid.jl")
include("data.jl")
include("methods.jl")
include("runner.jl")
include("summarise.jl")

end # module
