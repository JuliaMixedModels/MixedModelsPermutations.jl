module MixedModelsPermutations

using BlockDiagonals
using LinearAlgebra
using MixedModels # we add several methods
using Random
using SparseArrays
using StaticArrays
using Statistics
using StatsBase
using StatsModels
using Tables

using MixedModels: MixedModelBootstrap
using MixedModels: fixef!, stderror!
using MixedModels: getθ!, setθ!, updateL!
using MixedModels: replicate

export MixedModelPermutation,
       model_residuals,
       nonparametricbootstrap,
       olsranef,
       permutation,
       permutationtest,
       residuals_from_blups

include("mixedmodelpermutation.jl")
include("inflation.jl")
include("nonparametricbootstrap.jl")
include("permutation.jl")
include("ols.jl")

end
