using MixedModelsPermutations
using Test

@testset "nonparametricbootstrap" begin
    include("nonparametricbootstrap.jl")
end

@testset "permutation" begin
    include("permutation.jl")
end

@testset "ols" begin
    include("ols.jl")
end

@testset "inflation" begin
    include("inflation.jl")
end

@testset "Aqua" begin
    include("aqua.jl")
end

# slow statistical checks; opt in with `Pkg.test(test_args=["slow"])` or MMP_SLOW_TESTS=true
if "slow" in ARGS || get(ENV, "MMP_SLOW_TESTS", "false") == "true"
    @testset "type-I error (slow)" begin
        include("typeI.jl")
    end
end
