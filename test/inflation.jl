using LinearAlgebra
using MixedModels
using MixedModelsPermutations
using MixedModelsPermutations: inflation_factor
using StableRNGs
using Statistics
using StatsBase
using Test

sleepstudy = MixedModels.dataset(:sleepstudy)

@testset "inflated BLUPs match estimated covariance" begin
    fms = [@formula(reaction ~ 1 + days + (1 + days | subj)),
           @formula(reaction ~ 1 + (1 | days) + (1 | subj))]
    for f in fms
        m = fit(MixedModel, f, sleepstudy; progress=false)
        scalings = inflation_factor(m)
        @test length(scalings) == length(m.reterms) + 1

        for (A, re, λ) in zip(scalings, ranef(m), m.λ)
            cov_mle = λ * λ' * m.σ^2
            cov_inflated = StatsBase.cov((A * re)'; corrected=false)
            @test cov_inflated ≈ cov_mle rtol = 1e-6
        end

        resids = residuals(m)
        @test std(last(scalings) .* resids; corrected=false) ≈ m.σ
    end
end

@testset "zerocorr" begin
    # https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/issues/37
    m = fit(MixedModel, @formula(reaction ~ 1 + days + zerocorr(1 + days | subj)),
            sleepstudy; progress=false)
    @test only(m.λ) isa Diagonal

    scalings = inflation_factor(m)
    A, re, λ = first(scalings), only(ranef(m)), only(m.λ)
    @test StatsBase.cov((A * re)'; corrected=false) ≈ λ * λ' * m.σ^2 rtol = 1e-6

    rng = StableRNG(42)
    @test nonparametricbootstrap(rng, 10, m; progress=false) isa MixedModelBootstrap
    @test permutation(rng, 10, m; progress=false) isa MixedModelPermutation
end
