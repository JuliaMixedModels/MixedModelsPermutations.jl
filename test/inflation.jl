using LinearAlgebra
using MixedModels
using MixedModelsDatasets
using MixedModelsPermutations
using MixedModelsPermutations: inflation_factor
using StableRNGs
using Statistics
using StatsBase
using Test

sleepstudy = MixedModelsDatasets.dataset(:sleepstudy)

@testset "inflated BLUPs match estimated covariance" begin
    fms = [@formula(reaction ~ 1 + days + (1 + days | subj)),
           @formula(reaction ~ 1 + (1 | days) + (1 | subj))]
    for f in fms
        m = fit(MixedModel, f, sleepstudy; progress=false)
        scalings = @test_logs inflation_factor(m) # no rank warning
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

@testset "singular fits" begin
    # https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/issues/19
    rng = StableRNG(42)

    # zero variance: nothing to inflate, so no rank warning
    dyestuff2 = MixedModelsDatasets.dataset(:dyestuff2)
    m = fit(MixedModel, @formula(yield ~ 1 + (1 | batch)), dyestuff2; progress=false)
    @test issingular(m)
    scalings = @test_logs inflation_factor(m)
    @test all(x -> all(isfinite, x), scalings)
    @test nonparametricbootstrap(rng, 5, m; progress=false) isa MixedModelBootstrap
    @test permutation(rng, 5, m; progress=false) isa MixedModelPermutation

    # BLUP covariance has lower rank than the estimated covariance
    kb07 = MixedModelsDatasets.dataset(:kb07)
    m = fit(MixedModel,
            @formula(rt_trunc ~ 1 + spkr * prec * load +
                                (1 + spkr * prec * load | subj) + (1 | item)),
            kb07; progress=false)
    @test issingular(m)
    scalings = @test_logs (:warn, r"rank") inflation_factor(m)
    @test all(x -> all(isfinite, x), scalings)
    bs = @test_logs (:warn, r"rank") match_mode = :any nonparametricbootstrap(rng, 2, m;
                                                                              progress=false)
    @test bs isa MixedModelBootstrap
end
