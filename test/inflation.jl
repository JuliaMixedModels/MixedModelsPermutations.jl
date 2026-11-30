using LinearAlgebra
using MixedModels
using MixedModelsPermutations
using MixedModelsPermutations: inflation_factor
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
