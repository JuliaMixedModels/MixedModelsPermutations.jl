# Slow, opt-in check of the type-I error rate of the permutation test (#2).
# Run with `Pkg.test("MixedModelsPermutations"; test_args=["slow"])` or with the
# environment variable `MMP_SLOW_TESTS=true`.
#
# The data are simulated under H₀ (no condition effect) from a random-intercept
# model and analysed with the same model. With a fixed seed, the test is
# deterministic; the bounds are a 99.9% binomial interval around α, so a correct
# test passes for almost every seed and a miscalibrated one fails.

using DataFrames
using Logging
using MixedModels
using MixedModelsPermutations
using MixedModelsSim
using StableRNGs
using Test

const TYPEI_ALPHA = 0.05
const TYPEI_NREP = 500
const TYPEI_NPERM = 200

"""
    binomial_interval(n, p, level)

Central `level` interval of the number of successes for `Binomial(n, p)`, computed exactly.
"""
function binomial_interval(n, p, level)
    pmf = [binomial(big(n), k) * big(p)^k * big(1 - p)^(n - k) for k in 0:n]
    cdf = cumsum(pmf)
    tail = (1 - level) / 2
    lower = findfirst(>(tail), cdf) - 1
    upper = findfirst(>=(1 - tail), cdf) - 1
    return lower, upper
end

function simulate_typeI_data(rng)
    dat = DataFrame(simdat_crossed(rng, 20, 10;
                                   both_win=Dict(:condition => ["A", "B"])))
    form = @formula(dv ~ 1 + condition + (1 | subj))
    m = LinearMixedModel(form, dat)
    # subject SD equal to the residual SD, no fixed effects
    simulate!(rng, m; β=[0.0, 0.0], σ=1.0, θ=[1.0])
    dat.dv = response(m)
    return dat
end

function typeI_pvalues(residual_permutation)
    pvals = Float64[]
    for rep in 1:TYPEI_NREP
        rng = StableRNG(rep)
        dat = simulate_typeI_data(rng)
        m = fit(MixedModel, @formula(dv ~ 1 + condition + (1 | subj)), dat;
                progress=false)
        H0 = coef(m)
        H0[2] = 0.0
        perm = permutation(rng, TYPEI_NPERM, m; β=H0, residual_permutation,
                           progress=false)
        push!(pvals, permutationtest(perm, m; β=H0)[Symbol("condition: B")])
    end
    return pvals
end

@testset "type-I error, $scheme" for scheme in (:signflip, :shuffle)
    lower, upper = binomial_interval(TYPEI_NREP, TYPEI_ALPHA, 0.999)
    # the refits' NLopt roundoff warnings are expected and would flood the log
    pvals = with_logger(() -> typeI_pvalues(scheme), ConsoleLogger(stderr, Logging.Error))
    nreject = count(<(TYPEI_ALPHA), pvals)
    @info "type-I error, $scheme: $nreject / $TYPEI_NREP rejections" (lower, upper)
    @test lower <= nreject <= upper
    # p-values are roughly uniform, not only calibrated at α
    lower50, upper50 = binomial_interval(TYPEI_NREP, 0.5, 0.999)
    @test lower50 <= count(<(0.5), pvals) <= upper50
end
