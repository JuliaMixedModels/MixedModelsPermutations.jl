using DataFrames
using LinearAlgebra
using MixedModels
using MixedModelsDatasets
using MixedModelsPermutations
using MixedModelsPermutations: resample!
using StableRNGs
using Test

isdefined(@__MODULE__, :io) || const io = IOBuffer()

@testset "LMM" begin
    sleepstudy = MixedModelsDatasets.dataset(:sleepstudy)
    m1 = fit(MixedModel, @formula(reaction ~ 1 + days + (1 + days | subj)), sleepstudy;
             progress=false)
    rm1 = resample!(StableRNG(42), deepcopy(m1))
    # test marking as not fit
    @test_logs (:warn,) show(io, rm1)

    non = nonparametricbootstrap(StableRNG(42), 1000, m1; progress=false)
    @test non isa MixedModelBootstrap

    nondf = DataFrame(shortestcovint(non))

    # when scale inflation is correct, par and non should line up very closely.
    par = parametricbootstrap(StableRNG(42), 1000, m1; progress=false)
    pardf = DataFrame(shortestcovint(par))

    let rho = filter(:type => ==("ρ"), nondf)
        violations = count(zip(rho.lower, rho.upper)) do (a, b)
            return !(-1 <= a <= b <= +1)
        end

        @test violations == 0
    end

    let beta = filter(:type => ==("β"), nondf)
        violations = count(zip(fixef(m1), beta.lower, beta.upper)) do (b, lower, upper)
            return !(lower <= b <= upper)
        end
        @test violations == 0
    end

    let sigma = filter(:type => ==("σ"), nondf)
        sigs = [MixedModels.σs(m1).subj...; m1.σ]

        violations = count(zip(sigs, sigma.lower, sigma.upper)) do (b, lower, upper)
            return !(0 <= lower <= b <= upper)
        end
        @test violations == 0
    end
end

@testset "scalings are aligned with RE terms" begin
    # https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/issues/56
    sleepstudy = MixedModelsDatasets.dataset(:sleepstudy)
    m1 = fit(MixedModel, @formula(reaction ~ 1 + days + (1 + days | subj)), sleepstudy;
             progress=false)
    m2 = fit(MixedModel, @formula(reaction ~ 1 + (1 | days) + (1 | subj)), sleepstudy;
             progress=false)

    for m in (m1, m2)
        nre = length(m.reterms)
        zeroβ = zeros(length(coef(m)))
        zeroresids = zeros(nobs(m))
        # zero inflation of the random effects, unit inflation of the residuals
        # => with zero residuals and zero β, the response must be identically zero
        scalings = [[zeros(length(t.cnames), length(t.cnames)) for t in m.reterms]; 1.0]
        rm = resample!(StableRNG(42), deepcopy(m); β=zeroβ, resids=zeroresids, scalings)
        @test all(iszero, response(rm))

        # identity inflation of the random effects, zero inflation of the residuals
        # => the response is Z times resampled BLUPs, which must be nonzero
        scalings = [[Matrix(1.0I, length(t.cnames), length(t.cnames)) for t in m.reterms];
                    0.0]
        rm = resample!(StableRNG(42), deepcopy(m); β=zeroβ, resids=zeroresids, scalings)
        @test !all(iszero, response(rm))
    end

    non = nonparametricbootstrap(StableRNG(42), 10, m2; progress=false)
    @test non isa MixedModelBootstrap
    @test length(non.fits) == 10
end

@testset "GLMM" begin
    cbpp = MixedModelsDatasets.dataset(:cbpp)
    gm1 = fit(MixedModel, @formula((incid / hsz) ~ 1 + period + (1 | herd)),
              cbpp, Binomial(); wts=cbpp.hsz, fast=true, progress=false)

    @test_throws MethodError nonparametricbootstrap(1, gm1)
    @test_throws MethodError resample!(gm1)
end
