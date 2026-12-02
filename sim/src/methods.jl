# Inference methods, ported from LMMPerm `run_permutationtest`, `run_waldsT`,
# `run_pBoot`, `run_LRT` and `run_kr`.
#
# Each method returns one row per coefficient, statistic and side, with a
# p-value (`missing` if the method only gives a decision) and the rejection
# decision at α = 0.05.

const ALPHA = 0.05
const SIDES = (:twosided, :lesser, :greater)

function result_row(coefname, statistic, side, pval)
    return (; coefname=String(coefname), statistic=String(statistic),
            side=String(side), pval,
            reject=pval < ALPHA)
end

function decision_row(coefname, statistic, side, reject::Bool)
    return (; coefname=String(coefname), statistic=String(statistic),
            side=String(side), pval=missing, reject)
end

"""
    no_inflation(m, blups, resids)

Inflation method without random-effect scaling (LMMPerm's `"noScaling"`): the identity for every random-effect term and the usual residual scaling.
"""
function no_inflation(m::LinearMixedModel, blups, resids)
    return [fill(I, length(m.reterms)); sdest(m) / std(resids; corrected=false)]
end

"""
    run_permutation(rng, c, m, dat)

Permutation test under H₀: the coefficients `FORMULAS[c.formula].tested` are zero, and the others are fixed at their estimates.
For the LMMPerm designs this tests β_condition = 0; for the #2 designs it tests all slopes jointly (or the intercept for `g1`).
Reports two-sided and one-sided p-values for both the `β` and the `z` statistic.
"""
function run_permutation(rng::AbstractRNG, c, m, dat)
    H0 = coef(m)
    for name in FORMULAS[c.formula].tested
        H0[findfirst(==(name), coefnames(m))] = 0
    end
    blup_method = c.blup == :ranef ? ranef : olsranef
    inflation_method = c.inflation == :cgr ? inflation_factor : no_inflation
    perm = permutation(rng, c.nperm, m;
                       progress=false,
                       β=H0,
                       residual_permutation=c.residuals,
                       blup_method,
                       inflation_method)
    rows = NamedTuple[]
    for statistic in (:β, :z), side in SIDES
        pvals = permutationtest(perm, m; type=side, β=H0, statistic)
        for (k, p) in pairs(pvals)
            push!(rows, result_row(k, statistic, side, p))
        end
    end
    return rows
end

"""
    run_wald(rng, c, m, dat)

Wald z-test from the model's coefficient table, with one-sided p-values from the normal distribution.
"""
function run_wald(rng::AbstractRNG, c, m, dat)
    ct = coeftable(m)
    rows = NamedTuple[]
    for (name, z) in zip(ct.rownms, ct.cols[ct.teststatcol])
        push!(rows, result_row(name, :wald, :twosided, 2 * ccdf(Normal(), abs(z))))
        push!(rows, result_row(name, :wald, :lesser, cdf(Normal(), z)))
        push!(rows, result_row(name, :wald, :greater, ccdf(Normal(), z)))
    end
    return rows
end

"""
    run_pboot(rng, c, m, dat)

Parametric bootstrap with `c.nperm` replicates.
Rejects two-sided when the shortest 95% interval excludes zero, and one-sided when the shortest 90% interval lies entirely below (`:lesser`) or above (`:greater`) zero.
"""
function run_pboot(rng::AbstractRNG, c, m, dat)
    boot = parametricbootstrap(rng, c.nperm, m; progress=false)
    ci95 = filter(r -> r.type == "β", shortestcovint(boot, 0.95))
    ci90 = filter(r -> r.type == "β", shortestcovint(boot, 0.90))
    rows = NamedTuple[]
    for (r95, r90) in zip(ci95, ci90)
        push!(rows,
              decision_row(r95.names, :pboot, :twosided,
                           r95.lower > 0 || r95.upper < 0))
        push!(rows, decision_row(r90.names, :pboot, :lesser, r90.upper < 0))
        push!(rows, decision_row(r90.names, :pboot, :greater, r90.lower > 0))
    end
    return rows
end

"""
    run_lrt(rng, c, m, dat)

Likelihood-ratio test of the `condition` effect against `FORMULAS[c.formula].reduced`, both fit with ML.
"""
function run_lrt(rng::AbstractRNG, c, m, dat)
    isnothing(FORMULAS[c.formula].reduced) &&
        error("no reduced model for formula $(c.formula)")
    full = c.reml ? fit_analysis(c, dat; REML=false) : m
    reduced = fit_analysis(c, dat; formula=FORMULAS[c.formula].reduced, REML=false)
    lrt = MixedModels.likelihoodratiotest(reduced, full)
    return [result_row(CONDITION, :lrt, :twosided, last(lrt.pvalues))]
end

"""
    KENWARDROGER

Holds the Kenward–Roger implementation once `sim/src/kenwardroger.jl` has been loaded (it needs RCall and R with lme4 and lmerTest).
"""
const KENWARDROGER = Ref{Union{Nothing,Function}}(nothing)

function run_kenwardroger(rng::AbstractRNG, c, m, dat)
    kr = KENWARDROGER[]
    isnothing(kr) &&
        error("Kenward–Roger needs RCall; run with --kr (see sim/README.md)")
    return kr(c, dat)
end

const METHOD_FUNCTIONS = Dict(:permutation => run_permutation,
                              :wald => run_wald,
                              :pboot => run_pboot,
                              :lrt => run_lrt,
                              :kenwardroger => run_kenwardroger)
