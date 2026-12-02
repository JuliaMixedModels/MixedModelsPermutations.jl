# Optional Kenward–Roger comparator, ported from LMMPerm `run_kr`.
#
# Needs RCall in the active environment stack and R with lme4 and lmerTest.
# Load with `include` after `using .PermSim`; `sim/run.jl --kr` does this.
#
# LMMPerm converted the Julia fit with JellyMe4 and used afex::lmer_alt for
# the zerocorr model. Here R refits with lmerTest::lmer instead, using the
# numeric dummy `cB` in the random effects so that `||` removes the correlation.

using RCall
using Distributions: TDist, cdf, ccdf

# R is single-threaded and RCall is not thread-safe
const R_LOCK = ReentrantLock()

# lme4 coefficient names → MixedModels coefficient names
const R_COEFNAMES = Dict("conditionB" => PermSim.CONDITION,
                         "cB" => PermSim.CONDITION,
                         "cB:cont" => "condition: B & cont")

function kenwardroger(c, dat)
    cols = [:subj, :item, :condition, :cB, :dv]
    hasproperty(dat, :cont) && push!(cols, :cont)
    rdat = dat[:, cols]
    f = PermSim.FORMULAS[c.formula].lme4
    tval, df, rnames = lock(R_LOCK) do
        R"""
        m <- lmerTest::lmer(as.formula($f), data = $rdat, REML = TRUE)
        s <- coef(summary(m, ddf = "Kenward-Roger"))
        """
        # explicit vector types: with a single coefficient, R returns scalars
        return (rcopy(Vector{Float64}, R"s[, 't value']"),
                rcopy(Vector{Float64}, R"s[, 'df']"),
                rcopy(Vector{String}, R"rownames(s)"))
    end
    rows = NamedTuple[]
    for (name, t, ν) in zip(rnames, tval, df)
        name = get(R_COEFNAMES, name, name)
        d = TDist(ν)
        push!(rows, PermSim.result_row(name, :kenwardroger, :twosided, 2 * ccdf(d, abs(t))))
        push!(rows, PermSim.result_row(name, :kenwardroger, :lesser, cdf(d, t)))
        push!(rows, PermSim.result_row(name, :kenwardroger, :greater, ccdf(d, t)))
    end
    return rows
end

PermSim.KENWARDROGER[] = kenwardroger
