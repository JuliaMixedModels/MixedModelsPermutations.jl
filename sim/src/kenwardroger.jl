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

function kenwardroger(c, dat)
    rdat = dat[:, [:subj, :item, :condition, :cB, :dv]]
    f = PermSim.FORMULAS[c.formula].lme4
    tval, df, rnames = lock(R_LOCK) do
        R"""
        m <- lmerTest::lmer(as.formula($f), data = $rdat, REML = TRUE)
        s <- coef(summary(m, ddf = "Kenward-Roger"))
        """
        return (rcopy(R"s[, 't value']"),
                rcopy(R"s[, 'df']"), rcopy(R"rownames(s)"))
    end
    rows = NamedTuple[]
    for (name, t, ν) in zip(rnames, tval, df)
        name = name == "conditionB" ? PermSim.CONDITION : name
        d = TDist(ν)
        push!(rows, PermSim.result_row(name, :kenwardroger, :twosided, 2 * ccdf(d, abs(t))))
        push!(rows, PermSim.result_row(name, :kenwardroger, :lesser, cdf(d, t)))
        push!(rows, PermSim.result_row(name, :kenwardroger, :greater, ccdf(d, t)))
    end
    return rows
end

PermSim.KENWARDROGER[] = kenwardroger
