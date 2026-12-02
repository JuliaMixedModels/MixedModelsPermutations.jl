# Data generation, ported from LMMPerm `sim_model_getData` and `setup_simMod`.

const SUBJ_BTWN = Dict(:age => ["O", "Y"])
const ITEM_BTWN = Dict(:stimType => ["I", "II"])
const BOTH_WIN = Dict(:condition => ["A", "B"])
const CONTRASTS = Dict(:age => DummyCoding(),
                       :stimType => DummyCoding(),
                       :condition => DummyCoding())

# residual σ used when the residuals come from a non-normal distribution;
# the normal residuals of `simulate!` are then negligible
const NONNORMAL_σ = 1e-4

"""
    simulate_design(rng, c)

Return a `DataFrame` with the crossed subject × item × condition design of cell `c`, after removing observations according to `c.imbalance`:

- `:none`: balanced design.
- `:subject`: subject `s` of `n` keeps a random `⌊s/n⌋` fraction of its observations, so the last subject keeps all of them.
- `:trial`: a random 20% of the `condition == "B"` observations are removed.

For the `:catcont` designs (#2), a standard-normal continuous predictor `cont` is added, drawn independently for every observation.
The `dv` column contains standard-normal noise from `simdat_crossed` and is replaced by [`simulate_response`](@ref).
"""
function simulate_design(rng::AbstractRNG, c)
    dat = DataFrame(simdat_crossed(rng, c.nsubj, c.nitem;
                                   subj_btwn=SUBJ_BTWN, item_btwn=ITEM_BTWN,
                                   both_win=BOTH_WIN))
    keep = if c.imbalance == :none
        trues(nrow(dat))
    elseif c.imbalance == :subject
        keep = falses(nrow(dat))
        subjects = unique(dat.subj)
        for (s, subj) in enumerate(subjects)
            idx = findall(==(subj), dat.subj)
            nkeep = floor(Int, s / length(subjects) * length(idx))
            keep[shuffle(rng, idx)[1:nkeep]] .= true
        end
        keep
    elseif c.imbalance == :trial
        # LMMPerm selected `condition == "II"`, which matches no rows ("II" is a
        # level of stimType), so its trial imbalance removed nothing
        keep = trues(nrow(dat))
        idx = findall(==("B"), dat.condition)
        ndrop = floor(Int, 0.2 * length(idx))
        keep[shuffle(rng, idx)[1:ndrop]] .= false
        keep
    else
        throw(ArgumentError("unknown imbalance $(c.imbalance)"))
    end
    dat = dat[keep, :]
    if FORMULAS[c.formula].design == :catcont
        dat.cont = randn(rng, nrow(dat))
    end
    return dat
end

"""
    residual_noise(rng, errors, σ, n)

Draw `n` mean-zero residuals from the non-normal distribution `errors`, scaled by `σ`:

- `:tdist`: t-distribution with 3 degrees of freedom (standard deviation `√3 σ`).
- `:skewed`, `:skewed_40`: skew-normal with scale `σ` and shape 10 or 40, minus its mean.
"""
function residual_noise(rng::AbstractRNG, errors::Symbol, σ, n::Integer)
    if errors == :tdist
        return rand(rng, TDist(3), n) .* σ
    elseif errors in (:skewed, :skewed_40)
        d = SkewNormal(0, σ, errors == :skewed ? 10 : 40)
        return rand(rng, d, n) .- mean(d)
    else
        throw(ArgumentError("unknown error distribution $errors"))
    end
end

"""
    simulate_response(rng, c, dat)

Simulate a response for the design `dat` from the maximal crossed model ([`GEN_FORMULA`](@ref) or, for the `:catcont` designs, [`GEN_FORMULA_CATCONT`](@ref)), with fixed effects `c.β`, residual standard deviation `c.σ` and random-effect standard deviations `c.σ .* c.σ_subj` and `c.σ .* c.σ_item`.
The subject random effects have correlation `c.ρ_subj`; the item random effects are uncorrelated.
"""
function simulate_response(rng::AbstractRNG, c, dat)
    form = FORMULAS[c.formula].design == :catcont ? GEN_FORMULA_CATCONT : GEN_FORMULA
    gen = LinearMixedModel(form, dat; contrasts=CONTRASTS)
    σsim = c.errors == :normal ? c.σ : NONNORMAL_σ
    # create_re takes standard deviations relative to the residual σ
    scale = c.σ / σsim
    k = length(c.σ_subj)
    corrmat = [i == j ? 1.0 : c.ρ_subj for i in 1:k, j in 1:k]
    θ = createθ(gen; subj=create_re((scale .* c.σ_subj)...; corrmat),
                item=create_re((scale .* c.σ_item)...))
    simulate!(rng, gen; β=collect(c.β), σ=σsim, θ)
    y = copy(response(gen))
    if c.errors != :normal
        y .+= residual_noise(rng, c.errors, c.σ, length(y))
    end
    return y
end

"""
    fit_analysis(c, dat; REML=c.reml)

Fit the analysis model `FORMULAS[c.formula].full` to `dat`.
Each optimization is limited to `c.maxtime` seconds and 10 000 evaluations, as in LMMPerm.
"""
function fit_analysis(c, dat; formula=FORMULAS[c.formula].full, REML=c.reml)
    m = LinearMixedModel(formula, dat; contrasts=CONTRASTS)
    m.optsum.maxtime = c.maxtime
    m.optsum.maxfeval = 10_000
    fit!(m; progress=false, REML)
    return m
end
