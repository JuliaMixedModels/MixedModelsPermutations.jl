# Simulation grid, ported from LMMPerm `src/sim_parameters.jl`.

const CONDITION = "condition: B"
const CATCONT_TESTED = (CONDITION, "cont", "condition: B & cont")

"""
    FORMULAS

Analysis models, keyed by name.
Each entry has
- `full`: the analysis model;
- `reduced`: the model without the `condition` fixed effect, for the likelihood-ratio test (`nothing` if not used);
- `lme4`: an lme4 formula string, for Kenward–Roger in R;
- `design`: the data-generating design, `:condition` ([`GEN_FORMULA`](@ref), LMMPerm) or `:catcont` ([`GEN_FORMULA_CATCONT`](@ref), #2);
- `tested`: the coefficients that the permutation test sets to zero under H₀.

`f1`–`f4` are the LMMPerm models.
`g1`–`g4` are the four designs proposed in #2, with a categorical predictor `condition`, a continuous predictor `cont` and their interaction.
In the lme4 strings, `cB` is a numeric dummy for `condition == "B"`, so that `||` removes the correlation for the factor exactly as `zerocorr` does.
"""
const FORMULAS = (;
                  f1=(full=@formula(dv ~ 1 + condition + (1 | subj)),
                      reduced=@formula(dv ~ 1 + (1 | subj)),
                      lme4="dv ~ 1 + condition + (1 | subj)",
                      design=:condition, tested=(CONDITION,)),
                  f2=(full=@formula(dv ~ 1 + condition + zerocorr(1 + condition | subj)),
                      reduced=@formula(dv ~ 1 + zerocorr(1 + condition | subj)),
                      lme4="dv ~ 1 + condition + (1 + cB || subj)",
                      design=:condition, tested=(CONDITION,)),
                  f3=(full=@formula(dv ~ 1 + condition + (1 + condition | subj)),
                      reduced=@formula(dv ~ 1 + (1 + condition | subj)),
                      lme4="dv ~ 1 + condition + (1 + cB | subj)",
                      design=:condition, tested=(CONDITION,)),
                  f4=(full=@formula(dv ~ 1 + condition + (1 + condition | subj) +
                                         (1 + condition | item)),
                      reduced=@formula(dv ~ 1 + (1 + condition | subj) +
                                            (1 + condition | item)),
                      lme4="dv ~ 1 + condition + (1 + cB | subj) + (1 + cB | item)",
                      design=:condition, tested=(CONDITION,)),
                  g1=(full=@formula(dv ~ 1 + (1 | subj)),
                      reduced=nothing,
                      lme4="dv ~ 1 + (1 | subj)",
                      design=:catcont, tested=("(Intercept)",)),
                  g2=(full=@formula(dv ~ 1 + condition * cont +
                                         zerocorr(1 + condition * cont | subj)),
                      reduced=nothing,
                      lme4="dv ~ 1 + cB * cont + (1 + cB * cont || subj)",
                      design=:catcont, tested=CATCONT_TESTED),
                  g3=(full=@formula(dv ~ 1 + condition * cont +
                                         zerocorr(1 + condition * cont | subj) +
                                         zerocorr(1 + condition | item)),
                      reduced=nothing,
                      lme4="dv ~ 1 + cB * cont + (1 + cB * cont || subj) + (1 + cB || item)",
                      design=:catcont, tested=CATCONT_TESTED),
                  g4=(full=@formula(dv ~ 1 + condition * cont +
                                         (1 + condition * cont | subj)),
                      reduced=nothing,
                      lme4="dv ~ 1 + cB * cont + (1 + cB * cont | subj)",
                      design=:catcont, tested=CATCONT_TESTED))

"""
    GEN_FORMULA

The data-generating model.
Data are always generated from the maximal crossed model; `σ_subj` and `σ_item` set its random-effect standard deviations (relative to the residual σ), so the analysis model may be misspecified.
"""
const GEN_FORMULA = FORMULAS.f4.full

"""
    GEN_FORMULA_CATCONT

The data-generating model for the `:catcont` designs of #2: `condition`, a standard-normal continuous predictor `cont` and their interaction, with all four terms varying by subject and `condition` varying by item.
`σ_subj` has four entries (intercept, `condition`, `cont`, interaction), `σ_item` two, and `β` four; `ρ_subj` is the correlation between every pair of subject random effects.
"""
const GEN_FORMULA_CATCONT = @formula(dv ~ 1 + condition * cont +
                                          (1 + condition * cont | subj) +
                                          (1 + condition | item))

"""
    METHODS

Inference methods: the permutation test and the comparators from LMMPerm.
"""
const METHODS = (:permutation, :wald, :pboot, :lrt, :kenwardroger)

"""
    DEFAULT_CELL

Default parameters of a simulation cell.
Permutation-only parameters (`blup`, `residuals`, `inflation`) are set to `:na` for other methods by [`cell`](@ref).
For `:pboot`, `nperm` is the number of bootstrap replicates.
"""
const DEFAULT_CELL = (; task=0, cell=0,
                      method=:permutation,
                      formula=:f3,
                      σ_subj=(1.0, 1.0),
                      σ_item=(0.0, 0.0),
                      ρ_subj=0.0,
                      β=(0.0, 0.0),
                      errors=:normal,
                      imbalance=:none,
                      nsubj=30,
                      nitem=30,
                      nperm=1000,
                      blup=:ranef,
                      residuals=:shuffle,
                      inflation=:cgr,
                      reml=false,
                      σ=1.0,
                      maxtime=0.5,
                      nrep=5000)

"""
    cell(; kwargs...)

Create a simulation cell from [`DEFAULT_CELL`](@ref), overriding the given parameters.
"""
function cell(; kwargs...)
    c = merge(DEFAULT_CELL, values(kwargs))
    c.method in METHODS || throw(ArgumentError("unknown method $(c.method)"))
    c.formula in keys(FORMULAS) || throw(ArgumentError("unknown formula $(c.formula)"))
    if c.method != :permutation
        c = merge(c, (; blup=:na, residuals=:na, inflation=:na))
    end
    return c
end

# σ settings for the subject-only models (f1–f3) and for the crossed model (f4)
const SUBJ_ONLY_σ = [((1.0, 0.0), (0.0, 0.0)),
                     ((1.0, 1.0), (0.0, 0.0)),
                     ((1.0, 4.0), (0.0, 0.0)),
                     ((4.0, 1.0), (0.0, 0.0))]
const CROSSED_σ = [((1.0, 1.0), (1.0, 0.0)),
                   ((1.0, 1.0), (1.0, 1.0)),
                   ((1.0, 1.0), (1.0, 4.0))]
const EFFECTS = [(0.0, 0.0), (0.0, 0.1), (0.0, 0.2), (0.0, 0.3), (0.0, 0.5)]

# the four designs of #2: formula, subject SDs, item SDs, subject correlation
const CATCONT_DESIGNS = [(:g1, (1.0, 0.0, 0.0, 0.0), (0.0, 0.0), 0.0),
                         (:g2, (1.0, 1.0, 1.0, 1.0), (0.0, 0.0), 0.0),
                         (:g3, (1.0, 1.0, 1.0, 1.0), (1.0, 1.0), 0.0),
                         (:g4, (1.0, 1.0, 1.0, 1.0), (0.0, 0.0), 0.5)]

"""
    task_grid(task::Integer)

Return the vector of simulation cells for `task` (1–7), numbered consecutively.

1. Type-I error of permutation variants: formula × σ × BLUP method × inflation × residual permutation.
2. Power of the permutation test for selected formulas and σ.
3. Power of all methods.
4. Sample size and error distribution: methods × errors × effect × BLUP method × subjects × items.
5. Error distribution and imbalance: methods × errors × imbalance × residual permutation × subjects.
6. Sample size with REML: Wald, parametric bootstrap and permutation × effect × BLUP method × subjects × items.
7. Type-I error for the four designs of #2 (categorical × continuous predictors): design × method (permutation, Wald, parametric bootstrap, Kenward–Roger) × residual permutation × subjects.
   The intercept-only design `g1` tests the intercept, which only sign-flipping can do.
"""
function task_grid(task::Integer)
    cells = if task == 1
        [cell(; formula=f, σ_subj=s, σ_item=i, blup=b, inflation=inf, residuals=r)
         for f in (:f1, :f2, :f3, :f4)
         for (s, i) in (f == :f4 ? CROSSED_σ : SUBJ_ONLY_σ)
         for b in (f == :f4 ? (:ranef,) : (:ranef, :olsranef))
         for inf in (:cgr, :none)
         for r in (:signflip, :shuffle)]
    elseif task == 2
        designs = [(:f1, (1.0, 0.0), (0.0, 0.0)),
                   (:f3, (1.0, 1.0), (0.0, 0.0)),
                   (:f3, (1.0, 4.0), (0.0, 0.0)),
                   (:f4, (1.0, 1.0), (1.0, 1.0))]
        [cell(; formula=f, σ_subj=s, σ_item=i, β=β)
         for (f, s, i) in designs for β in EFFECTS]
    elseif task == 3
        [cell(; method=m, β=β) for m in METHODS for β in EFFECTS]
    elseif task == 4
        [cell(; method=m, errors=e, β=β, blup=b, nsubj=ns, nitem=ni)
         for m in METHODS
         for e in (:normal, :tdist, :skewed, :skewed_40)
         for β in ((0.0, 0.0), (0.0, 0.3))
         for b in (:ranef, :olsranef)
         for ns in (4, 10, 30)
         for ni in (2, 10, 30, 50)]
    elseif task == 5
        [cell(; method=m, errors=e, imbalance=imb, residuals=r, nsubj=ns)
         for m in METHODS
         for e in (:normal, :tdist, :skewed)
         for imb in (:subject, :trial)
         for r in (:shuffle, :signflip)
         for ns in (10, 30)]
    elseif task == 6
        [cell(; method=m, β=β, blup=b, nsubj=ns, nitem=ni, reml=true)
         for m in (:wald, :pboot, :permutation)
         for β in ((0.0, 0.0), (0.0, 0.3))
         for b in (:ranef, :olsranef)
         for ns in (4, 10, 30)
         for ni in (2, 10, 30, 50)]
    elseif task == 7
        [cell(; method=m, formula=f, σ_subj=s, σ_item=i, ρ_subj=ρ,
              β=(0.0, 0.0, 0.0, 0.0), residuals=r, nsubj=ns, nitem=20)
         for (f, s, i, ρ) in CATCONT_DESIGNS
         for m in (:permutation, :wald, :pboot, :kenwardroger)
         for r in (f == :g1 ? (:signflip,) : (:signflip, :shuffle))
         for ns in (10, 30)]
    else
        throw(ArgumentError("task must be between 1 and 7, got $task"))
    end
    # permutation-only axes collapse for the other methods, so remove duplicates
    cells = unique(cells)
    return [merge(c, (; task, cell=i)) for (i, c) in enumerate(cells)]
end

"""
    flatten_cell(c)

Return the cell as a flat `NamedTuple` of scalars (tuples split into columns, `Symbol`s as `String`s) for writing to Arrow.
The `cont` and interaction columns are zero for the `:condition` designs, which have no such terms.
"""
function flatten_cell(c)
    return (; c.task, c.cell,
            method=String(c.method),
            formula=String(c.formula),
            design=String(FORMULAS[c.formula].design),
            σ_subj_int=c.σ_subj[1], σ_subj_slope=c.σ_subj[2],
            σ_subj_cont=entry(c.σ_subj, 3), σ_subj_inter=entry(c.σ_subj, 4),
            σ_item_int=c.σ_item[1], σ_item_slope=c.σ_item[2],
            c.ρ_subj,
            β_int=c.β[1], β_condition=c.β[2],
            β_cont=entry(c.β, 3), β_inter=entry(c.β, 4),
            errors=String(c.errors),
            imbalance=String(c.imbalance),
            c.nsubj, c.nitem, c.nperm,
            blup=String(c.blup),
            residuals=String(c.residuals),
            inflation=String(c.inflation),
            c.reml, c.σ, c.maxtime, c.nrep)
end

function entry(t, i)
    return i <= length(t) ? Float64(t[i]) : 0.0
end
