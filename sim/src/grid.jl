# Simulation grid, ported from LMMPerm `src/sim_parameters.jl`.

"""
    FORMULAS

Analysis models, keyed by name.
Each entry has the `full` model, the `reduced` model without the `condition` fixed effect (for the likelihood-ratio test) and an lme4 formula string (for Kenward–Roger in R).
In the lme4 strings, `cB` is a numeric dummy for `condition == "B"`, so that `||` removes the correlation for the factor exactly as `zerocorr` does.
"""
const FORMULAS = (;
                  f1=(full=@formula(dv ~ 1 + condition + (1 | subj)),
                      reduced=@formula(dv ~ 1 + (1 | subj)),
                      lme4="dv ~ 1 + condition + (1 | subj)"),
                  f2=(full=@formula(dv ~ 1 + condition + zerocorr(1 + condition | subj)),
                      reduced=@formula(dv ~ 1 + zerocorr(1 + condition | subj)),
                      lme4="dv ~ 1 + condition + (1 + cB || subj)"),
                  f3=(full=@formula(dv ~ 1 + condition + (1 + condition | subj)),
                      reduced=@formula(dv ~ 1 + (1 + condition | subj)),
                      lme4="dv ~ 1 + condition + (1 + cB | subj)"),
                  f4=(full=@formula(dv ~ 1 + condition + (1 + condition | subj) +
                                         (1 + condition | item)),
                      reduced=@formula(dv ~ 1 + (1 + condition | subj) +
                                            (1 + condition | item)),
                      lme4="dv ~ 1 + condition + (1 + cB | subj) + (1 + cB | item)"))

"""
    GEN_FORMULA

The data-generating model.
Data are always generated from the maximal crossed model; `σ_subj` and `σ_item` set its random-effect standard deviations (relative to the residual σ), so the analysis model may be misspecified.
"""
const GEN_FORMULA = FORMULAS.f4.full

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

"""
    task_grid(task::Integer)

Return the vector of simulation cells for `task` (1–6), numbered consecutively.

1. Type-I error of permutation variants: formula × σ × BLUP method × inflation × residual permutation.
2. Power of the permutation test for selected formulas and σ.
3. Power of all methods.
4. Sample size and error distribution: methods × errors × effect × BLUP method × subjects × items.
5. Error distribution and imbalance: methods × errors × imbalance × residual permutation × subjects.
6. Sample size with REML: Wald, parametric bootstrap and permutation × effect × BLUP method × subjects × items.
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
    else
        throw(ArgumentError("task must be between 1 and 6, got $task"))
    end
    # permutation-only axes collapse for the other methods, so remove duplicates
    cells = unique(cells)
    return [merge(c, (; task, cell=i)) for (i, c) in enumerate(cells)]
end

"""
    flatten_cell(c)

Return the cell as a flat `NamedTuple` of scalars (tuples split into columns, `Symbol`s as `String`s) for writing to Arrow.
"""
function flatten_cell(c)
    return (; c.task, c.cell,
            method=String(c.method),
            formula=String(c.formula),
            σ_subj_int=c.σ_subj[1], σ_subj_slope=c.σ_subj[2],
            σ_item_int=c.σ_item[1], σ_item_slope=c.σ_item[2],
            β_int=c.β[1], β_condition=c.β[2],
            errors=String(c.errors),
            imbalance=String(c.imbalance),
            c.nsubj, c.nitem, c.nperm,
            blup=String(c.blup),
            residuals=String(c.residuals),
            inflation=String(c.inflation),
            c.reml, c.σ, c.maxtime, c.nrep)
end
