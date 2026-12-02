# Simulations

Type-I error and power simulations for MixedModelsPermutations.jl (#2), ported from the LMMPerm simulation study by Benedikt Ehinger (<https://github.com/behinger/LMMPerm>).

The simulations compare the permutation test with Wald z-tests, the parametric bootstrap, likelihood-ratio tests and (optionally) Kenward–Roger t-tests, on simulated crossed subject × item designs.

## Setup

The environment uses the package from the parent directory (via `[sources]`, so Julia 1.11 or later):

```sh
julia --project=sim -e 'using Pkg; Pkg.instantiate()'
```

## Running

```sh
julia --project=sim -t auto sim/run.jl --task 1 --reduced
```

| Option | Meaning |
|---|---|
| `--task N` | Task 1–7 (required). |
| `--cells A:B` | Run only cells A to B. |
| `--reduced` | 100 replicates and 200 permutations per cell, instead of 5000 and 1000. |
| `--nrep N`, `--nperm N` | Replicates per cell; permutations (or bootstrap replicates) per test. |
| `--outdir DIR` | Output directory (default `sim/results`, which is git-ignored). |
| `--kr` | Also run the Kenward–Roger cells (see below). Without it, those cells record an error. |
| `--list` | Print the cells of the task and exit. |

Replicates run in parallel over Julia threads (BLAS is set to one thread).
Each cell is written as soon as it finishes, and cells whose file already exists are skipped, so an interrupted run can be restarted with the same command.

Rough timings on 8 threads: a 30 × 30 permutation cell takes about 0.4 s per replicate with 200 permutations.
A reduced cell therefore takes under a minute, a reduced task 1 (108 cells) a bit over an hour, and a full cell (5000 replicates × 1000 permutations) a few hours, so the full grid needs a cluster.

### Kenward–Roger

Kenward–Roger needs R with lme4 and lmerTest, and RCall.
RCall is not part of the `sim` environment; install it in a separate environment and stack that environment:

```sh
julia --project=/path/to/rcallenv -e 'using Pkg; Pkg.add("RCall")'
JULIA_LOAD_PATH="@:/path/to/rcallenv:@stdlib" julia --project=sim -t auto sim/run.jl --task 3 --kr
```

R is not thread-safe, so the R calls run one at a time.
lmerTest's Kenward–Roger computation is also slow for the larger models: for task 7, design `g3` with 30 subjects takes about 50 s per replicate.

## Design

Data come from `MixedModelsSim.simdat_crossed`: subjects (between-subject factor `age`), items (between-item factor `stimType`), and a within-subject, within-item factor `condition` (A/B).
The response is always generated from the maximal crossed model `dv ~ 1 + condition + (1 + condition | subj) + (1 + condition | item)` with uncorrelated random effects; the analysis model can be simpler:

| Name | Analysis model |
|---|---|
| `f1` | `dv ~ 1 + condition + (1 \| subj)` |
| `f2` | `dv ~ 1 + condition + zerocorr(1 + condition \| subj)` |
| `f3` | `dv ~ 1 + condition + (1 + condition \| subj)` (default) |
| `f4` | `dv ~ 1 + condition + (1 + condition \| subj) + (1 + condition \| item)` |

The tested effect is `condition: B`.
Defaults: 30 subjects, 30 items, residual σ = 1, subject SDs (1, 1), item SDs (0, 0), β = (0, 0), normal errors, balanced design, ML fits.

Task 7 uses the four designs proposed in #2, which add a continuous predictor `cont` (standard normal, drawn per observation) and its interaction with `condition`.
The response is generated from `dv ~ 1 + condition * cont + (1 + condition * cont | subj) + (1 + condition | item)` with all β = 0, and analysed with the matching model:

| Name | Analysis model | Generating SDs and correlation | Tested by the permutation test |
|---|---|---|---|
| `g1` | `dv ~ 1 + (1 \| subj)` | subject intercept 1 | intercept |
| `g2` | `dv ~ 1 + condition * cont + zerocorr(1 + condition * cont \| subj)` | subject 1, 1, 1, 1 | all slopes jointly |
| `g3` | `g2` + `zerocorr(1 + condition \| item)` | subject 1, 1, 1, 1; item 1, 1 | all slopes jointly |
| `g4` | `dv ~ 1 + condition * cont + (1 + condition * cont \| subj)` | subject 1, 1, 1, 1, all correlations 0.5 | all slopes jointly |

The permutation test sets the tested coefficients to zero under H₀ and keeps the others at their estimates.
For `g1` that is the intercept, which only sign-flipping can test, so `g1` has no shuffle cells.

| Task | Cells | Varies |
|---|---|---|
| 1 | 108 | Permutation variants under H₀: formula × σ × BLUP method (`ranef`, `olsranef`; not for `f4`) × inflation (CGR, none) × residual permutation (sign-flip, shuffle). |
| 2 | 20 | Permutation power: selected formulas and σ × β_condition ∈ {0, .1, .2, .3, .5}. |
| 3 | 25 | Power of all methods × β_condition. |
| 4 | 576 | Methods × errors (normal, t₃, skew-normal α = 10, 40) × β_condition ∈ {0, .3} × BLUP method × subjects ∈ {4, 10, 30} × items ∈ {2, 10, 30, 50}. |
| 5 | 72 | Methods × errors × imbalance (subject, trial) × residual permutation × subjects ∈ {10, 30}. |
| 6 | 96 | Wald, parametric bootstrap and permutation with REML × β_condition × BLUP method × subjects × items. |
| 7 | 38 | Type-I error for the #2 designs: design (`g1`–`g4`) × method (permutation, Wald, parametric bootstrap, Kenward–Roger) × residual permutation × subjects ∈ {10, 30}, with 20 items. |

Replicate `k` uses the seed `k` in every cell, as in LMMPerm, so cells with the same data parameters analyse the same data sets and methods can be compared replicate by replicate.

## Output

`DIR/task<N>/grid.arrow` holds the parameters of every cell; `DIR/task<N>/cell<NNNN>.arrow` holds its results, one row per replicate × coefficient × statistic × side:

| Column | Meaning |
|---|---|
| `task`, `cell`, `rep` | Identifiers; join with `grid.arrow` on `task` and `cell`. |
| `coefname` | `(Intercept)`, `condition: B`, and for task 7 `cont` and `condition: B & cont`. |
| `statistic` | `β` or `z` (permutation), `wald`, `pboot`, `lrt`, `kenwardroger`. |
| `side` | `twosided`, `lesser`, `greater`. |
| `pval` | p-value; `missing` for the parametric bootstrap, which only gives a decision. |
| `reject` | Rejection at α = 0.05 (for the bootstrap: the shortest 95% interval, or for one-sided tests the 90% interval, excludes zero). |
| `singular` | Whether the analysis model's fit is singular. |
| `runtime` | Seconds for the replicate. |
| `error` | Error message if the replicate failed, otherwise empty. |
| `warn_*` | Number of warnings: optimizer time or evaluation limit, roundoff, `inflation_factor` rank warning, other. |

The permutation test fixes the untested coefficients at their estimates (for tasks 1–6, it tests H₀: β_condition = 0 with the intercept fixed), so only the rows of the tested coefficients are calibrated tests; the other rows are kept for completeness, as in LMMPerm.

### Summaries

```sh
julia --project=sim sim/summarise.jl --task 7
```

prints a Markdown table of the two-sided rejection rates at α = 0.05 for every cell and calibrated coefficient, with exact (Clopper–Pearson) 95% intervals, the number of failed replicates (`nerr`) and the share of singular fits.
`--all` adds the one-sided tests and the uncalibrated rows.
All rows are also written to `DIR/task<N>/summary.arrow`.

## Results: type-I error for the #2 designs (task 7)

Run with `--nrep 1000 --nperm 200` (82 minutes on 8 threads), without Kenward–Roger.
Two-sided rejection rates at α = 0.05 under H₀; ranges are over the three slopes (`condition`, `cont`, interaction), or the intercept for `g1`.
With 1000 replicates the exact 95% interval around 0.05 is about 0.037–0.065.

| Design | Subjects | Permutation z, sign-flip | Permutation z, shuffle | Permutation β, sign-flip | Permutation β, shuffle | Wald | Parametric bootstrap |
|---|---|---|---|---|---|---|---|
| `g1` | 10 | 0.048 | – | 0.105 | – | 0.099 | 0.122 |
| `g1` | 30 | 0.051 | – | 0.065 | – | 0.063 | 0.087 |
| `g2` | 10 | 0.037–0.048 | 0.041–0.045 | 0.087–0.100 | 0.090–0.096 | 0.087–0.094 | 0.106–0.108 |
| `g2` | 30 | 0.045–0.049 | 0.043–0.050 | 0.059–0.061 | 0.060–0.063 | 0.059–0.063 | 0.068–0.084 |
| `g3` | 10 | 0.041–0.055 | 0.040–0.055 | 0.082–0.092 | 0.073–0.099 | 0.077–0.092 | 0.093–0.114 |
| `g3` | 30 | 0.042–0.050 | 0.045–0.051 | 0.055–0.070 | 0.059–0.068 | 0.053–0.063 | 0.077–0.091 |
| `g4` | 10 | 0.044–0.046 | 0.040–0.053 | 0.089–0.101 | 0.089–0.097 | 0.085–0.096 | 0.107–0.124 |
| `g4` | 30 | 0.042–0.049 | 0.039–0.057 | 0.056–0.072 | 0.054–0.073 | 0.055–0.071 | 0.068–0.082 |

- The permutation test with the **z statistic** keeps the nominal level in every design, with both residual permutation schemes, including 10 subjects.
- With the **β statistic** it is as liberal as the Wald test (up to 0.10 with 10 subjects), which supports `statistic=:z` as the default of `permutationtest`.
- The parametric bootstrap (shortest 95% interval of 200 replicates) is the most liberal method.
- 22% of the `g4` fits with 10 subjects are singular; the z statistic stays calibrated for them.

Reproduce with `julia --project=sim -t auto sim/run.jl --task 7 --nrep 1000 --nperm 200` and `julia --project=sim sim/summarise.jl --task 7`.

## Differences from LMMPerm

Results from LMMPerm cannot be reused: they predate the inflation-factor fixes in v0.3.0 (#56, CGR Cholesky ratio).
The port also changes:

- **Trial imbalance** removes 20% of the `condition == "B"` observations. LMMPerm selected `condition == "II"`, which matches no rows, so its trial imbalance removed nothing.
- **Imbalanced designs** are drawn once per replicate and used for both simulation and analysis. LMMPerm simulated on one draw and analysed another, so the responses did not belong to the analysed rows.
- **Kenward–Roger one-sided p-values** come from the t-distribution. LMMPerm's `:lesser` and `:greater` were swapped.
- **No random-effect inflation** (`inflation = none`) uses the identity for every random-effect term. LMMPerm's version had a single identity, which misaligned the factors for the crossed model.
- **Kenward–Roger** is refit in R with `lmerTest::lmer`, with a numeric dummy for the zerocorr slopes, instead of converting the Julia fit with JellyMe4 and `afex::lmer_alt`.
- **The permutation test** passes the null hypothesis `β` to `permutationtest` (LMMPerm used the default zero vector, which only affected the intercept rows).
- **Runner**: threads and Arrow files instead of Slurm, Distributed and DrWatson; seeds use StableRNGs.
