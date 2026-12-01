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
| `--task N` | Task 1–6 (required). |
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

| Task | Cells | Varies |
|---|---|---|
| 1 | 108 | Permutation variants under H₀: formula × σ × BLUP method (`ranef`, `olsranef`; not for `f4`) × inflation (CGR, none) × residual permutation (sign-flip, shuffle). |
| 2 | 20 | Permutation power: selected formulas and σ × β_condition ∈ {0, .1, .2, .3, .5}. |
| 3 | 25 | Power of all methods × β_condition. |
| 4 | 576 | Methods × errors (normal, t₃, skew-normal α = 10, 40) × β_condition ∈ {0, .3} × BLUP method × subjects ∈ {4, 10, 30} × items ∈ {2, 10, 30, 50}. |
| 5 | 72 | Methods × errors × imbalance (subject, trial) × residual permutation × subjects ∈ {10, 30}. |
| 6 | 96 | Wald, parametric bootstrap and permutation with REML × β_condition × BLUP method × subjects × items. |

Replicate `k` uses the seed `k` in every cell, as in LMMPerm, so cells with the same data parameters analyse the same data sets and methods can be compared replicate by replicate.

## Output

`DIR/task<N>/grid.arrow` holds the parameters of every cell; `DIR/task<N>/cell<NNNN>.arrow` holds its results, one row per replicate × coefficient × statistic × side:

| Column | Meaning |
|---|---|
| `task`, `cell`, `rep` | Identifiers; join with `grid.arrow` on `task` and `cell`. |
| `coefname` | `(Intercept)` or `condition: B`. |
| `statistic` | `β` or `z` (permutation), `wald`, `pboot`, `lrt`, `kenwardroger`. |
| `side` | `twosided`, `lesser`, `greater`. |
| `pval` | p-value; `missing` for the parametric bootstrap, which only gives a decision. |
| `reject` | Rejection at α = 0.05 (for the bootstrap: the shortest 95% interval, or for one-sided tests the 90% interval, excludes zero). |
| `singular` | Whether the analysis model's fit is singular. |
| `runtime` | Seconds for the replicate. |
| `error` | Error message if the replicate failed, otherwise empty. |
| `warn_*` | Number of warnings: optimizer time or evaluation limit, roundoff, `inflation_factor` rank warning, other. |

The permutation test fixes the intercept at its estimate and tests H₀: β_condition = 0, so only the `condition: B` rows of the permutation test are calibrated tests; the intercept rows are kept for completeness, as in LMMPerm.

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
