# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.3.0]

Results from `nonparametricbootstrap` and `permutation` change from v0.2.0 for
every model because of the inflation-factor fixes below. Rerun any analyses
that used v0.2.

### Added

- Support for MixedModels.jl v5. MixedModels v4.22 and later remain supported ([#72]).
- `model_residuals(model, blups)` is exported. It replaces the pirated
  `residuals(model, blups)` method ([#72]).
- `inflation_factor` warns when the empirical BLUP covariance has lower rank
  than the estimated covariance, for example in singular or near-singular fits.
  In that case the inflated BLUPs cannot match the model's covariance.
  Simplifying the random-effects structure or using `blup_method=olsranef` can
  help ([#71]).
- BlockDiagonals 0.2 is allowed ([#58]).

### Changed

- **Breaking:** Julia 1.10 or later is required (previously 1.9) ([#74]).
- **Breaking:** the default `residual_method` for `permutation` is now
  `model_residuals` ([#72]).
- The default random number generator is `Random.default_rng()` instead of
  `Random.GLOBAL_RNG` ([#67]).
- Docstrings for `permutation` and `permutationtest` now describe the actual
  keyword arguments (`progress`, `inflation_method`, `statistic`, `β`) ([#67]).
- The documentation includes the API page and deploys from the
  JuliaMixedModels organization ([#67]).

### Fixed

- The nonparametric bootstrap applied each inflation factor to the wrong term,
  shifted by one position. With a single random-effects term, the BLUPs were
  scaled by the residual inflation factor instead of their own. With several
  terms, every term got its neighbour's factor ([#68]).
- `inflation_factor` now uses the Cholesky ratio L_R · L_S⁻¹ from Carpenter,
  Goldstein & Rasbash (2003) instead of the covariance ratio Σ_R · Σ_S⁻¹. The
  covariance ratio over-inflated the random-effect standard deviations and
  could flip the sign of correlations. Inflated BLUPs now reproduce the
  estimated random-effect covariance. This affects both `nonparametricbootstrap`
  and `permutation` ([#69]).
- Added a regression test for `zerocorr` models ([#70]).
- Fixed the README installation instructions ([#67]).

### Removed

- **Breaking:** the method `residuals(::LinearMixedModel, blups)`. It extended
  `StatsAPI.residuals` for types this package doesn't own (type piracy). Use
  `model_residuals` instead ([#72]).

## [0.2.0] - 2024-04-04

### Added

- `permutationtest` computes p-values from a `MixedModelPermutation`. It
  supports two-sided and one-sided tests, both the `z` and the `β` statistics,
  and a null hypothesis other than zero (`β`). The p-values use the
  Phipson & Smyth (2010) correction for randomly drawn permutations ([#40]).
- `olsranef(model, :inflated_identity)` computes pseudo-OLS estimates of the
  random effects ([#34]).
- `nonparametricbootstrap` accepts `residual_method`, `blup_method` and
  `inflation_method`, like `permutation` already did ([#34]).

### Changed

- **Breaking:** `inflation_factor` is computed from the ratio of the estimated
  to the empirical BLUP covariance ([#39], [#40]). This was replaced again in
  v0.3.0.
- **Breaking:** `use_threads` and `hide_progress` were replaced by `progress`
  ([#52]).
- **Breaking:** requires MixedModels 4.22 and Julia 1.9 ([#52]).
- Supports StatsBase 0.34 and StatsModels 0.7 ([#43], [#44]).

## [0.1.4] - 2022-03-08

### Added

- `permutation` accepts `residual_method` (how residuals are computed) and
  `inflation_method` (how the inflation factor is computed) ([#28]).
- `permutation` supports models with `zerocorr` random effects ([#30]).
- A notebook demonstrating the residual methods ([#32]).

### Changed

- **Breaking:** the `permutation` keyword `resid_method` (`:signflip` /
  `:shuffle`) is renamed `residual_permutation`. `*_method` keywords now always
  take a function ([#28]).
- `MixedModelPermutation` uses the bootstrap type hierarchy and progress display
  from MixedModels 4 ([#31]).
- Requires MixedModels 4.2.1 ([#30]).

### Fixed

- Type parameters of the bootstrap results ([#33]).
- `olsranef` with singular random-effects designs ([#11]).

## [0.1.3] - 2021-07-20

### Changed

- **Breaking:** requires MixedModels 4 and Julia 1.6 ([#23], [#26]).
- `olsranef` reparameterizes the random-effects model matrix internally ([#22]).

## [0.1.2] - 2021-04-01

### Added

- Progress bar for `permutation`, which `hide_progress` turns off ([#20]).
- Zenodo DOI for citation ([#18]).

### Changed

- With `use_threads=true`, `permutation` locks the random number generator
  shared between threads ([#20]).
- Requires MixedModels 3.5 ([#20]).

## [0.1.1] - 2021-02-19

### Added

- `permutation`: permutation testing for linear mixed models following
  ter Braak (1992). Residuals are sign-flipped (`:signflip`) or shuffled
  (`:shuffle`), and BLUPs are sign-flipped ([#12], [#14]).
- `permutationtest` for computing p-values from a permutation ([#12]).
- `olsranef`: unshrunken OLS estimates of the random effects, for use as
  `blup_method` ([#14]).

## [0.1.0] - 2021-02-18

### Added

- `nonparametricbootstrap`: nonparametric bootstrap for linear mixed models
  following Carpenter, Goldstein & Rasbash (2003) ([#9]).
- `MixedModelPermutation` type for storing resampling results ([#9]).

<!-- Versions -->
[Unreleased]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/compare/v0.2.0...HEAD
[0.3.0]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/compare/v0.1.4...v0.2.0
[0.1.4]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/compare/v0.1.3...v0.1.4
[0.1.3]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/compare/v0.1.2...v0.1.3
[0.1.2]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/compare/v0.1.1...v0.1.2
[0.1.1]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/releases/tag/v0.1.0

<!-- Pull requests -->
[#9]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/9
[#11]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/11
[#12]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/12
[#14]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/14
[#18]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/18
[#20]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/20
[#22]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/22
[#23]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/23
[#26]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/26
[#28]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/28
[#30]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/30
[#31]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/31
[#32]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/32
[#33]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/33
[#34]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/34
[#39]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/39
[#40]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/40
[#43]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/43
[#44]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/44
[#52]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/52
[#58]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/58
[#67]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/67
[#68]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/68
[#69]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/69
[#70]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/70
[#71]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/71
[#72]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/72
[#74]: https://github.com/JuliaMixedModels/MixedModelsPermutations.jl/pull/74
