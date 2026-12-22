# Why rounded correlation tables can be non-PSD: a realistic data-generating process and simulations

These Quarto documents demonstrate the problem that `port` addresses. Reported correlation matrices are rounded, and rounding (and pairwise deletion) can turn a valid correlation matrix into one that is not positive semidefinite (PSD). How often does that happen for realistic matrices, how far does it move the smallest eigenvalue, and which non-PSD tables in a real corpus (MetaBUS) can these mechanisms explain?

They are not part of the R package (the folder is in `.Rbuildignore`).

## Files (run in order)

| File | What it does |
|---|---|
| `00_dgp_justification.qmd` | Builds and calibrates a data-generating process for realistic published correlation matrices: a hierarchical clustered-constructs model (variables load on correlated constructs; per-table construct correlation and loading levels) with Wishart sampling error and a log-normal n. Each step and parameter is justified, alternatives are compared, and the parameters are calibrated against five MetaBUS summaries with out-of-sample checks against overfitting. Only the MetaBUS tables that port finds consistent with rounding are used (830 of 12,547 certified-inconsistent tables are excluded, and 41 tables that an earlier screen wrongly excluded are set aside, because the split was already locked), and they are split by article into a training set (70%, used for all tuning) and a locked test set (30%), with four eigenvalue features that were never tuned on as held-out realism checks. MetaBUS is treated as a reference, not ground truth. |
| `01_correlation_generators.qmd` | Compares the generator (and stress-test variants: high loadings, a composite next to its components) with MetaBUS and with common generators (onion, eigen), including the smallest eigenvalue. Writes `data/metabus_min_eigen.csv` for 02. |
| `02_rounding_simulation.qmd` | ADEMP simulation of rounding: rounding half away from zero, half up and truncation to 1 to 3 decimals, crossed with n. Violation rates, the shift in the smallest eigenvalue, and a simulation-based cutoff (rule of thumb −3.5δ, δ = 0.5·10^−d). Includes background on prior work on non-PSD correlation matrices and on interval (weak) PSD checks. |
| `03_pairwise_deletion_simulation.qmd` | ADEMP simulation of completely random (MCAR) pairwise deletion, alone and with rounding, and a cutoff −(1.5σ√p + 3.5δ), σ = √((1/(1−m)² − 1)/n). Three patterns of missingness: single values, whole scales, and whole waves. |
| `04_weak_psd.qmd` | Strict versus weak PSD: compares port's rounding-box test (`check_corr_psd()`, `excusable_delta()`, `localize_psd_fault()`) with the eigenvalue bounds and the 02 cutoff on simulated tables (false alarms, detection of injected errors, localisation), the 24 tables checked against the source articles (`../application/metabus/source_checks/`) and all non-PD MetaBUS matrices. |

The generators (`gen_clustered()`, `gen_clustered_high_loadings()`, `gen_clustered_composite()`, `gen_onion()`) are in the port package, so install it first (`devtools::install()` from the repository root). `functions/` holds the calibration helpers (`dgp_calibration.R`) and `offdiag()` (`helpers.R`). The MetaBUS matrices are read from `application/metabus/data/raw/matrixList.RData`.

## Caching and run time

The train/test split is saved once in `data/metabus_split.csv` and never redrawn. Each simulation saves its results to `data/` the first time it runs and loads them afterwards; set `rerun_simulation <- TRUE` to re-run. All caches are included, so the documents render in a few minutes. Re-running the simulations takes roughly 60 minutes (00), 5 minutes (02), 30 minutes (03) and 35 minutes (04) on 4 cores. Render with `LANG=C.UTF-8` on Linux so that Greek letters print correctly.

## Key results

- The calibrated generator never produces a non-PSD population matrix, and after sampling error and rounding almost never does (none in 01's twin sets; 1.7% at p = 40 with MetaBUS-like n in 02), whereas 12% of MetaBUS matrices are non-PSD (41% at 21+ variables).
- Rounding to 2 or 3 decimals moves the smallest eigenvalue by about ±1δ, not the worst case (p − 1)δ. A smallest eigenvalue above −3.5δ is consistent with rounding alone. As a cutoff, −3.5δ flags at most 0.04% of valid tables at 2 or 3 decimals, under every generator and sample size studied. It does not hold at 1 decimal.
- About 58% of non-PSD MetaBUS matrices fall below that cutoff, so rounding is an implausible explanation for them. Pairwise deletion with modest missingness is a far stronger source of non-PSD matrices than rounding.
