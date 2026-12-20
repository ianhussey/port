# TODO

Planned work for `port`. Not part of the built package (listed in
`.Rbuildignore`).

## Refit models from a reported correlation matrix

Add functions that refit regression, path and SEM models from a reported
correlation matrix (plus the reported N, and SDs where unstandardised
estimates are needed). They would return standardised betas, SEs, test
statistics, p values and R², which could then be compared with the
estimates the article reports.

Two modes:

- **Analysis.** Treat the reported table as the data. Fit the model
  directly to the reported point values and return the estimates. This
  is a plain reanalysis.
- **Verification.** Treat the reported table as rounded. Use the
  rounding box implied by the assumed rounding method (the same
  `decimals` / `delta` / `rounding` arguments that
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  takes) and return the interval of each estimate over the PSD matrices
  in the box. A reported estimate that falls outside its interval cannot
  have come from the reported matrix under that rounding rule.

Notes:

- Reuse the box construction in `R/box.R`, and look at
  [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  for how intervals are handled.
- Verification needs the box to contain at least one PSD matrix. Run
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  first and stop, or warn, when the verdict is `inconsistent`.
- The extreme values of betas and SEs over the box are not closed form.
  Options to compare: sampling or optimising over the box restricted to
  PSD matrices, or interval/linearisation bounds. Decide whether the
  intervals should be rigorous or approximate, and label them
  accordingly.
- Possible backends: closed-form OLS from the matrix for regression;
  `lavaan` with `sample.cov` and `sample.nobs` for path and SEM models
  (as a Suggests dependency).
