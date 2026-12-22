# TODO

Planned work for `port`. Not part of the built package (listed in
`.Rbuildignore`).

## Use the diagonal for disattenuation

Tables often have the reliabilities on the diagonal.
[`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
should be able to take them from there instead of requiring
`reliability`, and the app should do the same.

- Now the package stops with “Diagonal entries must equal 1”, and the
  app overwrites the diagonal with 1 without saying so.
- Decide what a 1, a blank or a dash on the diagonal means (single-item
  variables such as age), and refuse square roots of the AVE, which are
  also printed there.
- The diagonal needs its own `reliability_decimals`.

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

## Possible: a “distance to the PSD boundary” stress knob for the generators

An idea for papers B (rounding) and D (power/false positives), not
decided. Step a generated matrix part of the way towards the PSD
boundary (smallest eigenvalue 0), with a step size from 0 (unchanged) to
1 (on the boundary), in the style of the line search to the boundary in
fungible’s `Ravgr()` (Waller, 2025). The direction could be generic or
error-shaped (for example a sign flip or a transposed cell).

- **B:** show strict-PSD failure rates under rounding as a function of
  nearness to the boundary while p and structure stay fixed, and that
  port raises no false alarms all the way up to the boundary. This would
  be a cleaner stress test than the current high-loadings and composite
  variants.
- **D:** separate error severity from matrix fragility when estimating
  detection power.
- To check first: how exactly `Ravgr()` steps to the boundary
  (direction, scaling, how it keeps the unit diagonal and the mean r),
  and whether its approach carries over.
