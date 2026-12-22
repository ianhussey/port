# TODO

Planned work for `port`. Not part of the built package (listed in
`.Rbuildignore`).

## Input checks

Warn about input that is probably wrong, whether or not it makes the
table non-PSD. Most of these errors leave a table that is still
possible, so the verdict alone does not reveal them. Options: warnings
inside the existing functions, or a separate function that lists every
problem at once and that the other functions and the app call.

Values:

- **Inconsistent precision.** Too many values end in zero for the
  declared decimals (binomial test against 10%, p \< .001). Of the 1,222
  MetaBUS tables with three decimals and at least six values, 545
  trigger this, against 12 of 10,866 with two decimals. It found nearly
  all simulated mixtures with 10 or more variables and half of the cells
  rounded further, and half of them with 5 variables. Offer a per-cell
  `decimals` matrix.
- **More decimals than declared.** The range is then too wide and errors
  are missed.
- **Missing decimal point.** 35 for .35. Stop with an error:
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  now answers `inconsistent`.
- **Dropped leading zeros.** .5 for .05, or 5 for .05. Look for
  single-digit values in a table that otherwise has two decimals.
- **Range violations.** \|r\| \> 1, reliabilities outside 0 to 1 or
  given as percentages, a `delta` of .5 or more. Separate impossible
  input from an impossible table.
- **Many exact zeros but few values near zero.** Probably blanks or
  non-significant values entered as 0; they should be `NA`. Triggers for
  97 of 12,219 MetaBUS tables.
- **r = 1.00 or -1.00 off the diagonal,** and two variables with the
  same correlations with all others: often a repeated row or variable.
  In MetaBUS, 61 and 14 tables.

Layout:

- **Row names in another order than column names,** in the package and
  the app. The same for named reliabilities.
- **The two triangles differ.** Often two samples, or raw and corrected
  values. Say so in the error.
- **Many missing cells.** Say that the test is weak.

Meaning:

- **A total with its subscales in
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md).**
  Their errors are correlated, so the correction does not hold. One
  variable almost fully predicted by the others (R² \> .98) is a
  possible sign.
- **Caution printed with `inconsistent`.** Add partial correlations,
  range corrections, combined samples and zeros for non-significant
  values.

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

## Recount the MetaBUS tables with mixed precision

The count of 871 inconsistent tables gives every cell the largest number
of decimals found in its table. At least 35 of them are clearly mixed
and are consistent once each cell gets its own precision; one has two
decimals in 1,025 of 1,035 cells. Repeat the screen with a `decimals`
matrix, and update simulations 00, 01 and 04 and `application/metabus`.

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
