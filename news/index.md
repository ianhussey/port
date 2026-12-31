# Changelog

## port 0.21.0

- The Shiny app is now on the website, at
  <https://ianhussey.github.io/port/app/>. It runs entirely in the
  browser, without a server, so data never leave the user’s computer.
  The website workflow builds and publishes it.

## port 0.20.0

- The Shiny app now ships with the package:
  [`run_app()`](https://ianhussey.github.io/port/reference/run_app.md)
  opens it, and
  [`list_apps()`](https://ianhussey.github.io/port/reference/run_app.md)
  lists the apps available. ‘shiny’, ‘bslib’, ‘readxl’ and ‘writexl’ are
  suggested packages, and
  [`run_app()`](https://ianhussey.github.io/port/reference/run_app.md)
  gives the install command if any are missing. The app’s source moved
  from `app/shiny_app/` to `inst/apps/port/`, the same layout as in
  recalc, strait and truffle. The online version is unchanged at
  <https://errors.shinyapps.io/port/>.

## port 0.19.1

- New tutorial on the website, “Checking a printed table, step by step”:
  reading a table with
  [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md),
  looking for typing errors with
  [`check_corr_input()`](https://ianhussey.github.io/port/reference/check_corr_input.md),
  and testing the table and its significance symbols with
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  and
  [`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md).
  Get started, the README and the help pages link to it.
- The README lists
  [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
  and
  [`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md)
  in its table of functions, no longer shows `decimals = 2` as a
  default, and its example of screening a corpus no longer gives a
  warning about zeros.

## port 0.19.0

This version separates reading a table from testing it. The functions
that test a table report bad input and never repair it. All tidying is
done by the new
[`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md).

- New function
  [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
  turns a printed table into numbers: correlations, decimals per cell,
  significance level per cell, and the values on the diagonal. It lists
  every change it made. The levels of the significance symbols are set
  with `key`; the default is that of the APA, and a message says when it
  was used. Different characters for one symbol, such as the many
  asterisks and crosses of Unicode, count as the same. A symbol that is
  not in the key is an error.
- New function
  [`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md)
  tests whether the significance level of each cell is possible for the
  printed correlation and the sample size. It takes levels, not symbols,
  allows for rounding and for a sample size that differs between cells,
  and needs to know the number of tails.
- Breaking: the functions that test a table take only numbers. They stop
  at text and at cells given in one triangle only. `decimals` is always
  required, and so is `reliability_decimals` if there are reliabilities.
  Use
  [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
  first, then `tab$R`, `tab$decimals`, `tab$diagonal` and
  `tab$diagonal_decimals`.
- Breaking: values outside -1 to 1 are an error in every function.
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  answered `inconsistent` before, at the tier `precheck`, which no
  longer exists. `detail` is no longer part of its result.
- Breaking: triangles that differ by more than 1e-8 are an error.
  Differences up to 1e-4 were averaged before, with a warning.
- Every correlation of exactly 0 gives a warning, because it may stand
  for a blank or non-significant cell. Before, only an unusual number of
  zeros did. Zeros are common: 38% of the MetaBUS tables have at least
  one, so this warning alone says little.
- [`check_corr_input()`](https://ianhussey.github.io/port/reference/check_corr_input.md)
  has the new problems `not_numeric` and `one_sided`. `range` is now an
  error. `false_digits` and `typed_decimals` moved to
  [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md).
- `decimals` or `delta` as a matrix with the same number in every cell
  gives exactly the same result as one number.
- A value beyond 1 only by floating-point noise, as
  [`cor()`](https://rdrr.io/r/stats/cor.html) can return for
  proportional columns, no longer makes a table `inconsistent` with
  `delta = 0`.
- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  also names the uncorrected variables if their reliability is given as
  1, not only on the diagonal.
- The Shiny app reads files with
  [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md).
  It accepts significance symbols, and shows what was changed.

## port 0.18.0

- Tables given as text: digits that Excel adds to stored values
  (0.28999999999999998 for .29) are rounded away (to 15 significant
  digits) before the decimals are counted, with a warning. This includes
  reliabilities on the diagonal. port counted 17 decimals before, and
  called some valid tables `inconsistent`.
- Breaking: `decimals` and `reliability_decimals` above 15 stop with an
  error. No article prints that many. Such numbers come from code that
  counts the digits of stored values. `reliability_decimals = Inf` still
  means exact.
- Values between 2 and 3, such as 2.12, now stop with an error in all
  functions that test a table. The text of some PDFs has a 2 in place of
  a minus sign (2.12 for -.12), and
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  answered `inconsistent`.
- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  says that the cell or variable it names is the wrong one only if there
  is no further error. With several errors it can name a correct cell:
  after two flipped signs, the verdict `cell` did so in 13 of 98
  simulated tables. The verdicts themselves have not changed. The
  printed caution now lists the same harmless causes as
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  names scales that share items as a possible cause of every matrix that
  is invalid only after the correction. The help page explains this, and
  says how many real errors the allowance for sampling error can hide.
- The README describes false precision from Excel as a known failure
  case.

## port 0.17.0

- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md),
  [`disattenuate()`](https://ianhussey.github.io/port/reference/disattenuate.md)
  and
  [`check_corr_input()`](https://ianhussey.github.io/port/reference/check_corr_input.md)
  can take the reliabilities from the diagonal of the table, where many
  articles print them: `reliability = "diagonal"`. Variables with a 1 or
  an empty cell there, such as age, are not corrected. Some tables print
  the square root of the average variance extracted on the diagonal
  instead. port cannot tell the two apart, so check the note under the
  table.
- The error for a diagonal that is not 1 mentions this option if the
  values look like reliabilities.
- The Shiny app has a new tab that tests the corrected correlations if
  the diagonal of the file holds reliabilities. It no longer drops them.
- All functions that test a table now accept `decimals` (or `delta`) as
  a matrix with one number per cell, for tables that mix two and three
  decimals. New for
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  and its batch version,
  [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md),
  [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  and
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md).
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  also accepts such results of
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
- `reliability_decimals` can be one number per variable.
- Fixed:
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  accepted a matrix of `decimals` although it was not documented, and
  then used the wrong rounding ranges for the critical reliability. The
  verdict itself was right.
- All functions that test a table read it as it is printed: one triangle
  is enough, an empty diagonal means 1, and the values can be text, with
  significance stars, typographic minus signs, dashes for empty cells,
  and the variable names in the first column. Text keeps trailing zeros,
  so `decimals` can be left out and is counted in each cell. The same
  holds for reliabilities given as text on the diagonal.
- [`check_corr_psd_batch()`](https://ianhussey.github.io/port/reference/check_corr_psd_batch.md)
  and
  [`localize_psd_fault_batch()`](https://ianhussey.github.io/port/reference/localize_psd_fault_batch.md)
  accept `decimals`, `delta` and `rounding` per table, as a vector or
  list.
- Results name the variables if the table has names: in the printed
  output, in warnings and errors, in
  [`certificate()`](https://ianhussey.github.io/port/reference/certificate.md),
  and in the new columns `var_i`, `var_j` (and `var_k`) of
  [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md)
  and
  [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md).
  [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  accepts names in `cells`, and
  [`disattenuate()`](https://ianhussey.github.io/port/reference/disattenuate.md)
  keeps them.
- [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md),
  [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md),
  [`check_witness()`](https://ianhussey.github.io/port/reference/check_witness.md),
  [`excusable_delta()`](https://ianhussey.github.io/port/reference/excusable_delta.md)
  and
  [`disattenuate()`](https://ianhussey.github.io/port/reference/disattenuate.md)
  give the same warning about signs of typing errors as
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  has the argument `rounding`, for the correlations and the
  reliabilities. The app uses it too.
- Fixed:
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  repeated the warning about typing errors for every variable.
- Breaking:
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  stops if it gets `decimals`, `delta` or `rounding` together with the
  result of a check. It ignored them before.
- Breaking:
  [`check_witness()`](https://ianhussey.github.io/port/reference/check_witness.md)
  returns a `verdict` (`"inconsistent"` or `"undecided"`) instead of the
  column `inconsistent`.

## port 0.16.0

- New function
  [`check_corr_input()`](https://ianhussey.github.io/port/reference/check_corr_input.md)
  lists signs that a table was typed or read wrongly, also when the
  table is still possible: mixed precision, more decimals than declared,
  a missing decimal point (35 for .35), correlations beyond 1, many
  exact zeros but few values near zero (blank or non-significant cells
  entered as 0), correlations of exactly 1 or -1, two variables with the
  same correlations, rows or named reliabilities in another order than
  the columns, triangles that differ, a diagonal that is not 1, and many
  missing cells. Given text instead of numbers, it also finds values
  typed with fewer decimals (.5 among .35 and .20).
- [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  and
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  run the same checks and list what they find in one warning. The
  verdict does not change. At most 0.4% of 18,000 simulated correct
  tables gave a warning. The warning has the class `corr_input_warning`.
- These now stop with an error instead of giving a verdict: whole
  numbers of 2 or more, in all functions that test a table, and rows or
  named reliabilities in another order than the columns, in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  and
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md).
  Reliabilities in another order were used for the wrong variables
  before.
- The warning for tables printed to fewer decimals than declared now
  also covers tables in which only some cells were.
- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  warns if one variable is almost fully predicted by the others, as a
  total score is by its subscales. Their errors are shared, so the
  correction does not hold.
- The caution printed with `inconsistent` also names combined samples,
  partial correlations, corrections for range restriction, and zeros
  entered for non-significant values.
- A `delta` of 0.5 or more gives a warning, and the error for different
  triangles says how many cells differ.
- The Shiny app lists the same signs above the verdict, keeps the zeros
  of `.csv` files, says so if the diagonal was not 1, and refuses rows
  in another order than the columns.

## port 0.15.0

- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  is fast again for large tables. A table of 60 variables takes about
  0.4 seconds instead of 78, and one of 80 about 1.3 seconds instead of
  6 minutes. Since 0.11.0 it had called the interior-point solver up to
  15 times, even for clear cases. The critical reliability now comes
  from a single search, and a quicker method settles the clear cases.
  Verdicts are the same, and critical reliabilities agree to within
  .0001.

## port 0.14.0

- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md),
  [`localize_psd_fault_batch()`](https://ianhussey.github.io/port/reference/localize_psd_fault_batch.md),
  [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md)
  and
  [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  have a new `rounding` argument, for tables whose values were truncated
  or always rounded down or up. Before, only
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
  its batch version and
  [`check_witness()`](https://ianhussey.github.io/port/reference/check_witness.md)
  had it, and
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  refused such results.
- The Shiny app now uses the chosen rounding rule everywhere. It reached
  only the main verdict: localization, cell intervals and triples always
  assumed rounding to the nearest. Some tables that are impossible only
  under truncation were therefore called inconsistent, while the
  localizer found nothing wrong.
- When a table is inconsistent under the chosen rule but not under
  ordinary rounding, the localizer’s printout says so.
- [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  also returns `box_lo` and `box_hi`, the range of values that round to
  the reported one.

## port 0.13.0

- Breaking change: the functions that test a table no longer assume two
  decimals. State how many decimal places the correlations were printed
  with, for example `check_corr_psd(R, decimals = 2)`. R drops trailing
  zeros (.50 becomes 0.5), so port cannot tell, and a table printed to
  one decimal but tested at two is often flagged although it is valid. A
  call without `decimals` stops with an error that explains this. As
  before, `delta` can be given instead where a function has it.
  - Affected:
    [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
    [`check_corr_psd_batch()`](https://ianhussey.github.io/port/reference/check_corr_psd_batch.md),
    [`check_witness()`](https://ianhussey.github.io/port/reference/check_witness.md),
    [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md),
    [`localize_psd_fault_batch()`](https://ianhussey.github.io/port/reference/localize_psd_fault_batch.md),
    [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md),
    [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
    and
    [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md).
    [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
    does not need it for the result of
    [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
  - [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
    also requires `reliability_decimals` when `reliability` is given.
  - The `perturb_*()` functions keep their default of two decimals.

## port 0.12.0

- port no longer uses Rcsdp. The SDP fallback of
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  now runs on port’s own interior-point solver, which the localizer got
  in 0.11.0, so every installation has it. Tables that were left
  `undecided` without Rcsdp are now usually settled.
  - It gives the same verdict as Rcsdp for all 1,458 non-PSD MetaBUS
    tables with known decimals, none undecided. Of 540 simulated tables
    at or near the boundary, it settles 2 that Rcsdp left open and
    agrees on the rest.
  - The `sdp` and `boundary_tol` arguments work as before. As before,
    the solver only proposes, and port’s rigorous checks decide.

## port 0.11.0

- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  can now allow for sampling error. Give it the sample size `n` (and, if
  known, the number of `items` per scale). If the corrected matrix is
  invalid, it simulates samples of that size from the nearest valid
  population. The new verdict `within sampling error` means that at
  least 1% of them (`sampling_level`) look as bad as the reported table.
  Without `n`, results are as before.
- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  and
  [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  are much faster: under a second instead of 10 to 77 seconds for 22
  test tables of 10 and 20 variables, with the same verdicts. They now
  use a small interior-point solver written in R, without new
  dependencies. Its answers are accepted only after the same rigorous
  checks as before.
- `best_lambda_min` in the localizer’s severity is now accurate. The old
  search stopped early and gave slightly too negative values, by up to
  .003 in those tables.
- The critical reliability in
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  uses the same solver and is slightly sharper.

## port 0.10.0

Fixes for valid tables that were flagged, and the parts of [PR
1](https://github.com/ianhussey/port/pull/1) by Lukas Jung that were not
in port yet.

- [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  now lets the other cells vary within rounding by default
  (`hold = "box"`). The old default, `"points"`, treats the printed
  values as exact, and called about half of valid tables with a
  composite impossible to complete. It is slower; `hold = "points"` is
  still available for exact values.
- [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  has a new status, `undecided`. A search that settled nothing was
  reported as `empty`.
- [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  and
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  warn when every reported value fits fewer decimals than declared. A
  table printed to one decimal but tested at the default of two is often
  flagged although it is valid.
- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  now says, in its help page and printout, that it does not allow for
  sampling error. With highly correlated constructs and small samples, a
  sound study can be `inconsistent`.
- [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md)
  no longer flags valid triples that lie exactly on the boundary (from
  PR 1).
- Variables printed at a correlation of exactly 1 or -1 are merged
  before the search, so tables with truncated values that contain them
  get a certified verdict instead of `undecided` (from PR 1).
- New
  [`check_witness()`](https://ianhussey.github.io/port/reference/check_witness.md)
  checks a given witness vector against a table, without any search
  (from PR 1).
- [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md),
  [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  and
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  refuse invalid `decimals` and `delta`, such as `decimals = 1.5` or
  `delta = -1` (from PR 1).

## port 0.9.0

- [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  has a simpler model for how constructs relate, and new defaults. This
  is a breaking change: the argument `w` is gone, and the same seed
  gives different tables than before.
  - The construct correlations are now
    `Phi = rho_j * J + (1 - rho_j) * R_onion`, with `J` all ones.
    `rho_j` is the construct correlation to expect in table j, so `rho`
    can be read directly as the typical construct correlation. Before,
    `rho` and `w` traded off against each other and neither could be
    estimated well.
  - New defaults: `m = 3.6`, `mu = .56`, `phi = 2.1`, `pi_rev = .06`,
    `rho = .15`, `s_rho = .55`, `s_mu = .33`.
  - The recalibration also fixes two problems in how the old defaults
    were found. Simulated tables are now rounded like the published ones
    before they are compared with them (a printed .00 is not negative).
    And the search no longer stops early: all simulated tables used to
    share one random number stream, which made the fit measure jump
    between neighbouring parameter values.
- The simulations in `simulations/` were re-run with the new generator.
  The pairwise-deletion simulation (03) now also covers whole scales and
  whole waves missing. Cutoffs are now judged by how often they flag
  valid tables. For rounding, −3.5δ stands. For pairwise deletion plus
  rounding, −(1.5σ√p + 3.5δ) replaces −(2σ√p + 3.5δ), which was stricter
  than needed.

## port 0.8.0

- [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  can now prove inconsistency without a solver where it needed Rcsdp
  before. When the rounding box and the PSD cone do not meet,
  alternating projections converge to the closest pair of points, and
  the gap between them gives a witness, which is accepted only if it
  passes the same rigorous bound as before. All 871 inconsistent MetaBUS
  tables are certified without Rcsdp (previously 863). The tier is
  `pocs`.
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md),
  [`excusable_delta()`](https://ianhussey.github.io/port/reference/excusable_delta.md),
  `implied_interval(hold = "box")` and
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  use it too. Rcsdp stays optional; it still helps with tables that fit
  only a singular or nearly singular matrix.
- [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  now runs the alternating-projection search before calling a table
  presumed (uncertified) `consistent`, so fewer results are uncertified.
- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  is now exact about the rounding of the reliabilities. It treated each
  corrected correlation’s interval separately, although all the cells of
  a variable share one reliability, and so called some impossible tables
  `consistent` (11 of 1,500 simulated tables; none the other way round).
  The corrected matrix is valid only if the observed matrix with the
  reliabilities on its diagonal is, and there the upper ends of the
  reliabilities are always the most favorable. A corrected correlation
  of exactly 1 is no longer called impossible because of floating-point
  error.
- [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  and its variants warn when they raise a sample size you supplied to
  `p + 10`.

## port 0.7.0

- `implied_interval(hold = "points")` could report a `feasible` interval
  for a cell when no value of that cell makes the matrix valid, because
  it did not check that the other cells are consistent among themselves.
  Such cells now have status `empty`. Exactly singular complements (for
  example a composite with its parts) are handled instead of being
  called `empty`. `hold = "box"` was not affected.
- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  has a new verdict, `cell_ambiguous`: two or more cells (other than the
  three of one triangle) could each resolve the violation alone. All are
  listed, smallest required edit first. These tables were previously
  reported as `diffuse`, “no small explanation”, which was wrong.
- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  now finds the smallest set of cells to correct in tables of seven or
  more variables. The search used to commit to cell (1, 2) when no
  single cell sufficed, so it could miss a two-cell repair or report a
  needlessly large one. It now tries sets of growing size, ruling out
  most of them with the certificates of the sets already refuted.
  `sparse_support$minimal` says whether every smaller set was refuted.

## port 0.6.1

- New hex logo: a brass porthole in a ship’s white superstructure, above
  a navy hull with a red waterline. It is drawn in code by
  `man/figures/logo.R` (following Lukas Jung’s hex-logo conventions:
  standard 21-unit border, `logo.png` at 240 px wide plus a print-size
  `logo-large.png` kept out of the build). The old `logo.html` source is
  removed, and the pkgdown site gets favicons made from the logo
  (`pkgdown/favicon/`).

## port 0.6.0

API consistency review. These are breaking changes, with no deprecated
aliases.

- Class names now share the `corr_` prefix:
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  returns a `corr_psd_fault` (was `psd_fault`) and
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  returns a `corr_disattenuation_check` (was `disattenuation_check`).
- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md):
  the field `localization_verdict` is now `verdict`, as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
  The unused `tol` argument is removed.
  [`localize_psd_fault_batch()`](https://ianhussey.github.io/port/reference/localize_psd_fault_batch.md)
  names its column `verdict` and gains `on_error = c("row", "stop")`.
- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md),
  [`disattenuate()`](https://ianhussey.github.io/port/reference/disattenuate.md)
  and
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  now accept matrices with missing (`NA`) cells, as
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  does: a missing cell is free in \[-1, 1\]. Previously the localizer
  refused any check object with missing cells.
- [`fault_evidence()`](https://ianhussey.github.io/port/reference/fault_evidence.md)
  is now an S3 generic and gives a clear error for anything other than a
  `corr_psd_fault`.
- Generators:
  [`gen_clustered_high_loadings()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  now defaults to `n = NULL` (the population matrix), like
  [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md);
  pass `n = "metabus"` for the old behavior.
  [`gen_clustered_composite()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  passes `...` on to
  [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md).
  [`gen_onion()`](https://ianhussey.github.io/port/reference/gen_onion.md)
  gains `seed`.
- With `details = TRUE`,
  [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md),
  [`gen_clustered_composite()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  and
  [`gen_model_error()`](https://ianhussey.github.io/port/reference/gen_model_error.md)
  return a `corr_draw` object that records which generator made it, with
  a compact [`print()`](https://rdrr.io/r/base/print.html) method.
- All print methods take `digits` (default 3).

## port 0.5.0

- New perturbation functions for simulations of detection power. Each
  takes a (rounded) correlation matrix and returns the changed matrix
  with a record of every changed cell and the smallest eigenvalue before
  and after.
  - Transcription errors:
    [`perturb_sign_flip()`](https://ianhussey.github.io/port/reference/perturb_transcription.md),
    [`perturb_reverse_variable()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
    (a negative control: it stays positive semidefinite),
    [`perturb_decimal_shift()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
    (.07 to .7 and back, for single cells or a whole column),
    [`perturb_digit_transpose()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
    (.38 to .83),
    [`perturb_shift_cells()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
    (a row shifted so the diagonal moves in, or a gap opens),
    [`perturb_swap_columns()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
    and
    [`perturb_fill_order()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
    (the lower triangle read by rows but filled by columns).
  - Questionable research practices:
    [`perturb_p_hack()`](https://ianhussey.github.io/port/reference/perturb_qrp.md)
    makes `k` non-significant correlations significant, with p-values
    spread over a range (default .01 to .04) after rounding.
    [`perturb_mediation()`](https://ianhussey.github.io/port/reference/perturb_qrp.md)
    makes a mediation model’s indirect effect significant (Sobel test),
    optionally with full mediation, by the smallest change to its three
    correlations.
  - Fabrication:
    [`perturb_fabricate()`](https://ianhussey.github.io/port/reference/perturb_qrp.md)
    invents values from a normal, Fisher-z normal, uniform or
    user-supplied distribution, without regard to positive
    semidefiniteness, for the whole table, `k` variables or `k` cells.

## port 0.4.0

- [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  has a new `mean_r` argument: it draws a table conditional on its
  population mean correlation, which it hits exactly, as
  [`fungible::Ravgr()`](https://rdrr.io/pkg/fungible/man/Ravgr.html)
  does, while the spread, negatives, clustering and eigenvalues follow
  the calibrated generator’s own relationship with the mean. Targets
  outside the central 98% of the generator’s tables of that size give a
  warning (outside the calibrated region). `details = TRUE` also returns
  the achieved mean, the table-level levels’ distance from their
  calibrated centers and the target’s percentile. The “Generating
  realistic correlation matrices” article compares it with `Ravgr()` on
  held-out MetaBUS tables at the same means. Draws without `mean_r` are
  unchanged.
- [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  has new defaults (`m = 4.5`, `mu = .57`, `phi = 2.8`, `pi_rev = .08`,
  `rho = .56`, `w = .73`, `s_rho = .54`, `s_mu = .28`; previously 5,
  .55, 2.6, .09, .56, .69, 1.01, .12). The calibration now uses a locked
  train/test split of the port-consistent MetaBUS tables by article
  (70/30, stratified by table size): all values are tuned on the
  training articles, and the held-out articles are used once, to test
  them. Draws with the default arguments differ from earlier versions;
  pass the old values explicitly to reproduce them.
  [`gen_clustered_high_loadings()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  and
  [`gen_clustered_composite()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  inherit the new defaults.

## port 0.3.0

- New
  [`gen_model_error()`](https://ianhussey.github.io/port/reference/gen_model_error.md):
  adds model error, at a target RMSEA and/or CFI, to a
  `gen_clustered(details = TRUE)` draw. It builds the factor model from
  the draw’s loadings and Φ with
  [`fungible::simFA()`](https://rdrr.io/pkg/fungible/man/simFA.html) and
  adds minor-factor error with
  [`fungible::noisemaker()`](https://rdrr.io/pkg/fungible/man/noisemaker.html)
  (Tucker–Koopman–Linn, Cudeck–Browne or Wu–Browne), optionally followed
  by sampling error. fungible is a new suggested package; examples and
  tests are skipped when it is not installed.
- The “Generating realistic correlation matrices” article and the
  reference index describe the new function.
- `TODO.md` notes a possible “distance to the PSD boundary” stress knob
  for the rounding and power papers.

## port 0.2.2

Further CRAN preparation, checked against the common reasons CRAN gives
for rejecting new submissions. No changes to results.

- DESCRIPTION: the author also has the copyright-holder role (`cph`),
  and the Description cites the methods behind the optional solver
  (Hladik 2018) and the onion generator (Lewandowski, Kurowicka &
  Joe 2009) and names the suggested package ‘Rcsdp’ in single quotes.
- The vignette restores the user’s
  [`options()`](https://rdrr.io/r/base/options.html) when it finishes,
  and its closing note now mentions the optional ‘Rcsdp’ fallback.
- `man/figures/logo.html` is excluded from the build.
- The Description no longer puts single quotes around ordinary words
  (CRAN reserves them for software names), and ‘parallel’, used in one
  test, is listed in Suggests.
- Checked without the suggested packages installed (CRAN’s “noSuggests”
  check): examples, tests and the vignette pass.
- `cran-comments.md` notes that five DOI links in the README return 403
  to automated checkers but work in a browser.

## port 0.2.1

Preparation for CRAN submission. No changes to results.

- `R CMD check --as-cran` passes with no errors, warnings or notes apart
  from those caused by the check machine. `CITATION.cff` is now excluded
  from the build (it caused a note), and `citation("port")` comes from a
  new `inst/CITATION`.
- DESCRIPTION: the author’s ORCID is added, and the description mentions
  the generators.
- The package help page
  ([`?port`](https://ianhussey.github.io/port/reference/port-package.md))
  points to the main functions for each task and to the website.
- Articles use US spelling, matching `Language: en-US`, and new
  technical words and names are in `inst/WORDLIST`.
- `cran-comments.md` updated for this version.

## port 0.2.0

This release adds an optional SDP fallback that resolves matrices the
solver-free tiers left undecided, a `boundary` verdict for tables that
fit only a singular matrix, support for missing cells in
[`excusable_delta()`](https://ianhussey.github.io/port/reference/excusable_delta.md),
generators of realistic correlation matrices, and a documentation
website.

### Documentation website

- New pkgdown site at <https://ianhussey.github.io/port/>, with
  articles:
  - “Getting started: testing correlation matrices” (the package
    vignette, retitled).
  - “Why rounded tables need a weak-PSD test”: rounding moves the
    smallest eigenvalue by about ±1δ, and a strict PSD check raises
    false alarms on near-singular tables that port never flags.
  - “Generating realistic correlation matrices”:
    [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
    and the defaults of popular generators (onion/LKJ,
    clusterGeneration, fungible’s `simFA()` and `Ravgr()`) compared with
    the port-consistent MetaBUS tables.
  - “Diagnosing an inconsistent table”:
    [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
    and its helpers on four real published tables.

### Generators for realistic correlation matrices

- New
  [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md):
  simulates published-style correlation matrices from a hierarchical
  clustered-constructs model (correlated constructs, Beta loadings,
  reverse-keyed variables, table-level construct-correlation and loading
  levels, optional Wishart sampling error), with defaults calibrated on
  the port-consistent MetaBUS tables. Previously in the simulation
  scripts.
- New stress-test variants
  [`gen_clustered_high_loadings()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  and
  [`gen_clustered_composite()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  (a total score next to its subscales, so the matrix is singular).
- New
  [`gen_onion()`](https://ianhussey.github.io/port/reference/gen_onion.md):
  LKJ correlation matrices by the onion method, with draws identical to
  `clusterGeneration::genPositiveDefMat(covMethod = "onion")` without
  depending on that package.
- The generators take `seed` and `details`. `details = TRUE` returns,
  along with the matrix, the population matrix, n, the seed and random
  number state, K, construct membership, loadings, Φ and the table-level
  ρⱼ and μⱼ, as Waller’s generators in fungible do. With the defaults,
  the draws and the random number stream are unchanged, so existing
  seeded simulations reproduce exactly.

### Robustness fixes from an input and edge-case audit

- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  no longer errors on 2 x 2 matrices (leave-one-out of a 2 x 2 left a 1
  x 1 matrix).
- Matrices with missing cells: `NaN` and `Inf` are now rejected instead
  of being treated as missing, and small asymmetries are symmetrized
  with a warning (as for complete matrices) instead of being passed on
  unsymmetrized.
- [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  rejects cell indices outside `1..p`;
  [`excusable_delta()`](https://ianhussey.github.io/port/reference/excusable_delta.md)
  rejects a non-positive `tol`.
- The sparse-correction search comment now describes what the greedy
  step actually does.
- New tests for print methods, the path without Rcsdp, and the
  heterogeneous precheck; line coverage is about 90%.

### Fixes for missing cells and near-boundary severity

- [`excusable_delta()`](https://ianhussey.github.io/port/reference/excusable_delta.md)
  now accepts missing (`NA`) cells, treated as free in `[-1, 1]` as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
- [`excusable_delta()`](https://ianhussey.github.io/port/reference/excusable_delta.md)
  and the severity in
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  no longer count a widening as too small when the cheap tiers merely
  failed to decide it. Only a certified inconsistency counts, and the
  box feasibility oracle now uses the SDP fallback when Rcsdp is
  installed. Previously a consistent matrix could get
  `excusable_delta(R) > delta` (MetaBUS JVB-50-2-291: 1.004 delta, now
  0.998 delta). `excusable_delta(R) > delta` now agrees with
  `check_corr_psd(R, delta = delta)` returning `inconsistent`.
- The SDP fallback in internal oracles can be switched off with
  `options(port.sdp = "never")`.
- [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md)
  accepts `NA` cells (triples containing one are never flagged).
- [`check_corr_psd_batch()`](https://ianhussey.github.io/port/reference/check_corr_psd_batch.md)
  gains `rounding`, passed through to
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
- [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  gives a clear error for a malformed `cells` argument.

### SDP fallback tier and boundary verdict

- [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  and
  [`check_corr_psd_batch()`](https://ianhussey.github.io/port/reference/check_corr_psd_batch.md)
  gain `sdp = c("fallback", "never", "always")`. When port’s own tiers
  leave a matrix `undecided` (or consistent but uncertified) and the
  suggested package Rcsdp is installed, a semidefinite program for the
  attainable minimum eigenvalue `t*` (Jaulin & Henrion 2005;
  Hladík 2018) is solved. The solver only proposes: its dual eigenvector
  or matrix `Z = WW'` must pass port’s floating-point-safe witness bound
  to give `inconsistent`, and its primal matrix must pass box clipping
  and Rump verification to give `consistent`. Results keep the
  guarantees of 0.1.0; the new tier only makes the method more complete.
  On the 9 MetaBUS matrices that 0.1.0 left undecided it returns 8
  certified inconsistent and 1 certified consistent.
- New matrix witnesses (`Z = WW'`, rank \> 1) with a rigorous
  floating-point bound, used when the solver’s dual is not rank one.
- New `boundary` flag: when the SDP tier shows rigorously that `t*` lies
  within `boundary_tol` (default `1e-8`) of zero but neither side can be
  certified, the verdict is `consistent` with `boundary = TRUE` and a
  note that consistency relies on a singular or near-singular fit.
  Results also carry `bracket`, `t_hat`, and `witness_matrix`;
  [`certificate()`](https://ianhussey.github.io/port/reference/certificate.md)
  returns them, the print method shows them, and the batch tibble gains
  `boundary` and `t_hat` columns.

## port 0.1.0

First release.

`port` decides whether a reported, rounded Pearson correlation matrix is
consistent with any positive semidefinite (PSD) matrix inside its
rounding box, and grades and localizes the violation when it is not.

### Core check

- [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  returns a rounding-box verdict of `inconsistent`, `consistent`, or
  `undecided`, backed by a floating-point-safe witness bound
  (Higham 2002) on the inconsistency side and a Rump-verified in-box PSD
  matrix (Rump 2006) on the consistency side, with no dependency on an
  external SDP solver.
- Every result carries a `certified` flag, and
  [`certificate()`](https://ianhussey.github.io/port/reference/certificate.md)
  extracts the witness vector.
- Supports asymmetric rounding rules
  (`rounding = "truncate"/"floor"/"ceiling"`), per-cell precision via a
  `decimals`/`delta` matrix, and missing (`NA`) cells freed to
  `[-1, 1]`.
- [`check_corr_psd_batch()`](https://ianhussey.github.io/port/reference/check_corr_psd_batch.md)
  screens a list of matrices into a tidy tibble, including the
  off-diagonal correlation summary (`r_min`, `r_max`, `r_mean`, `r_sd`).

### Severity and localization

- [`excusable_delta()`](https://ianhussey.github.io/port/reference/excusable_delta.md)
  folds the verdict and its severity into one number in precision units.
- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  classifies where the fault sits (`cell`, `cell_tentative`, `triad`,
  `variable`, `joint`, `diffuse`, or `none`) and separates benign
  structural causes from substantive violations;
  [`localize_psd_fault_batch()`](https://ianhussey.github.io/port/reference/localize_psd_fault_batch.md)
  runs it over a list.
- [`fault_evidence()`](https://ianhussey.github.io/port/reference/fault_evidence.md)
  exposes the raw box-aware evidence,
  [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md)
  the standalone triple scan, and
  [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  the interval a cell (including a missing one) could occupy.

### Disattenuation

- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  checks reliability-corrected construct matrices, adding a
  `consistent but implausible` level, and reports the critical
  reliability when reliabilities are unreported;
  [`disattenuate()`](https://ianhussey.github.io/port/reference/disattenuate.md)
  applies the Spearman correction.
