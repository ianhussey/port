# Localize the fault in an inconsistent-given-rounding correlation matrix

When
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
reports `inconsistent`, this runs a box-aware fault-localization layer
to support semi-automated inference about WHERE the non-PSDness comes
from and HOW SEVERE it is. Non-PSD is a global property, so a unique
culprit is generally under-identified; the tool reports an honest
localization class and never manufactures a unique culprit when the
evidence only supports a set.

## Usage

``` r
localize_psd_fault(
  x,
  decimals = NULL,
  delta = NULL,
  verify = TRUE,
  sparse_k = 3L,
  rounding = c("nearest", "truncate", "floor", "ceiling")
)
```

## Arguments

- x:

  A `corr_psd_check` object, or a correlation table as for
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).

- decimals, delta:

  Rounding precision, one of which is required when `x` is a matrix: one
  number, or a matrix with one per cell (as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)).
  A `corr_psd_check` object already has it, so giving it again is an
  error.

- verify:

  If `TRUE` (default), certify inconsistency sub-claims with the
  witness + Rump machinery rather than trusting the search.

- sparse_k:

  Maximum cardinality for the sparse-support / joint search.

- rounding:

  The rule that produced the reported values, as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
  Used when `x` is a matrix; a `corr_psd_check` object already has it.

## Value

An S3 `corr_psd_fault` object, in which `delta` is half the rounding
step (the largest one if the cells differ, and `mixed` is then `TRUE`)
and `vars` holds the variable names, if the table has any; see the print
method and
[`fault_evidence()`](https://ianhussey.github.io/port/reference/fault_evidence.md).

## Details

All feasibility computations respect the rounding BOX, never point
values: `X_ii = 1`; for cells not being interrogated, `X_ij` in
`[R_ij - delta, R_ij + delta]` intersected with `[-1, 1]`; `X`
symmetric. For truncated or always rounded down or up values the range
runs to one side instead, as in
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).

## Evidence (all box-aware)

- A. per-cell interval / sole culprit:

  for each cell, the interval it could take given the others within
  rounding; a nonempty interval marks a sole-culprit candidate with a
  `required_edit` beyond rounding.

- B. inconsistent triples:

  triples whose 3x3 box-max determinant is provably negative (sound
  interval bound; no solver).

- C. leave-one-out:

  variables whose removal restores feasibility.

- D. sparse correction / severity:

  smallest set of cells whose joint correction restores feasibility,
  plus severity measures.

- R^2 localizer:

  per-variable squared multiple correlation (van Tilburg & van Tilburg
  2023): variables the regression-residual witness direction rigorously
  flags as over-determined (`R^2 > 1`), conditional on the complementary
  submatrix being PD. A variable-level voter, not an arbiter.

## Structural cause and plausibility

Every inconsistent result also carries a `structural` diagnosis that
separates a benign near-boundary rank-deficiency (composite+subscores, a
full set of category dummies) from a substantive over-the-boundary
violation, using the severity relative to the rounding step and the
pattern of the near-dependency direction (van Tilburg & van Tilburg
2023; Lorenzo-Seva & Ferrando 2021). For a `consistent` matrix the
result reports a `plausibility` gradient: the per-variable
reported-point `R^2` and its closest approach to the 100% ceiling.

## Localization verdicts

Every class assumes the smallest number of errors that explains the
table. If there are more, the cells named can be correct. In simulated
tables of 10 variables, the verdict `cell` was always right after one
flipped sign. It named a correct cell in 13 of 98 tables after two
flipped signs, and in 20 of 27 after two columns were swapped in part of
the table. Compare the whole table with its source, not only the cells
named.

`cell` (a single cell, methods converge), `cell_tentative` (single cell,
partial corroboration), `triad` (three cells of one inconsistent
triangle; any one edit resolves it – not separable), `cell_ambiguous`
(two or more cells, not one triangle, could each resolve it alone; all
are listed, smallest required edit first), `variable` (one variable's
removal restores feasibility), `joint` (\>= 2 cells needed, no single
cell suffices), `diffuse` (no small explanation), or `none` (matrix was
consistent given rounding).

## Rigor

Inconsistency-type sub-claims are sound: inconsistent-triple flags use
the interval bound; "freeing a cell alone cannot restore PSD" and
"removal still inconsistent" are, when `verify = TRUE`, confirmed by the
base package's witness + Rump machinery, not a solver status.
Feasibility-type claims exhibit a Rump-verified witnessing matrix. With
`verify = FALSE`, affected claims are labelled search-based.

## See also

[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
[`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md)

## Examples

``` r
R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
localize_psd_fault(R, decimals = 2)
#> <corr_psd_fault>
#>   Inconsistent given rounding (delta = 0.005).
#>   Verdict: TRIAD - If only one value is wrong, it is one of these three cells (a triangle) 
#>     cells: (1,2), (1,3), (2,3) 
#>   With more errors than that, the cells or variable named here can be
#>   correct and the wrong ones elsewhere. Compare the whole table with its source.
#>   Structural: Substantive: no correlation matrix lies within rounding of the reported values (smallest correction is ~79x the rounding step), so it is not explained by rounding of a structural dependency. 
#>   Severity: largest single edit needed 0.395 (egregious, rounding cannot excuse it; delta = 0.005);
#>             total mass (Frobenius) 0.684; best achievable lambda_min -0.79.
#>   Excusable only by mis-reporting beyond +-0.4 per entry -- no conventional rounding precision could excuse it.
#>   Caution: rule out legitimate generators of non-PSD reported matrices
#>   first -- pairwise deletion (per-cell n), combined samples, meta-analytic
#>   assembly, polychoric or partial correlations, corrections for unreliability
#>   or range restriction, and zeros entered for non-significant values.
#>   (The required correction here is ~79x the rounding step, which those
#>   rarely produce.)
#>   - Not separable: any one of the three edits would resolve the violation. 
#>   - R^2 localizer: variable(s) {1, 2, 3} are over-determined by the others (R^2 > 100%) -- conditional on the other cells being correct. 
```
