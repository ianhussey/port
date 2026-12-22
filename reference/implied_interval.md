# Implied interval for a correlation cell (and single-cell imputation)

Compute the interval a correlation cell could occupy for the matrix to
be a valid (PSD) correlation matrix, given the other cells. Two uses:
interrogating a *reported* cell (how far outside its rounding box it
would have to move), and imputing a genuinely *missing* (`NA`) cell (the
interval it must have occupied – van Tilburg & van Tilburg 2023, Use 3).

## Usage

``` r
implied_interval(
  R,
  cells = NULL,
  decimals = NULL,
  delta = NULL,
  hold = c("box", "points"),
  verify = TRUE,
  rounding = c("nearest", "truncate", "floor", "ceiling")
)
```

## Arguments

- R:

  A correlation table, as numbers or text, as for
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
  Up to one off-diagonal entry per interrogated cell may be `NA`
  (missing); all other off-diagonals must be finite.

- cells:

  Optional 2-column matrix (or length-2 vector) of `(i, j)` cells to
  interrogate, by position or by variable name. Defaults to the `NA`
  off-diagonal cell(s) if any.

- decimals, delta:

  Rounding precision, one number or a matrix with one per cell (as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)),
  one of which is required unless `R` is text. Used for the
  `required_edit` of reported cells and for the box path.

- hold:

  `"box"` (default) lets the other cells take any value that rounds to
  the reported one. `"points"` holds them at their reported values: a
  fast closed form and the cleanest partial-correlation reading, but the
  reported values are treated as exact. A valid table is often not PSD
  as printed (for example when it contains a composite and its parts),
  and `"points"` then returns `"empty"` or a needless correction. Use it
  only for exact values.

- verify:

  Passed to the box oracle when `hold = "box"`.

- rounding:

  The rule that produced the reported values, as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).

## Value

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with
columns `i`, `j`, `reported`, `lo`, `hi`, `box_lo` and `box_hi` (the
values that round to the reported one), `required_edit` (signed distance
from that range to `[lo, hi]`; these three are `NA` for missing cells),
`hold`, and `status`: `"feasible"`; `"empty"` when no value of the cell
makes the matrix PSD given the other cells (for example because they are
inconsistent among themselves); or `"undecided"` when the search settled
neither (only with `hold = "box"`, within numerical resolution of the
boundary; rare). `var_i` and `var_j` are the variable names, `NA` for a
table without names.

## See also

[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)

## Examples

``` r
R <- matrix(c(1, 0.5, 0.5, 0.82,
              0.5, 1, 0.5, 0.82,
              0.5, 0.5, 1, 0.82,
              0.82, 0.82, 0.82, 1), 4, 4)
R[1, 4] <- R[4, 1] <- NA           # pretend this correlation was unreported
implied_interval(R, decimals = 2)
#> # A tibble: 1 × 12
#>       i     j reported    lo    hi box_lo box_hi required_edit hold  status  
#>   <int> <int>    <dbl> <dbl> <dbl>  <dbl>  <dbl>         <dbl> <chr> <chr>   
#> 1     1     4       NA 0.255 0.825     NA     NA            NA box   feasible
#> # ℹ 2 more variables: var_i <chr>, var_j <chr>
```
