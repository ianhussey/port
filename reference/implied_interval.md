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
  decimals = 2,
  delta = NULL,
  hold = c("points", "box"),
  verify = TRUE
)
```

## Arguments

- R:

  A symmetric numeric correlation matrix with unit diagonal. Up to one
  off-diagonal entry per interrogated cell may be `NA` (missing); all
  other off-diagonals must be finite.

- cells:

  Optional 2-column matrix (or length-2 vector) of `(i, j)` cells to
  interrogate. Defaults to the `NA` off-diagonal cell(s) if any.

- decimals, delta:

  Rounding precision (as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md));
  used for the `required_edit` of reported cells and for the box path.

- hold:

  `"points"` (default) holds the other cells at their reported values –
  a fast closed form and the cleanest partial-correlation reading;
  `"box"` lets the other cells roam their rounding boxes (rigorous,
  reuses the box feasibility oracle).

- verify:

  Passed to the box oracle when `hold = "box"`.

## Value

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with
columns `i`, `j`, `reported`, `lo`, `hi`, `required_edit` (signed
distance from the rounding box to `[lo, hi]`; `NA` for missing cells),
`hold`, and `status`: `"feasible"`, or `"empty"` when no interval was
found. With `hold = "points"`, `"empty"` means that no value of the cell
makes the matrix PSD while the other cells keep their reported values
(for example because the other cells are inconsistent among themselves).

## See also

[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)

## Examples

``` r
R <- matrix(c(1, 0.5, 0.5, 0.82,
              0.5, 1, 0.5, 0.82,
              0.5, 0.5, 1, 0.82,
              0.82, 0.82, 0.82, 1), 4, 4)
R[1, 4] <- R[4, 1] <- NA           # pretend this correlation was unreported
implied_interval(R)
#> # A tibble: 1 × 8
#>       i     j reported    lo    hi required_edit hold   status  
#>   <int> <int>    <dbl> <dbl> <dbl>         <dbl> <chr>  <chr>   
#> 1     1     4       NA 0.284 0.809            NA points feasible
```
