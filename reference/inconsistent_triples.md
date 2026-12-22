# Scan for rounding-robust inconsistent triples

For every triple of variables, test whether the induced 3x3 correlation
submatrix can be positive semidefinite for *some* assignment within the
rounding boxes. Uses a sound interval bound on the 3x3 determinant, so a
flagged triple is inconsistent even after accounting for rounding. Pure
arithmetic: no solver required. This is component B of
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
exposed on its own.

## Usage

``` r
inconsistent_triples(
  R,
  decimals = NULL,
  delta = NULL,
  rounding = c("nearest", "truncate", "floor", "ceiling")
)
```

## Arguments

- R:

  A correlation table, as numbers or text, as for
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
  Missing (`NA`) cells are free in `[-1, 1]`, so a triple containing one
  is never flagged.

- decimals, delta:

  Rounding precision, one number or a matrix with one per cell, as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
  One of them is required unless `R` is text.

- rounding:

  The rule that produced the reported values, as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).

## Value

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with one
row per inconsistent triple: columns `i`, `j`, `k`, `box_max_det` (the
sound upper bound on the box-max determinant; negative means
inconsistent), and `var_i`, `var_j`, `var_k` (the variable names, `NA`
for a table without names). Empty if none.

## See also

[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)

## Examples

``` r
R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
inconsistent_triples(R, decimals = 2)
#> # A tibble: 1 × 7
#>       i     j     k box_max_det var_i var_j var_k
#>   <int> <int> <int>       <dbl> <chr> <chr> <chr>
#> 1     1     2     3       -2.84 NA    NA    NA   
```
