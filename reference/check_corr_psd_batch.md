# Screen a corpus of correlation matrices

Run
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
over a list of matrices and collect the verdicts in a tidy table, for
screening a corpus of reported correlation matrices. The `pocs`
escalation tier is expected to fire rarely; its frequency is logged (as
a message) so you can monitor how often the cheap rigorous tiers were
insufficient.

## Usage

``` r
check_corr_psd_batch(
  mats,
  decimals = NULL,
  delta = NULL,
  tau = NULL,
  rounding = c("nearest", "truncate", "floor", "ceiling"),
  sdp = c("fallback", "never", "always"),
  boundary_tol = 1e-08,
  on_error = c("row", "stop"),
  quiet = FALSE
)
```

## Arguments

- mats:

  A list of matrices (each a candidate correlation matrix). May be
  named; names become the `id` column (otherwise a positional index is
  used).

- decimals, delta, tau, rounding, sdp, boundary_tol:

  Passed through to
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
  `decimals`, `delta` and `rounding` can be one value for all tables, or
  a vector or list with one per table, in the order of `mats` or with
  its names. A matrix with decimals per cell for each table goes in a
  list.

- on_error:

  How to handle a matrix that fails validation: `"row"` (default)
  records a verdict of `"error"` with the message; `"stop"` re-raises
  the error.

- quiet:

  If `TRUE`, suppress the escalation-frequency message.

## Value

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with one
row per input matrix and columns `id`, `verdict`, `tier`, `certified`,
`boundary`, `margin`, `b_upper`, `delta`, `p`, the off-diagonal
correlation summary `r_min`, `r_max`, `r_mean`, `r_sd` (excluding the
diagonal and any `NA` cells), `t_hat` (the SDP estimate of the
attainable minimum eigenvalue, when the SDP tier ran), and `message`.

## See also

[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)

## Examples

``` r
good <- diag(3)
bad  <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
check_corr_psd_batch(list(good = good, bad = bad), decimals = 2)
#> Warning: Table good: Check the input. 3 correlations are exactly 0, but only 0 are close to it. If the zeros stand for blank or non-significant cells, set them to NA. Cells: (1,2), (1,3), (2,3).
#> POCS escalation tier fired on 0 of 2 matrices (0.0%); SDP tier on 0.
#> # A tibble: 2 × 15
#>   id    verdict  tier  certified boundary margin b_upper delta     p r_min r_max
#>   <chr> <chr>    <chr> <lgl>     <lgl>     <dbl>   <dbl> <dbl> <int> <dbl> <dbl>
#> 1 good  consist… witn… TRUE      FALSE      1      1.00  0.005     3   0     0  
#> 2 bad   inconsi… witn… TRUE      FALSE     -0.79  -0.790 0.005     3  -0.9   0.9
#> # ℹ 4 more variables: r_mean <dbl>, r_sd <dbl>, t_hat <dbl>, message <chr>
```
