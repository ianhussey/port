# Batch fault localization over a list of matrices

Run
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
over a corpus and collect the localization verdicts in a tidy table. A
per-class summary of how often each verdict occurs is logged as a
message.

## Usage

``` r
localize_psd_fault_batch(
  mats,
  decimals = NULL,
  delta = NULL,
  verify = TRUE,
  sparse_k = 3L,
  rounding = c("nearest", "truncate", "floor", "ceiling"),
  on_error = c("row", "stop"),
  quiet = FALSE
)
```

## Arguments

- mats:

  A (optionally named) list of correlation matrices.

- decimals, delta, verify, sparse_k, rounding:

  Passed to
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md).
  `decimals`, `delta` and `rounding` can be one value for all tables, or
  a vector or list with one per table, in the order of `mats` or with
  its names. A matrix with decimals per cell for each table goes in a
  list.

- on_error:

  How to handle a matrix that fails: `"row"` (default) records a verdict
  of `"error"` with the message; `"stop"` re-raises the error. As in
  [`check_corr_psd_batch()`](https://ianhussey.github.io/port/reference/check_corr_psd_batch.md).

- quiet:

  If `TRUE`, suppress the verdict-class summary message.

## Value

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with
columns `id`, `verdict`, `implicated`, `severity_max`, `severity_frob`,
and `message`.

## See also

[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)

## Examples

``` r
triad <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
localize_psd_fault_batch(list(triad = triad, ok = diag(3)), decimals = 2)
#> Warning: Table ok: Check the input. 3 correlations are exactly 0, but only 0 are close to it. If the zeros stand for blank or non-significant cells, set them to NA. Cells: (1,2), (1,3), (2,3).
#> Localization verdict classes: none=1, triad=1
#> # A tibble: 2 × 6
#>   id    verdict implicated        severity_max severity_frob message            
#>   <chr> <chr>   <chr>                    <dbl>         <dbl> <chr>              
#> 1 triad triad   (1,2) (1,3) (2,3)        0.395         0.684 Not separable: any…
#> 2 ok    none    NA                      NA            NA     Matrix is 'consist…
```
