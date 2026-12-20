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
  decimals = 2,
  delta = NULL,
  verify = TRUE,
  sparse_k = 3L,
  quiet = FALSE
)
```

## Arguments

- mats:

  A (optionally named) list of correlation matrices.

- decimals, delta, verify, sparse_k:

  Passed to
  [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md).

- quiet:

  If `TRUE`, suppress the verdict-class summary message.

## Value

A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with
columns `id`, `localization_verdict`, `implicated`, `severity_max`,
`severity_frob`, and `message`.

## See also

[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)

## Examples

``` r
triad <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
localize_psd_fault_batch(list(triad = triad, ok = diag(3)))
#> Localization verdict classes: none=1, triad=1
#> # A tibble: 2 × 6
#>   id    localization_verdict implicated       severity_max severity_frob message
#>   <chr> <chr>                <chr>                   <dbl>         <dbl> <chr>  
#> 1 triad triad                (1,2) (1,3) (2,…        0.395         0.684 Not se…
#> 2 ok    none                 NA                     NA            NA     Matrix…
```
