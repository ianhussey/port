# Check a witness vector against a reported correlation table

Evaluates the bound behind an `inconsistent` verdict for one given
vector of weights, without any search. Use it to check the witness that
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
reports (see
[`certificate()`](https://ianhussey.github.io/port/reference/certificate.md)),
a witness from another source, or one constructed by hand.

## Usage

``` r
check_witness(
  R,
  witness,
  decimals = NULL,
  delta = NULL,
  rounding = c("nearest", "truncate", "floor", "ceiling")
)
```

## Arguments

- R:

  The reported correlation table: a square matrix or data frame with
  ones on the diagonal. One triangle is enough, and an empty diagonal
  means 1. The values can also be text, as printed (`".50"`, `"-.12**"`,
  a dash for an empty cell), with the variable names as row names or in
  a first column. Text keeps trailing zeros, so `decimals` can then be
  left out. Small asymmetries are symmetrized with a warning; large ones
  error. `p >= 2` is required. Off-diagonal `NA` entries (symmetric) are
  allowed and are freed to `[-1, 1]`: verdicts then hold for *every*
  possible value of the missing cells (an `inconsistent` is the stronger
  claim "inconsistent whatever the unreported values were").

- witness:

  A numeric vector of length `p` with finite entries, not all zero,
  whose largest absolute entry lies between `1e-100` and `1e100`.

- decimals:

  Decimal places the off-diagonals were rounded to: a single integer, or
  a `p x p` symmetric matrix for mixed-precision tables. Required unless
  `delta` is given or `R` is text, where it is counted in each cell.
  There is no default, because R drops trailing zeros (.50 becomes 0.5),
  so only the article can tell. Declaring too many decimals makes the
  box too narrow and can flag a valid table, so a warning is given if
  every reported value fits fewer decimals.

- delta:

  Optional absolute half-width(s) of the rounding box: a scalar or a
  `p x p` symmetric matrix. Overrides `decimals`; requires
  `rounding = "nearest"`.

- rounding:

  The rule that produced the reported values: `"nearest"` (default;
  symmetric box of half-width `0.5 * 10^(-decimals)`), `"truncate"`
  (toward zero), `"floor"`, or `"ceiling"` (asymmetric boxes of width
  `10^(-decimals)`). Using the rule that actually generated the values
  is a soundness requirement: a mismatched symmetric box can exclude the
  true value and mislabel a valid matrix.

## Value

A one-row tibble with columns `verdict` (`"inconsistent"` if the witness
proves it, otherwise `"undecided"`, since one witness cannot show that a
table is consistent), `b_upper` (the rigorous upper bound; negative
proves inconsistency) and `margin` (the same maximum without the
floating-point allowance).

## Details

For weights `v`, the bound is the largest value that `v'Xv` can take
over all matrices `X` whose entries lie within the rounding ranges of
the reported table, plus a rigorous allowance for floating-point error.
`v'Xv` is the variance of the weighted sum of the standardized
variables, so a negative bound proves that no dataset can have produced
the table. A non-negative bound proves nothing: another vector may still
give a negative one.

The rounding ranges are those of
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
and so is the bound: for the witness reported by
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
`b_upper` is the same number. Reported entries outside `[-1, 1]` even at
the nearest end of their range are not examined here;
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
reports them at tier `precheck`.

## See also

[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
[`certificate()`](https://ianhussey.github.io/port/reference/certificate.md)

## Examples

``` r
R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)

# The witness found by check_corr_psd():
result <- check_corr_psd(R, decimals = 2)
check_witness(R, certificate(result)$witness, decimals = 2)
#> # A tibble: 1 × 3
#>   verdict      b_upper margin
#>   <chr>          <dbl>  <dbl>
#> 1 inconsistent  -0.790  -0.79

# A witness by hand: variable 1 minus variables 2 and 3.
check_witness(R, c(1, -1, -1), decimals = 2)
#> # A tibble: 1 × 3
#>   verdict      b_upper margin
#>   <chr>          <dbl>  <dbl>
#> 1 inconsistent   -2.37  -2.37
```
