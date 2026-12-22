# Check whether a disattenuated correlation matrix can be valid

Given a reported (rounded) correlation matrix and measurement
reliabilities, decide whether the reliability-disattenuated construct
matrix is `inconsistent` (no PSD matrix fits, or a corrected correlation
exceeds 1), `consistent but implausible` (valid, but a corrected
correlation exceeds `max_plausible_r`), `consistent`, or `undecided`.
The inconsistency side is rigorous and box-aware (it reuses the
package's witness / Rump machinery); rounding of both the correlations
and the reliabilities is taken into account.

## Usage

``` r
check_disattenuated_psd(
  R,
  reliability = NULL,
  decimals = 2,
  reliability_decimals = 2,
  max_plausible_r = 1,
  plausible_floor = NULL
)
```

## Arguments

- R:

  A reported correlation matrix (rounded), symmetric, unit diagonal.
  Missing (`NA`) cells are free in `[-1, 1]`, as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md);
  the point (closed-form) thresholds then use a completion of them.

- reliability:

  A single common reliability, a length-`p` vector of per-variable
  reliabilities, or `NULL` to report only the critical thresholds.
  Per-variable thresholds are a later addition; with a vector, the
  forward verdict is returned but the `rho*` thresholds refer to the
  common-reliability model.

- decimals:

  Decimals the correlations were rounded to (sets the box on R).

- reliability_decimals:

  Decimals the reliabilities were rounded to (sets the box on the
  reliabilities). Use `Inf` to treat reliabilities as exact.

- max_plausible_r:

  Plausibility cutoff on corrected correlations. A corrected `|D_ij|`
  above this (but at most 1) is flagged `consistent but implausible`.
  Default `1` disables the plausibility level (only the mathematical
  bound of 1 flags `inconsistent`); set e.g. `0.9` to activate it.

- plausible_floor:

  Optional lowest reliability the measures could plausibly attain, used
  only for the narrative when `reliability = NULL` (a reachability note,
  never a filter; no default).

## Value

An S3 `corr_disattenuation_check` object; see the print method.

## Details

With `reliability = NULL` the function instead reports the *critical
reliability* thresholds (the reliability below which disattenuation is
inconsistent / consistent but implausible) – useful when reliabilities
were not reported.

## Sampling error

The verdict allows for rounding, not for sampling error. Corrected
correlations vary more between samples than observed ones, and can go
past 1, or stop fitting together, although nothing is wrong with the
data or the reporting. This happens when constructs are close to
redundant and samples are small: with five scales of four items, a true
construct correlation of .9 and n = 200, 40% of valid simulated tables
were `inconsistent` (2% at .8, none at .6, and none at .9 with n =
1,000). `inconsistent` therefore says that the corrected matrix cannot
be used as it stands (for example in a meta-analytic model). It is not
by itself evidence of a reporting error.

## See also

[`disattenuate()`](https://ianhussey.github.io/port/reference/disattenuate.md),
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)

## Examples

``` r
R <- matrix(c(1, 0.60, 0.55, 0.60, 1, 0.50, 0.55, 0.50, 1), 3, 3)
# reported reliabilities:
check_disattenuated_psd(R, reliability = 0.6, decimals = 2, max_plausible_r = 0.9)
#> <corr_disattenuation_check>  mode: common 
#>   Observed matrix: consistent given rounding.
#>   Disattenuated (reliability = 0.60): CONSISTENT BUT IMPLAUSIBLE.
#>     Largest corrected correlation (at reported values): 1.00.
#>     Valid, but a corrected correlation exceeds the plausibility cutoff 0.90: (1,2) disattenuates to 1.00; (1,3) disattenuates to 0.92.
#>     Valid only if reliability >= 0.601 (rounding-aware; boundary at exact reported values: 0.608) (it loses positive semidefiniteness below that); valid AND plausible only if >= 0.667.
#>     The reported 0.60 falls 0.00 short of the inconsistency boundary.
#>     (lambda_min(observed) = 0.392; max|r| = 0.600.)
# reliabilities not reported -> critical thresholds:
check_disattenuated_psd(R, reliability = NULL, decimals = 2, max_plausible_r = 0.9)
#> <corr_disattenuation_check>  mode: critical 
#>   Observed matrix: consistent given rounding.
#>   Critical reliability: the disattenuated matrix is valid only for reliability >= 0.601 (rounding-aware; boundary at exact reported values: 0.608) (it loses positive semidefiniteness below that).
#>   It is also *plausible* (all corrected |r| <= 0.90) only for reliability >= 0.667.
#>   (lambda_min(observed) = 0.392; max|r| = 0.600.)
```
