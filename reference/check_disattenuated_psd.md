# Check whether a disattenuated correlation matrix can be valid

Given a reported (rounded) correlation matrix and measurement
reliabilities, decide whether the reliability-disattenuated construct
matrix is `inconsistent` (no PSD matrix fits, or a corrected correlation
exceeds 1), `consistent but implausible` (valid, but a corrected
correlation exceeds `max_plausible_r`), `consistent`, or `undecided`.
With a sample size `n`, an invalid matrix that sampling error can
explain is `within sampling error`. The inconsistency side is rigorous
and box-aware (it reuses the package's witness / Rump machinery);
rounding of both the correlations and the reliabilities is taken into
account.

## Usage

``` r
check_disattenuated_psd(
  R,
  reliability = NULL,
  decimals = NULL,
  reliability_decimals = NULL,
  max_plausible_r = 1,
  plausible_floor = NULL,
  n = NULL,
  items = NULL,
  sampling_level = 0.01,
  rounding = c("nearest", "truncate", "floor", "ceiling")
)
```

## Arguments

- R:

  A reported correlation table, as for
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
  or with the reliabilities on the diagonal if
  `reliability = "diagonal"`. Missing (`NA`) cells are free in
  `[-1, 1]`, as in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md);
  the point (closed-form) thresholds then use a completion of them.

- reliability:

  A single common reliability, a length-`p` vector of per-variable
  reliabilities, `"diagonal"` to take them from the diagonal of `R` (see
  that section), or `NULL` to report only the critical thresholds.
  Per-variable thresholds are a later addition; with a vector, the
  forward verdict is returned but the `rho*` thresholds refer to the
  common-reliability model.

- decimals:

  Decimals the correlations were rounded to (sets the box on R): one
  number, or a matrix with one per cell. Required unless `R` is text.

- reliability_decimals:

  Decimals the reliabilities were rounded to (sets the box on the
  reliabilities): one number, or one per variable. Required if
  `reliability` is given, unless the reliabilities are text on the
  diagonal. Use `Inf` to treat reliabilities as exact.

- max_plausible_r:

  Plausibility cutoff on corrected correlations. A corrected `|D_ij|`
  above this (but at most 1) is flagged `consistent but implausible`.
  Default `1` disables the plausibility level (only the mathematical
  bound of 1 flags `inconsistent`); set e.g. `0.9` to activate it.

- plausible_floor:

  Optional lowest reliability the measures could plausibly attain, used
  only for the narrative when `reliability = NULL` (a reachability note,
  never a filter; no default).

- n:

  Sample size, to allow for sampling error (see that section). `NULL`
  (default) allows for rounding only. If the correlations have different
  sample sizes, use the smallest.

- items:

  Number of items per scale: one number, or one per variable. More items
  make alpha more precise. `NULL` (default) assumes two, which allows
  for the most sampling error.

- sampling_level:

  Smallest p-value at which sampling error still counts as an
  explanation (default .01).

- rounding:

  The rule that produced the reported correlations and reliabilities, as
  in
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).

## Value

An S3 `corr_disattenuation_check` object; see the print method. With `n`
and an invalid corrected matrix, `sampling` holds the p-value and the
settings of the sampling-error check.

## Details

With `reliability = NULL` the function instead reports the *critical
reliability* thresholds (the reliability below which disattenuation is
inconsistent / consistent but implausible) – useful when reliabilities
were not reported.

## Sampling error

Corrected correlations vary more between samples than observed ones.
They can go past 1, or stop fitting together, although nothing is wrong
with the data or the reporting. This happens when constructs are close
to redundant and samples are small: with five scales of four items, a
true construct correlation of .9 and n = 200, 40% of valid simulated
tables were `inconsistent`.

Give the sample size `n` to allow for this. If the corrected matrix is
invalid, the function then simulates 1,999 samples of that size from the
nearest valid population and counts how often the corrected matrix is at
least as far from valid as the reported one. If that share, the p-value,
is above `sampling_level`, the verdict is `within sampling error`
instead of `inconsistent`. In simulations, at most about 2% of valid
tables were still `inconsistent` at the default level of .01, also when
all constructs were identical.

The simulation assumes normal data, reliabilities that are coefficient
alpha from the same sample, and items that measure their construct
equally well. Alpha underestimates reliability when item loadings differ
a lot, so the correction is then too strong in every sample, whatever
its size. With loadings from .3 to .9, redundant constructs and n =
1,000, half of valid tables were still `inconsistent`. An observed
matrix that is itself inconsistent stays so: correlations from one
complete sample are always PSD.

Allowing for sampling error also hides some real errors. In simulated
tables of six scales (n from 100 to 500) with one flipped sign, 41 were
invalid only after the correction. With `n`, 16 of these 41 were
`within sampling error`.

Without `n`, `inconsistent` says only that the corrected matrix cannot
be used as it stands (for example in a meta-analytic model). It is then
not by itself evidence of a reporting error.

## Scales that share items

The correction assumes that the measurement errors of the scales are
independent. Scales with items in common share their errors, and the
corrected correlations are then too high. A total score and its
subscales are one example, a broad scale and a narrow one that use some
of the same items another. In samples from real questionnaire data with
such scales, all 120 corrected matrices were `inconsistent`, also with
`n`. Test only scales without shared items. A warning appears if one
variable is almost fully predicted by the others, but that misses many
such tables.

## Reliabilities on the diagonal

Many tables print the reliabilities on the diagonal. Leave them there
and use `reliability = "diagonal"`. Variables with a 1 or an empty cell
(`NA`) on the diagonal, such as age, are not corrected. If such a
reliability was only left out, this can hide a problem but not create
one.

Check what the diagonal holds before you use it. Some tables print the
square root of the average variance extracted (AVE) there, which is not
a reliability and gives a wrong correction. The numbers look alike, so
port cannot tell them apart. The note under the table usually says which
it is.

## References

Feldt, L. S. (1965). The approximate sampling distribution of
Kuder-Richardson reliability coefficient twenty. *Psychometrika, 30*(3),
357-370.

## See also

[`disattenuate()`](https://ianhussey.github.io/port/reference/disattenuate.md),
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)

## Examples

``` r
R <- matrix(c(1, 0.60, 0.55, 0.60, 1, 0.50, 0.55, 0.50, 1), 3, 3)
# reported reliabilities:
check_disattenuated_psd(R, reliability = 0.6, decimals = 2,
                        reliability_decimals = 2, max_plausible_r = 0.9)
#> <corr_disattenuation_check>  mode: common 
#>   Observed matrix: consistent given rounding.
#>   Disattenuated (reliability = 0.60): CONSISTENT BUT IMPLAUSIBLE.
#>     Largest corrected correlation (at reported values): 1.00.
#>     Valid, but a corrected correlation exceeds the plausibility cutoff 0.90: (1,2) disattenuates to 1.00; (1,3) disattenuates to 0.92.
#>     Valid only if reliability >= 0.601 (rounding-aware; boundary at exact reported values: 0.608) (it loses positive semidefiniteness below that); valid AND plausible only if >= 0.667.
#>     The reported 0.60 falls 0.00 short of the inconsistency boundary.
#>     (lambda_min(observed) = 0.392; max|r| = 0.600.)
# corrected correlations that are too high, but not for a sample of 80:
R80 <- matrix(c(1, 0.72, 0.72, 1), 2, 2)
check_disattenuated_psd(R80, reliability = 0.7, decimals = 2,
                        reliability_decimals = 2, n = 80, items = 4)
#> <corr_disattenuation_check>  mode: common 
#>   Observed matrix: consistent given rounding.
#>   Disattenuated (reliability = 0.70): WITHIN SAMPLING ERROR.
#>     Largest corrected correlation (at reported values): 1.03.
#>     A corrected correlation exceeds 1: (1,2) disattenuates to 1.03 -- an inconsistent correlation.
#>     Scales that share items, such as a total and its subscales, also cause
#>     this: their errors are shared, and the correction does not hold.
#>     Sampling error can explain this: 47.2% of valid samples of n = 80 look at least this bad.
#>     Valid only if reliability >= 0.715 (rounding-aware; boundary at exact reported values: 0.720) (it loses positive semidefiniteness below that).
#>     The reported 0.70 falls 0.01 short of the inconsistency boundary.
#>     (lambda_min(observed) = 0.280; max|r| = 0.720.)
# reliabilities on the diagonal, and a single-item variable without one:
R_alpha <- matrix(c(.81, .60, .20, .60, .74, .15, .20, .15, NA), 3, 3)
check_disattenuated_psd(R_alpha, reliability = "diagonal", decimals = 2,
                        reliability_decimals = 2)
#> <corr_disattenuation_check>  mode: per_variable 
#>   Observed matrix: consistent given rounding.
#>   Disattenuated (per-variable reliabilities (min 0.74)): CONSISTENT.
#>     Not corrected, because the diagonal has no reliability for them: variable(s) 3.
#>     Largest corrected correlation (at reported values): 0.77.
#>     Valid only if reliability >= 0.596 (rounding-aware; boundary at exact reported values: 0.602) (it loses positive semidefiniteness below that).
#>     (Thresholds shown are for the common-reliability model; per-variable critical reliabilities are a separate step.)
#>     (lambda_min(observed) = 0.398; max|r| = 0.600.)
# reliabilities not reported -> critical thresholds:
check_disattenuated_psd(R, reliability = NULL, decimals = 2, max_plausible_r = 0.9)
#> <corr_disattenuation_check>  mode: critical 
#>   Observed matrix: consistent given rounding.
#>   Critical reliability: the disattenuated matrix is valid only for reliability >= 0.601 (rounding-aware; boundary at exact reported values: 0.608) (it loses positive semidefiniteness below that).
#>   It is also *plausible* (all corrected |r| <= 0.90) only for reliability >= 0.667.
#>   (lambda_min(observed) = 0.392; max|r| = 0.600.)
```
