# Perturb a correlation matrix: p-hacking and fabrication

Questionable research practices and fabrication, for simulations of how
often
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
detects them. Like the transcription errors in
[`perturb_sign_flip()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
and related functions, each function returns the changed matrix with a
record of every change. None of them knows about positive
semidefiniteness: they change the reported values as a researcher might,
without checking that a real data set could have produced them.

## Usage

``` r
perturb_p_hack(
  R,
  n,
  k = 1,
  p_range = c(0.01, 0.04),
  alpha = 0.05,
  decimals = 2,
  cells = NULL,
  seed = NULL
)

perturb_mediation(
  R,
  n,
  predictor = NULL,
  mediator = NULL,
  outcome = NULL,
  full = FALSE,
  p_range = c(0.01, 0.04),
  alpha = 0.05,
  decimals = 2,
  seed = NULL
)

perturb_fabricate(
  R,
  scope = c("table", "variable", "cells"),
  k = 1,
  cells = NULL,
  variables = NULL,
  dist = "normal",
  mean = NULL,
  sd = NULL,
  min = NULL,
  max = NULL,
  decimals = 2,
  seed = NULL
)
```

## Arguments

- R:

  A correlation matrix (symmetric, unit diagonal), usually rounded to
  `decimals` as reported.

- n:

  Sample size behind the correlations.

- k:

  Number of correlations (`perturb_p_hack()`; for `perturb_fabricate()`
  with `scope = "cells"`) or variables (`perturb_fabricate()` with
  `scope = "variable"`).

- p_range:

  Range of the p-values the hacked results get, drawn uniformly from it.
  Must lie within (0, `alpha`).

- alpha:

  Significance level.

- decimals:

  Number of decimals of the printed table.

- cells:

  Optional two-column matrix (or length-2 vector) of `(i, j)` cells to
  change instead of `k` random ones (`perturb_p_hack()`, where they must
  be non-significant; `perturb_fabricate(scope = "cells")`).

- seed:

  `NULL` (default) to use the current random number stream, or a number
  passed to [`set.seed()`](https://rdrr.io/r/base/Random.html) first.

- predictor, mediator, outcome:

  For `perturb_mediation()`: the indices of X, M and Y. `NULL` picks a
  random ordered triple whose indirect effect is not significant (and,
  with `full = TRUE`, whose direct effect is significant or whose
  indirect effect is not).

- full:

  For `perturb_mediation()`: also remove the direct effect of X on Y.

- scope:

  For `perturb_fabricate()`: `"table"`, `"variable"` or `"cells"`.

- variables:

  For `perturb_fabricate(scope = "variable")`: optional indices of the
  variables instead of `k` random ones.

- dist:

  For `perturb_fabricate()`: `"normal"`, `"fisher_z"`, `"uniform"`, or a
  function taking the number of values and returning them.

- mean, sd:

  Mean and SD of the `"normal"` (correlation scale) or `"fisher_z"`
  (Fisher z scale) distribution. `NULL` uses those of the replaced
  cells.

- min, max:

  Range of the `"uniform"` distribution. `NULL` uses that of the
  replaced cells.

## Value

An object of class `corr_perturbation` (see
[`perturb_sign_flip()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)).
In `changes`, `perturb_p_hack()` adds `p_before`, `p_target` and
`p_after` (from the rounded value). `perturb_mediation()` adds an
element `mediation`: a data frame with the paths a, b and c'
(standardized), the indirect effect, its Sobel z and p, and the direct
effect's p, before and after.

## Details

The three functions replace a set of cells with new values; they differ
in which cells are chosen and where the new values come from.

- `perturb_p_hack()`: `k` correlations that are not significant at the
  sample size `n` (two-sided test of \\r = 0\\) are each moved, keeping
  their sign, to a value whose p-value is drawn uniformly from
  `p_range`, so that the hacked results vary (by default between p = .01
  and .04) rather than all sitting just below .05. The new values are
  rounded to `decimals` decimals, and the p-value is recomputed from the
  rounded value: if rounding made it non-significant, the value is moved
  one rounding step further. The other cells are left alone, including
  those correlated with the hacked ones.

- `perturb_mediation()`: a simple mediation model X -\> M -\> Y is
  hacked so that its indirect effect becomes significant by the Sobel
  test, at a p-value drawn from `p_range`; with `full = TRUE` the direct
  effect of X on Y is also removed ("full mediation"). The change to the
  three correlations \\r\_{XM}\\, \\r\_{MY}\\ and \\r\_{XY}\\ is the
  smallest (in the sum of squared changes) that reaches the target, so
  it models a cautious researcher. The values are then rounded; if
  rounding made the indirect effect non-significant, the change is
  enlarged slightly.

- `perturb_fabricate()`: values are invented, independently for each
  cell, from a simple distribution: `"normal"` (on the correlation
  scale, kept within \\\pm\\.99), `"fisher_z"` (normal on the Fisher z
  scale), `"uniform"`, or a function of the number of values that
  returns them. By default the distribution has the mean and SD (or
  range) of the cells it replaces, a fabricator with a fair sense of the
  field's values. The `scope` is the whole table, the correlations of
  `k` variables, or `k` random cells.

Severity is in real units: the number of cells or variables (`k`), the
range of p-values, and the distribution's parameters.

## References

Sobel, M. E. (1982). Asymptotic confidence intervals for indirect
effects in structural equation models. *Sociological Methodology, 13*,
290–312. [doi:10.2307/270723](https://doi.org/10.2307/270723)

## See also

[`perturb_sign_flip()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
and related functions for transcription errors;
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
for realistic matrices to perturb.

## Examples

``` r
R <- round(gen_clustered(10, n = 120, seed = 4), 2)
x <- perturb_p_hack(R, n = 120, k = 3, seed = 1)
x$changes
#> # A tibble: 3 × 7
#>       i     j before after p_before p_target p_after
#>   <int> <int>  <dbl> <dbl>    <dbl>    <dbl>   <dbl>
#> 1     1     3   0.05  0.19    0.588   0.0383  0.0377
#> 2     1     4   0.05  0.2     0.588   0.0298  0.0285
#> 3     1     6   0.12  0.19    0.192   0.0370  0.0377

med <- perturb_mediation(R, n = 120, full = TRUE, seed = 2)
med$mediation
#> # A tibble: 2 × 8
#>   when       a      b c_prime indirect z_indirect p_indirect p_direct
#>   <chr>  <dbl>  <dbl>   <dbl>    <dbl>      <dbl>      <dbl>    <dbl>
#> 1 before  0.15 -0.116   0.107  -0.0174     -0.999     0.318     0.248
#> 2 after   0.3  -0.3     0      -0.09       -2.35      0.0186    1    

fab <- perturb_fabricate(R, scope = "variable", dist = "uniform", seed = 3)
fab$changes
#> # A tibble: 9 × 4
#>       i     j before after
#>   <int> <int>  <dbl> <dbl>
#> 1     1     5  -0.12  0.14
#> 2     2     5   0.16  0   
#> 3     3     5  -0.01 -0.02
#> 4     4     5   0.12  0.07
#> 5     5     6  -0.03  0.07
#> 6     5     7   0.13 -0.09
#> 7     5     8  -0.13 -0.03
#> 8     5     9   0.2   0.06
#> 9     5    10  -0.02  0.08
check_corr_psd(fab$R, decimals = 2)$verdict
#> Warning: Check the input. 1 correlation is exactly 0. Values that stand for blank or non-significant cells must be NA. Cells: (2,5).
#> [1] "consistent"
```
