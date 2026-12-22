# Add model error to a generated correlation matrix

`gen_model_error()` takes the factor structure behind a
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
draw (its loadings and construct correlations) and returns a population
correlation matrix that the clustered-constructs model fits only
approximately, with a chosen root mean square error of approximation
(RMSEA) and/or comparative fit index (CFI). Real data never follow a
factor model exactly, so this is useful for studying structural equation
and factor models under realistic misfit. The model error is added by
Waller's fungible package:
[`fungible::simFA()`](https://rdrr.io/pkg/fungible/man/simFA.html)
builds the model from the loadings and \\\Phi\\, and
[`fungible::noisemaker()`](https://rdrr.io/pkg/fungible/man/noisemaker.html)
adds minor-factor error by the Tucker, Koopman and Linn (TKL) method, or
the Cudeck and Browne (CB) or Wu and Browne (WB) methods.

## Usage

``` r
gen_model_error(
  x,
  method = c("TKL", "CB", "WB"),
  target_rmsea = 0.05,
  target_cfi = NULL,
  n = NULL,
  seed = NULL,
  details = FALSE,
  ...
)
```

## Arguments

- x:

  The list returned by `gen_clustered(..., details = TRUE)` (or by
  `gen_clustered_high_loadings(..., details = TRUE)`).

- method:

  Model-error method passed to
  [`fungible::noisemaker()`](https://rdrr.io/pkg/fungible/man/noisemaker.html):
  `"TKL"` (default), `"CB"` or `"WB"`.

- target_rmsea:

  Target RMSEA of the factor model in the population matrix with model
  error; `NULL` to target the CFI only.

- target_cfi:

  Target CFI, or `NULL` (default). Only the TKL method can target both.

- n:

  Sample size: `NULL` (default) returns the population matrix with model
  error; `"metabus"` or a number adds sampling error as in
  [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md).

- seed:

  `NULL` (default) to use the current random number stream, or a number
  passed to [`set.seed()`](https://rdrr.io/r/base/Random.html) first.

- details:

  `FALSE` (default) returns the correlation matrix only; `TRUE` returns
  a list (see Value).

- ...:

  Further arguments passed to
  [`fungible::noisemaker()`](https://rdrr.io/pkg/fungible/man/noisemaker.html),
  such as `tkl_ctrl` or `wb_mod`.

## Value

With `details = FALSE`, a correlation matrix. With `details = TRUE`, a
list of class `corr_draw` (see
[`print.corr_draw()`](https://ianhussey.github.io/port/reference/print.corr_draw.md))
with elements, besides `generator`,

- `R`:

  The returned correlation matrix (sampled if `n` was given).

- `R_pop_me`:

  The population matrix with model error.

- `R_pop`:

  The model-implied population matrix without model error (`x$R_pop`).

- `rmsea`, `cfi`:

  The RMSEA and CFI of the factor model in `R_pop_me`.

- `method`:

  The model-error method.

- `n`:

  The sample size used, or `NULL`.

- `seed`, `rng_state`:

  As in
  [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md).

- `noisemaker`:

  The full output of
  [`fungible::noisemaker()`](https://rdrr.io/pkg/fungible/man/noisemaker.html).

## Details

Constructs that no variable loads on are dropped before the model is
built. With `n = NULL` the population matrix with model error is
returned; with a sample size (or `"metabus"`) sampling error is then
added by a Wishart draw, exactly as in
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md).

The fungible package is suggested, not required, and needs a recent
version of R. The function stops with an informative error when it is
not installed. fungible may reset the random number generator's seed
internally; the draw is still reproducible from `seed` or from the
`rng_state` returned with `details = TRUE`.

## References

Tucker, L. R., Koopman, R. F., & Linn, R. L. (1969). Evaluation of
factor analytic research procedures by means of simulated correlation
matrices. *Psychometrika, 34*(4), 421–459.
[doi:10.1007/BF02290601](https://doi.org/10.1007/BF02290601)

Cudeck, R., & Browne, M. W. (1992). Constructing a covariance matrix
that yields a specified minimizer and a specified minimum discrepancy
function value. *Psychometrika, 57*(3), 357–369.
[doi:10.1007/BF02295424](https://doi.org/10.1007/BF02295424)

Wu, H., & Browne, M. W. (2015). Quantifying adventitious error in a
covariance structure as a random effect. *Psychometrika, 80*(3),
571–600.
[doi:10.1007/s11336-015-9451-3](https://doi.org/10.1007/s11336-015-9451-3)

## See also

[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)

## Examples

``` r
d <- gen_clustered(9, seed = 1, details = TRUE)
R_me <- gen_model_error(d, target_rmsea = 0.05, seed = 2)
round(R_me - d$R_pop, 3)
#>        V1     V2     V3     V4     V5     V6     V7     V8     V9
#> V1  0.000 -0.004 -0.002 -0.017 -0.007 -0.009 -0.037  0.005 -0.001
#> V2 -0.004  0.000  0.009 -0.007  0.026  0.006  0.018 -0.026 -0.011
#> V3 -0.002  0.009  0.000 -0.009 -0.008  0.011  0.003  0.001 -0.002
#> V4 -0.017 -0.007 -0.009  0.000  0.058 -0.006  0.025  0.008  0.009
#> V5 -0.007  0.026 -0.008  0.058  0.000 -0.005  0.088 -0.042  0.018
#> V6 -0.009  0.006  0.011 -0.006 -0.005  0.000  0.000 -0.004 -0.003
#> V7 -0.037  0.018  0.003  0.025  0.088  0.000  0.000 -0.041  0.017
#> V8  0.005 -0.026  0.001  0.008 -0.042 -0.004 -0.041  0.000 -0.012
#> V9 -0.001 -0.011 -0.002  0.009  0.018 -0.003  0.017 -0.012  0.000

# With sampling error, and everything behind the draw
out <- gen_model_error(d, target_rmsea = 0.05, n = 300, seed = 2, details = TRUE)
c(rmsea = out$rmsea, cfi = out$cfi)
#>     rmsea       cfi 
#> 0.0500000 0.9908784 
```
