# Simulate realistic published correlation matrices (clustered constructs)

`gen_clustered()` draws one correlation matrix of the kind reported in
published research: variables that measure a few correlated constructs,
with moderate and varying loadings, some reverse-keyed variables, and
optionally sampling error. The defaults were calibrated against the
MetaBUS corpus of published correlation tables: only the tables that
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
finds consistent with rounding were used, and only a training set of 70%
of the articles; the other 30% were held out of all tuning. The
calibration is documented in `simulations/00_dgp_justification.qmd` in
the package's source repository.

## Usage

``` r
gen_clustered(
  p,
  m = 3.6,
  mu = 0.56,
  phi = 2.1,
  pi_rev = 0.06,
  rho = 0.15,
  s_rho = 0.55,
  s_mu = 0.33,
  n = NULL,
  seed = NULL,
  details = FALSE,
  mean_r = NULL,
  max_tries = 1000
)

gen_clustered_high_loadings(p, n = NULL, ...)

gen_clustered_composite(p, n = "metabus", seed = NULL, details = FALSE, ...)
```

## Arguments

- p:

  Number of variables (at least 1; at least 3 for
  `gen_clustered_composite()`).

- m:

  Construct-size parameter: \\K = 1 + \mathrm{Binomial}(p - 1, 1/m)\\,
  so the expected number of variables per construct grows with \\p\\
  towards `m`.

- mu, phi:

  Mean and precision of the Beta distribution of absolute loadings (`mu`
  is the across-table mean of the table-level mean loading \\\mu_j\\).

- pi_rev:

  Probability that a variable is reverse-keyed.

- rho:

  Across-table typical construct correlation (the table-level \\\rho_j\\
  is centered on it on the logit scale).

- s_rho, s_mu:

  Between-table standard deviations, on the logit scale, of \\\rho_j\\
  and \\\mu_j\\.

- n:

  Sample size. `NULL` (the default, except for
  `gen_clustered_composite()`) returns the population matrix;
  `gen_clustered_composite()` needs a sample, because its composite is
  built from a sample covariance matrix, and defaults to `"metabus"`;
  `"metabus"` draws \\n\\ from a log-normal with median 200 and SD of
  \\\log n\\ = .88, matching the MetaBUS quartiles; a number uses that
  \\n\\. \\n\\ is raised to \\p + 10\\ if smaller, with a warning if you
  supplied it.

- seed:

  `NULL` (default) to use the current random number stream, or a number
  passed to [`set.seed()`](https://rdrr.io/r/base/Random.html) before
  drawing.

- details:

  `FALSE` (default) returns the correlation matrix only. `TRUE` returns
  a list with the matrix and everything needed to describe or reproduce
  it (see Value).

- mean_r:

  `NULL` (default) or a target mean of the off-diagonal correlations of
  the population matrix, between -1 and 1 (see Details). Needs `p` of at
  least 2.

- max_tries:

  With `mean_r`, the largest number of candidate tables to draw (see
  Details).

- ...:

  For `gen_clustered_high_loadings()` and `gen_clustered_composite()`,
  further arguments passed to `gen_clustered()`: its parameters (such as
  `mu` or `mean_r`), and for `gen_clustered_high_loadings()` also `seed`
  and `details`.

## Value

With `details = FALSE`, a \\p \times p\\ correlation matrix. With
`details = TRUE`, a list of class `corr_draw` (see
[`print.corr_draw()`](https://ianhussey.github.io/port/reference/print.corr_draw.md);
as Waller's generators in the fungible package return the structure)
with elements, besides `generator`,

- `R`:

  The returned correlation matrix (sampled if `n` was given).

- `R_pop`:

  The population matrix \\\Lambda\Phi\Lambda'\\ with unit diagonal.

- `n`:

  The sample size used, or `NULL` for a population matrix.

- `seed`:

  The `seed` argument (`NULL` if none was given).

- `rng_state`:

  `.Random.seed` at entry (see Details).

- `K`:

  Number of constructs.

- `cluster`:

  Each variable's construct, an integer vector in 1, ..., `K`.

- `loadings`:

  Signed loadings \\\lambda\\ (negative = reverse-keyed).

- `L`:

  The \\p \times K\\ loading matrix \\\Lambda\\.

- `Phi`:

  The \\K \times K\\ construct correlation matrix.

- `rho_j`, `mu_j`:

  This table's construct-correlation level and mean loading.

- `params`:

  The generator's parameters (with `mean_r`, also the target).

With `mean_r`, the list also has `mean_r_pop` (the population matrix's
mean off-diagonal r, equal to the target up to floating-point error),
`z_rho` and `z_mu` (how far \\\rho_j\\ and \\\mu_j\\ are from their
calibrated centers, in SD on the logit scale; `z_rho` is `NA` with one
construct, where \\\rho_j\\ plays no part), `candidates` (number of
candidate tables drawn), `ess` (their effective sample size) and
`percentile` (where the target lies among the population mean r of the
generator's unconditional tables with `p` variables). For
`gen_clustered_composite()` the list has `R`, `n`, `seed`, `rng_state`,
`composite_of` (the indices of the summed variables) and `items`, the
`details = TRUE` list of the underlying population draw of the \\p - 1\\
variables.

## Details

The data-generating process for one table, with \\p\\ variables:

1.  **Table-level draws.** The table's construct-correlation level and
    mean loading are drawn on the logit scale: \\\mathrm{logit}(\rho_j)
    \sim N(\mathrm{logit}(\rho), s\_\rho)\\ and \\\mathrm{logit}(\mu_j)
    \sim N(\mathrm{logit}(\mu), s\_\mu)\\; \\\mu_j\\ is kept within
    \[.02, .98\]. Setting `s_rho = 0` and `s_mu = 0` gives the same
    levels for every table.

2.  **Constructs.** The number of constructs is \\K = 1 +
    \mathrm{Binomial}(p - 1, 1/m)\\, and each variable is assigned to
    one of them at random.

3.  **Loadings.** \\\|\lambda_i\| \sim \mathrm{Beta}(\mu_j\phi, (1 -
    \mu_j)\phi)\\, capped at .99; each variable is reverse-keyed (its
    loading made negative) with probability `pi_rev`.

4.  **Construct correlations.** \\\Phi = \rho_j J + (1 - \rho_j)
    R\_{onion}(K, \eta = 1)\\, where every element of \\J\\ is 1 and
    \\R\_{onion}\\ is drawn by
    [`gen_onion()`](https://ianhussey.github.io/port/reference/gen_onion.md).
    Because the onion's correlations are centered on 0, \\\rho_j\\ is
    the table's expected construct correlation; the lower it is, the
    more the construct correlations vary around it.

5.  **Population matrix.** \\R = \Lambda\Phi\Lambda' + \mathrm{diag}(1 -
    \lambda^2)\\, which is positive definite by construction.

6.  **Sampling error (optional).** With a sample size `n`, the returned
    matrix is the correlation matrix of a Wishart draw with \\n - 1\\
    degrees of freedom and scale \\R\\.

**Tables with a given mean correlation.** Researchers often know the
typical correlation in their field (the use case of Waller's `Ravgr()`,
2025). With `mean_r`, `gen_clustered()` draws from the same generator
*conditional on* the population matrix having that mean off-diagonal
correlation, which it hits exactly. Only the level is fixed: the spread
of the correlations, the share of negative ones, the clustering and the
eigenvalues follow the generator's own relationship with the mean, which
is what makes them realistic. Sampling error (`n`) is added afterwards,
so the returned matrix's mean differs from `mean_r` by sampling error.

The conditioning works on the two table-level levels: the population
mean r is linear in \\\rho_j\\ and a smooth function of \\\mu_j\\. The
other draws (constructs, membership, loading quantiles, reverse keying
and the onion component) are drawn as usual for a batch of candidate
tables; for each, the prior density of the levels on the curve where the
mean equals `mean_r` is integrated numerically, and one candidate is
chosen with probability proportional to it
(sampling-importance-resampling) and its levels drawn from that curve.
Candidates are added until the weights' effective sample size reaches
10, or `max_tries` candidates have been drawn. Checked against
brute-force rejection sampling, the conditional distributions agree.

A `mean_r` that the generator rarely produces for tables of `p`
variables (for example a mean of .30 or of 0 in a table of 40) is
reached through unusual tables: few constructs, high loadings or extreme
construct correlations. Such tables are outside the region the generator
was calibrated on. A warning says so when the target is outside the
central 98% of the population mean r of the generator's own tables with
`p` variables (returned as `percentile`; computed once per session from
2,000 draws, without changing the random number stream). Targets that
would need levels more than 8 SD from their calibrated centers are an
error. The draws use the random number stream differently from the
unconditional generator, so `mean_r` does not pick out a subset of the
tables the same seed gives without it.

`gen_clustered_high_loadings()` is the same generator with loadings
around .83 (`mu = .83`, `phi = 7.2`): tables of highly reliable, closely
related measures, a stress test for tests of positive semidefiniteness.

`gen_clustered_composite()` draws \\p - 1\\ variables with
`gen_clustered()` and sampling error, and appends one composite: the sum
of 2 to 5 of them (a total score reported next to its subscales). The
composite's correlations are computed exactly from the sample covariance
matrix, so the returned matrix is singular (its smallest eigenvalue is 0
up to floating-point error).

**Reproducibility.** With `seed = NULL` the functions draw from the
current random number stream and leave it as they found it apart from
their own draws, so a simulation seeded once with
[`set.seed()`](https://rdrr.io/r/base/Random.html) gets the same
matrices as before these arguments existed. A number for `seed` calls
`set.seed(seed)` first, as Waller's generators in the fungible package
do; note that this resets the global stream. With `details = TRUE` the
state of the stream at entry is returned as `rng_state`: assigning it to
`.Random.seed` in the global environment and repeating the call with the
same arguments reproduces the draw, also when no seed was given.

## References

Waller, N. G. (2025). A simple and fast algorithm for generating
correlation matrices with a known average correlation coefficient. *The
American Statistician, 79*(1), 23–29.
[doi:10.1080/00031305.2024.2350449](https://doi.org/10.1080/00031305.2024.2350449)

## See also

[`gen_onion()`](https://ianhussey.github.io/port/reference/gen_onion.md)
for the construct-correlation component;
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
for the test these generators were built to study.

## Examples

``` r
set.seed(1)
R <- gen_clustered(8, n = "metabus")
round(R, 2)
#>      [,1] [,2] [,3]  [,4]  [,5]  [,6] [,7]  [,8]
#> [1,] 1.00 0.26 0.40  0.02  0.09  0.20 0.23  0.18
#> [2,] 0.26 1.00 0.57  0.06  0.01  0.22 0.27  0.27
#> [3,] 0.40 0.57 1.00  0.07  0.12  0.37 0.50  0.41
#> [4,] 0.02 0.06 0.07  1.00  0.02 -0.04 0.06 -0.11
#> [5,] 0.09 0.01 0.12  0.02  1.00 -0.01 0.03 -0.04
#> [6,] 0.20 0.22 0.37 -0.04 -0.01  1.00 0.22  0.19
#> [7,] 0.23 0.27 0.50  0.06  0.03  0.22 1.00  0.21
#> [8,] 0.18 0.27 0.41 -0.11 -0.04  0.19 0.21  1.00

# Everything behind the draw
d <- gen_clustered(8, n = 250, seed = 42, details = TRUE)
d$K
#> [1] 3
d$cluster
#> [1] 2 2 1 3 3 1 1 2
round(d$Phi, 2)
#>      [,1] [,2] [,3]
#> [1,] 1.00 0.20 0.39
#> [2,] 0.20 1.00 0.28
#> [3,] 0.39 0.28 1.00
identical(d$R, gen_clustered(8, n = 250, seed = 42))
#> [1] TRUE

# A table with a given mean correlation (exact in the population matrix)
d <- gen_clustered(12, mean_r = 0.20, n = 300, seed = 1, details = TRUE)
d$mean_r_pop
#> [1] 0.2
mean(d$R[upper.tri(d$R)])   # differs by sampling error
#> [1] 0.1801247
sd(d$R_pop[upper.tri(d$R_pop)])
#> [1] 0.419617

# Stress-test variants
R_high <- gen_clustered_high_loadings(8)
R_comp <- gen_clustered_composite(8)
min(eigen(R_comp, only.values = TRUE)$values)
#> [1] 2.775536e-17
```
