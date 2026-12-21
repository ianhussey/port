# Generating realistic correlation matrices

``` r

library(port)
library(ggplot2)
res <- readRDS("generator-comparison/results.rds")
```

Simulation studies, power analyses and teaching examples often need
correlation matrices. The usual tools make it easy to draw a *valid*
matrix, but say nothing about whether it looks like the tables
researchers actually report. port’s
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
draws matrices from a data-generating process calibrated on published
correlation tables. This article shows what it does and compares it, and
the defaults of other popular generators, with real tables.

## The generator

Each table is built the way a real one arises. Variables measure a few
correlated constructs. They load on their construct with moderate,
varying loadings, and some are reverse-keyed. Tables differ in how
related their constructs are and in how reliable their measures are.
Sampling error is optional.

``` r

set.seed(1)
R <- gen_clustered(8, n = "metabus")   # n drawn like the published tables'
round(R, 2)
#>      [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8]
#> [1,] 1.00 0.41 0.14 0.14 0.21 0.47 0.53 0.53
#> [2,] 0.41 1.00 0.16 0.15 0.16 0.37 0.42 0.46
#> [3,] 0.14 0.16 1.00 0.06 0.13 0.13 0.23 0.19
#> [4,] 0.14 0.15 0.06 1.00 0.74 0.08 0.16 0.04
#> [5,] 0.21 0.16 0.13 0.74 1.00 0.09 0.17 0.05
#> [6,] 0.47 0.37 0.13 0.08 0.09 1.00 0.52 0.54
#> [7,] 0.53 0.42 0.23 0.16 0.17 0.52 1.00 0.54
#> [8,] 0.53 0.46 0.19 0.04 0.05 0.54 0.54 1.00
```

With `details = TRUE`, you also get everything behind the draw: the
number of constructs, which variable measures which construct, the
loadings, the construct correlations Φ, the table-level levels ρⱼ and
μⱼ, the population matrix, n, and the seed and random-number state
needed to reproduce it.

``` r

d <- gen_clustered(8, n = "metabus", seed = 42, details = TRUE)
d$K
#> [1] 3
d$cluster
#> [1] 2 2 1 3 3 1 1 2
round(d$loadings, 2)
#> [1]  0.86 -0.48  0.84 -0.09  0.52  0.14  0.22  0.25
round(d$Phi, 2)
#>      [,1] [,2] [,3]
#> [1,] 1.00 0.12 0.31
#> [2,] 0.12 1.00 0.21
#> [3,] 0.31 0.21 1.00
d$n
#> [1] 159
```

[`gen_clustered_high_loadings()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
and
[`gen_clustered_composite()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
are stress-test variants: highly reliable measures, and a total score
next to its subscales, which makes the matrix singular.
[`?gen_clustered`](https://ianhussey.github.io/port/reference/gen_clustered.md)
documents the model and every parameter.

## Calibration data

The defaults were calibrated on MetaBUS, a database of correlation
tables extracted from published articles in applied psychology and
management. Tables that port certifies as impossible were removed first
(871 of 12,547). Many of those are extraction errors or errors in the
printed tables, and they would distort the targets. The comparisons
below use the remaining 11,676 tables. The calibration is documented
step by step in
[`simulations/00_dgp_justification.qmd`](https://github.com/ianhussey/port/tree/main/simulations),
with checks against overfitting.

MetaBUS is a reference, not ground truth. It mixes fields, designs and
reporting practices, and it still contains extraction errors.
“Realistic” here means “matches the robust features of reported
scale-level tables in one large field”.

## Popular defaults against the calibrated values

Many simulation studies use a package’s default settings or its worked
examples. Those defaults were chosen for convenience, not calibrated on
data:

| Feature | fungible::simFA() | psych::sim.congeneric() / sim.hierarchical() | Onion / LKJ, clusterGeneration | port calibrated (MetaBUS) |
|:---|:---|:---|:---|:---|
| Absolute loadings | U(.3, .7): mean .50, SD .12 | .8, .7, .6, .5 / .4 to .8 | none (no factor structure) | Beta: mean 0.58, SD 0.26 |
| Reverse-keyed variables | none | none | n/a | 8% |
| Variables per construct | 3 | 4 / 3 | n/a | 3.9 on average, varying with p |
| Construct (factor) correlations | 0 (orthogonal); oblique option bounded \|φ\| ≤ .5 | 1 factor / .56 to .72 | n/a | median 0.15; 90% between -0.38 and 0.67 |
| Off-diagonal correlations | implied | implied | symmetric around 0: half negative | 32% negative (MetaBUS) |

The calibrated loadings are about twice as variable as simFA’s default,
about one variable in twelve is reverse-keyed, and construct
correlations range from negative to strong rather than being zero or
tightly bounded. These are the features that give real tables their
shape: a right tail of strong within-construct correlations, a
substantial minority of negative correlations, and large differences
between tables.

## Comparison with real tables

Each generator below drew one matrix for every MetaBUS table, with the
same number of variables, and every matrix then got sampling error at
the same sample size (drawn like the MetaBUS sample sizes). So
differences come from the generators alone. The generators were run with
their defaults, as a simulation study typically would. For simFA, a
p-variable table had ⌈p / 3⌉ factors (its default is three items per
factor).
[`fungible::Ravgr()`](https://rdrr.io/pkg/fungible/man/Ravgr.html)
(Waller, 2025) needs a target mean correlation: it was given either the
overall MetaBUS mean (0.11) or, as an upper bound on what it can
achieve, each table’s own mean.

| Generator | Mean r | SD of table means | Within-table SD | % negative | Median λmin | Eigenvalues \> 1 (share) | Distance from MetaBUS (KS, mean of 4) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| MetaBUS | 0.13 | 0.15 | 0.23 | 31.6 | 0.25 | 0.35 | NA |
| port: gen_clustered() | 0.13 | 0.13 | 0.23 | 31.1 | 0.25 | 0.32 | 0.05 |
| Onion / LKJ (eta = 1) | 0.00 | 0.09 | 0.33 | 50.1 | 0.02 | 0.42 | 0.56 |
| clusterGeneration eigen (defaults) | 0.01 | 0.07 | 0.13 | 48.7 | 0.42 | 0.47 | 0.44 |
| fungible simFA (defaults: orthogonal) | 0.07 | 0.05 | 0.13 | 37.3 | 0.54 | 0.40 | 0.43 |
| fungible simFA (oblique, default Phi) | 0.07 | 0.07 | 0.15 | 37.3 | 0.54 | 0.36 | 0.38 |
| fungible Ravgr (MetaBUS mean r) | 0.11 | 0.03 | 0.15 | 20.6 | 0.37 | 0.43 | 0.37 |
| fungible Ravgr (each table’s own mean r) | 0.13 | 0.15 | 0.14 | 25.6 | 0.34 | 0.40 | 0.22 |

Per-table summaries, averaged over tables. The distance is the mean
Kolmogorov-Smirnov statistic between the generator’s and MetaBUS’s
distributions of the per-table mean r, SD of r, proportion negative and
smallest eigenvalue (0 = identical, 1 = no overlap). {.table}

![Distribution of all off-diagonal correlations, by number of variables.
Grey area: MetaBUS (port-consistent tables). Lines:
generators.](realistic-matrices_files/figure-html/pooled-plot-1.png)

Distribution of all off-diagonal correlations, by number of variables.
Grey area: MetaBUS (port-consistent tables). Lines: generators.

![Distributions across tables of each table's mean r, SD of r,
proportion of negative correlations, and smallest eigenvalue. Grey area:
MetaBUS.](realistic-matrices_files/figure-html/per-table-plot-1.png)

Distributions across tables of each table’s mean r, SD of r, proportion
of negative correlations, and smallest eigenvalue. Grey area: MetaBUS.

## What the comparison shows

- **Uniform is not realistic.** The onion/LKJ method with η = 1 and
  clusterGeneration’s eigenvalue method draw matrices that are centered
  on zero, with half of the correlations negative. Published tables have
  a positive mean and about a third negative. LKJ also puts many tables
  near singularity (median smallest eigenvalue close to 0), which
  matters for any study of positive definiteness.
- **Factor-model defaults are too tidy.** simFA’s defaults give
  positive, moderate, homogeneous loadings with uncorrelated factors.
  The result is too little spread within tables, too little difference
  between tables, and smallest eigenvalues far from the boundary.
- **A realistic mean is not enough.** Even when `Ravgr()` is given each
  table’s own mean correlation, so that the table means match MetaBUS by
  construction, the spread within tables is about two thirds of the real
  one and there are too few negative correlations. Realism is about the
  shape of a table, not only its level.
- **The calibrated generator matches all four features**, including the
  smallest eigenvalue, which was not a calibration target. Its remaining
  misfit is in large tables with a high mean correlation, where real
  tables are a little more variable.

## Using the generator

- For a simulation meant to represent typical published tables in
  applied psychology and management, use the defaults, with
  `n = "metabus"` or a sample size of your choice.
- To study a different field or a specific condition, change one
  parameter at a time (for example `mu` for more reliable measures, or
  `rho` for more closely related constructs), and say that you left the
  calibrated region.
- For near-boundary stress tests, use
  [`gen_clustered_high_loadings()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  and
  [`gen_clustered_composite()`](https://ianhussey.github.io/port/reference/gen_clustered.md).
- Real data never fit a factor model exactly. For studies of factor
  analysis or structural equation models,
  [`gen_model_error()`](https://ianhussey.github.io/port/reference/gen_model_error.md)
  adds model error at a chosen RMSEA and/or CFI to a `details = TRUE`
  draw. It passes the loadings and Φ to fungible’s `simFA()` and adds
  minor-factor error with `noisemaker()` (Tucker–Koopman–Linn,
  Cudeck–Browne or Wu–Browne). For example,
  `gen_model_error(gen_clustered(12, details = TRUE), target_rmsea = 0.05, n = "metabus")`.
  It needs the suggested package fungible.

## Reproducing this article

The numbers above were computed by
[`vignettes/articles/generator-comparison/compute.R`](https://github.com/ianhussey/port/blob/main/vignettes/articles/generator-comparison/compute.R)
(run on 2026-12-21, port 0.3.0, fungible 2.4.8, clusterGeneration
1.3.8), which needs the MetaBUS data in the repository’s
`application/metabus/` folder.

## References

Waller, N. G. (2025). A simple and fast algorithm for generating
correlation matrices with a known average correlation coefficient. *The
American Statistician, 79*(1), 23–29.

Lewandowski, D., Kurowicka, D., & Joe, H. (2009). Generating random
correlation matrices based on vines and extended onion method. *Journal
of Multivariate Analysis, 100*(9), 1989–2001.

Bosco, F. A., Aguinis, H., Singh, K., Field, J. G., & Pierce, C. A.
(2015). Correlational effect size benchmarks. *Journal of Applied
Psychology, 100*(2), 431–449.
