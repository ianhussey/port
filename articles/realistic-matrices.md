# Generating realistic correlation matrices

``` r

library(port)
library(ggplot2)
res <- readRDS("generator-comparison/results.rds")
mr  <- readRDS("mean-r/summary.rds")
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
#>      [,1] [,2] [,3]  [,4]  [,5]  [,6] [,7]  [,8]
#> [1,] 1.00 0.26 0.40  0.02  0.09  0.20 0.23  0.18
#> [2,] 0.26 1.00 0.57  0.06  0.01  0.22 0.27  0.27
#> [3,] 0.40 0.57 1.00  0.07  0.12  0.37 0.50  0.41
#> [4,] 0.02 0.06 0.07  1.00  0.02 -0.04 0.06 -0.11
#> [5,] 0.09 0.01 0.12  0.02  1.00 -0.01 0.03 -0.04
#> [6,] 0.20 0.22 0.37 -0.04 -0.01  1.00 0.22  0.19
#> [7,] 0.23 0.27 0.50  0.06  0.03  0.22 1.00  0.21
#> [8,] 0.18 0.27 0.41 -0.11 -0.04  0.19 0.21  1.00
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
#> [1]  0.88 -0.45  0.86 -0.06  0.50  0.10  0.18  0.20
round(d$Phi, 2)
#>      [,1] [,2] [,3]
#> [1,] 1.00 0.20 0.39
#> [2,] 0.20 1.00 0.28
#> [3,] 0.39 0.28 1.00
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
| Absolute loadings | U(.3, .7): mean .50, SD .12 | .8, .7, .6, .5 / .4 to .8 | none (no factor structure) | Beta: mean 0.56, SD 0.29 |
| Reverse-keyed variables | none | none | n/a | 6% |
| Variables per construct | 3 | 4 / 3 | n/a | 3.2 on average, varying with p |
| Construct (factor) correlations | 0 (orthogonal); oblique option bounded \|φ\| ≤ .5 | 1 factor / .56 to .72 | n/a | median 0.17; 90% between -0.44 and 0.74 |
| Off-diagonal correlations | implied | implied | symmetric around 0: half negative | 32% negative (MetaBUS) |

The calibrated loadings are more than twice as variable as simFA’s
default, about one variable in sixteen is reverse-keyed, and construct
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
| port: gen_clustered() | 0.12 | 0.13 | 0.23 | 32.0 | 0.23 | 0.34 | 0.05 |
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
  misfit is in large tables with a high mean correlation, which are more
  common in MetaBUS than in the generator.

## Tables with a given mean correlation

Researchers often know the typical correlation in their field, which is
why Waller (2025) wrote `Ravgr()`: it draws a matrix with an exact mean
correlation. `gen_clustered(p, mean_r = )` does the same with the
calibrated generator. It draws a table *conditional on* the population
mean correlation and hits that mean exactly. Nothing else is fixed. The
spread of the correlations, the share of negative ones, the largest
correlation and the eigenvalues follow the generator’s own relationship
with the mean.

``` r

R <- gen_clustered(12, mean_r = 0.20, n = 300, seed = 1)
mean(R[upper.tri(R)])   # .20 in the population, plus sampling error
#> [1] 0.18
```

To check this, every held-out port-consistent MetaBUS table (3,464
tables from the 30% of articles not used for calibration) got a partner
from each of three generators. Each partner had the same p and the same
MetaBUS-like sample size. The three generators were
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
conditioned on that table’s own mean, `Ravgr()` given that same mean,
and the unconditional
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
for reference. Every target could be reached. For 7% of the tables, the
target was outside the generator’s central 98% for that p, which gave a
warning.

``` r

ok  <- !mr$failed
bin <- cut(mr$target, c(-1, .05, .15, .30, 1),
           labels = c("below .05", ".05 to .15", ".15 to .30", "above .30"))
stats <- c(sd_r = "SD of r within table", prop_neg = "Share of negative r",
           max_r = "Largest r", min_eig = "Smallest eigenvalue")
sets <- c("MetaBUS", "gen_clustered(mean_r = )", "Ravgr (same mean r)")
by_bin <- do.call(rbind, lapply(sets, function(g) do.call(rbind, lapply(names(stats), function(v) {
  data.frame(set = g, stat = stats[[v]], bin = levels(bin),
             value = as.numeric(tapply(mr$sets[[g]][[v]][ok], bin[ok], median, na.rm = TRUE)))
}))))
by_bin$bin <- factor(by_bin$bin, levels(bin))
by_bin$set <- factor(by_bin$set, sets)
ggplot(by_bin, aes(bin, value, colour = set, group = set)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  facet_wrap(~stat, scales = "free_y") +
  scale_colour_manual(values = c("black", "#0072B2", "#D55E00")) +
  labs(x = "Table's mean correlation", y = "Median across tables", colour = NULL) +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
```

![](realistic-matrices_files/figure-html/mean-r-bins-1.png)

``` r

ks <- c(sd_r = "SD of r", prop_neg = "% negative", max_r = "Largest r",
        min_eig = "Smallest eigenvalue", kaiser_prop = "Kaiser share")
ks_tab <- t(sapply(names(mr$sets)[-1], function(g) sapply(names(ks), function(v)
  suppressWarnings(stats::ks.test(mr$sets[[g]][[v]][ok], mr$sets$MetaBUS[[v]][ok])$statistic))))
colnames(ks_tab) <- ks
ks_tab <- cbind(ks_tab, Average = rowMeans(ks_tab))
knitr::kable(ks_tab, digits = 3,
             caption = "Kolmogorov-Smirnov distance from the held-out MetaBUS tables (0 = same distribution).")
```

|  | SD of r | % negative | Largest r | Smallest eigenvalue | Kaiser share | Average |
|:---|---:|---:|---:|---:|---:|---:|
| gen_clustered(mean_r = ) | 0.044 | 0.020 | 0.182 | 0.093 | 0.071 | 0.082 |
| Ravgr (same mean r) | 0.489 | 0.173 | 0.511 | 0.223 | 0.318 | 0.343 |
| gen_clustered() (unconditional) | 0.040 | 0.029 | 0.163 | 0.085 | 0.061 | 0.076 |

Kolmogorov-Smirnov distance from the held-out MetaBUS tables (0 = same
distribution). {.table}

- **The shape follows the mean as it does in real tables.** The share of
  negative correlations falls from about half in tables with a mean near
  zero to almost none in tables with a mean above .30. The conditioned
  generator reproduces this closely, although that relationship was
  never a calibration target. Up to a mean of .30, its spread within
  tables matches too.
- **`Ravgr()` gets the mean right and the shape wrong.** At the same
  means, its tables have a little over half the real spread and a
  largest correlation that is far too small. Their smallest eigenvalues
  are too far from zero. The table’s mean alone does not tell `Ravgr()`
  how correlations are distributed in a real table.
- **Remaining misfit.** The conditioned generator’s largest correlation
  is somewhat too high once the mean exceeds about .05, and its smallest
  eigenvalue somewhat too low once it exceeds about .15. Both gaps, and
  the spread within tables, are largest in tables with a mean above .30:
  it reaches a high mean with tables that have fewer, more tightly
  related constructs than real tables do. This is the same misfit as in
  the unconditional comparison above.
- **Conditioning costs little realism.** Its average distance from
  MetaBUS is about the same as the unconditional generator’s, but every
  table now has the requested mean.

## Using the generator

- For a simulation meant to represent typical published tables in
  applied psychology and management, use the defaults, with
  `n = "metabus"` or a sample size of your choice.
- To study a different field or a specific condition, change one
  parameter at a time (for example `mu` for more reliable measures, or
  `rho` for more closely related constructs), and say that you left the
  calibrated region.
- If you know the typical correlation in your field, give it as
  `mean_r`, for example
  `gen_clustered(10, mean_r = 0.25, n = "metabus")`. The table has that
  population mean, and everything else stays as the calibrated generator
  makes it. A target that is unusual for tables of that size gives a
  warning: such tables are outside the calibrated region (see
  [`?gen_clustered`](https://ianhussey.github.io/port/reference/gen_clustered.md)).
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
(run on 2026-12-22, port 0.8.0, fungible 2.4.8, clusterGeneration
1.3.8), which needs the MetaBUS data in the repository’s
`application/metabus/` folder. The section on a given mean correlation
was computed by
[`vignettes/articles/mean-r/compute.R`](https://github.com/ianhussey/port/blob/main/vignettes/articles/mean-r/compute.R)
(run on 2026-12-22, port 0.8.0).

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
