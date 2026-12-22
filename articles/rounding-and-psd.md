# Why rounded tables need a weak-PSD test

``` r

library(port)
library(ggplot2)
s <- readRDS("rounding/summary.rds")
pct <- function(x, digits = 0) paste0(formatC(100 * x, format = "f", digits = digits), "%")
```

A valid correlation matrix is positive semidefinite (PSD): none of its
eigenvalues is negative. A common check of a reported table is therefore
“does it have a negative eigenvalue?” This article shows why that check
is wrong for published tables, which are rounded, and what port does
instead. It summarizes two simulation studies in the package repository,
[`simulations/02_rounding_simulation.qmd`](https://github.com/ianhussey/port/tree/main/simulations)
and `04_weak_psd.qmd`. The tables there were drawn from port’s realistic
generator,
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
(see [Generating realistic correlation
matrices](https://ianhussey.github.io/port/articles/realistic-matrices.md)),
and its two stress-test variants.

## Rounding can make a valid table look impossible

Take a genuine sample correlation matrix in which one variable is the
sum of some of the others (a total score reported next to its
subscales). Such a matrix is singular: its smallest eigenvalue is
exactly 0. Round it to two decimals, as a journal would print it:

``` r

R <- round(gen_clustered_composite(6, n = 200, seed = 3), 2)
R
#>       [,1]  [,2]  [,3]  [,4]  [,5]  [,6]
#> [1,]  1.00 -0.37 -0.20 -0.08  0.57  0.21
#> [2,] -0.37  1.00  0.18 -0.04 -0.55  0.42
#> [3,] -0.20  0.18  1.00  0.18 -0.40  0.64
#> [4,] -0.08 -0.04  0.18  1.00 -0.02  0.56
#> [5,]  0.57 -0.55 -0.40 -0.02  1.00 -0.22
#> [6,]  0.21  0.42  0.64  0.56 -0.22  1.00
min(eigen(R, symmetric = TRUE, only.values = TRUE)$values)
#> [1] -0.00163
```

The printed table has a negative eigenvalue, so a strict PSD check calls
it impossible. But nothing is wrong with it: every printed value is
within ±.005 of a value from a real data set. The question that matters
is whether *any* PSD matrix lies inside the rounding box around the
printed values. port answers that question, which is called weak
positive semidefiniteness:

``` r

check_corr_psd(R, decimals = 2)
#> <corr_psd_check>
#>   verdict : CONSISTENT    (certified: in-box PSD matrix exhibited)
#>   tier    : witness
#>   p       : 6      delta : 0.005
#>   corr    : min -0.55  max 0.64  mean 0.0587  sd 0.376  (off-diagonal)
#>   margin  : B_upper = 0.0166  (>= 0: no inconsistency certificate)
#>   evidence: an in-box matrix shrunk toward the diagonal is PSD
```

## How far can rounding move the smallest eigenvalue?

Rounding each correlation to `d` decimals moves it by at most δ = 0.5 ×
10^(−d) (δ = .005 at two decimals). The worst-case shift in the smallest
eigenvalue is (p − 1)δ, which grows with the number of variables. In
practice the shift is much smaller, because rounding errors in different
cells partly cancel. In simulation 02 (5,000 matrices per condition, 3
to 40 variables, several sample sizes), rounding half away from zero to
two or three decimals moved the smallest eigenvalue by:

| Percentile | Shift in smallest eigenvalue (units of δ) |
|:-----------|------------------------------------------:|
| 0.1%       |                                     -2.45 |
| 0.5%       |                                     -1.95 |
| 2.5%       |                                     -1.40 |
| 50%        |                                     -0.10 |
| 97.5%      |                                      1.08 |
| 99.5%      |                                      1.45 |
| 99.9%      |                                      1.79 |

So 99% of shifts lie within ±2δ, far from the worst case of (p − 1)δ,
which is 39δ at p = 40. What matters for a check is where the rounded
table ends up. Only 3 of the 525,000 valid tables rounded to two
decimals had a smallest eigenvalue below −3.5δ, and none of those
rounded to three. Even in the hardest condition (very reliable measures,
40 variables, 50 cases) it was 0.04%. That gives a rule of thumb, but
only for tables like the simulated ones, with two or three decimals.
port’s verdict needs no such assumption.

![Middle 98% (bars) and median (points) of the shift in the smallest
eigenvalue caused by rounding half away from zero, in units of δ, by
number of variables and
generator.](rounding-and-psd_files/figure-html/shift-plot-1.png)

Middle 98% (bars) and median (points) of the shift in the smallest
eigenvalue caused by rounding half away from zero, in units of δ, by
number of variables and generator.

## How often does a strict check raise a false alarm?

For realistic tables of scale-level variables, rarely: the smallest
eigenvalue of such tables is usually far above zero, so a shift of ±2δ
does not matter. Strict false alarms appear when a table is close to
singular, as with many variables, highly reliable measures, or a
composite next to its components:

![Proportion of valid matrices with sampling error (MetaBUS-like n) that
have a negative eigenvalue after rounding half away from zero to two
decimals.](rounding-and-psd_files/figure-html/strict-plot-1.png)

Proportion of valid matrices with sampling error (MetaBUS-like n) that
have a negative eigenvalue after rounding half away from zero to two
decimals.

In simulation 04, every one of these rounded valid tables was also
checked with port. port flagged none of them as inconsistent. It cannot:
the true matrix is always inside its own rounding box, and port only
says `inconsistent` with a proof that no PSD matrix fits. The strict
check flagged 37% of the tables with a composite.

| Method | Realistic (gen_clustered) | Composite next to its items | High loadings |
|:---|---:|---:|---:|
| Weak PSD (port) | 0.0% | 0.0% | 0.0% |
| Eigenvector bound | 0.0% | 0.0% | 0.0% |
| Weyl bound, (p − 1)δ | 0.0% | 0.0% | 0.0% |
| Frobenius bound | 0.0% | 0.0% | 0.0% |
| Smallest eigenvalue \< −3.5δ | 0.0% | 0.0% | 0.0% |
| Strict PSD (any negative eigenvalue) | 0.1% | 37.3% | 0.3% |

False alarms on rounded valid tables (simulation 04). {.table}

## Does a weak test miss real errors?

Not much. Simulation 04 also injected typical reporting errors (sign
flips, misread digits) into realistic tables. Most single errors leave
the table a perfectly valid correlation matrix, so no PSD-based check
can see them. port’s weak test finds nearly as many of them as the
strict check, without the strict check’s false alarms:

| Error | Weak PSD (port) | Eigenvector bound | Weyl bound, (p − 1)δ | Frobenius bound | Smallest eigenvalue \< −3.5δ | Strict PSD (any negative eigenvalue) |
|:---|:---|:---|:---|:---|:---|:---|
| digit misread (.7x as .3x) | 22% | 21% | 8% | 8% | 24% | 26% |
| sign flip (largest \|r\|) | 80% | 80% | 78% | 78% | 80% | 80% |
| sign flip (random cell) | 18% | 18% | 15% | 15% | 19% | 21% |
| two sign flips | 32% | 32% | 28% | 28% | 33% | 35% |
| All error types | 38% | 38% | 33% | 33% | 39% | 41% |

Proportion of tables with an injected error flagged, by method
(simulation 04). {.table}

## What this means for real tables

In the MetaBUS corpus of 12,547 published correlation tables, 1,461 have
a negative eigenvalue as printed. A strict check would call all of them
impossible. port certifies 871 as inconsistent: no PSD matrix lies
within rounding of the printed values. The other 590 could be genuine
rounded tables. Checking a sample of the inconsistent tables against the
source articles found extraction errors in the database (often dropped
minus signs) and errors in the printed tables themselves (sign typos,
impossible dummy-variable correlations, pairwise deletion).

## Summary

- Rounding moves the smallest eigenvalue of a realistic table by about
  ±1δ, rarely more than ±2δ, not by the worst case of (p − 1)δ.
- “Any negative eigenvalue” is the wrong test for a printed table. It
  raises false alarms whenever the true table is near singular, as with
  composites, many variables, or highly reliable measures.
- The right question is whether any valid matrix lies within rounding of
  the printed values.
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  answers it with a certificate either way, and never flags a genuine
  rounded table.
- A cutoff such as −3.5δ is a useful description of what rounding
  usually does, but it depends on how realistic the simulated tables
  are. port’s `inconsistent` verdict does not.
