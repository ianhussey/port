# Random correlation matrices by the onion method

Draws a correlation matrix from the LKJ distribution with shape `eta` by
the onion method (Ghosh & Henderson, 2003; Lewandowski, Kurowicka & Joe,
2009). With `eta = 1` the matrix is uniform over all correlation
matrices of that size; larger values concentrate the correlations near
zero.

## Usage

``` r
gen_onion(p, eta = 1, seed = NULL)
```

## Arguments

- p:

  Number of variables.

- eta:

  Positive shape parameter of the LKJ distribution.

- seed:

  `NULL` (default) to use the current random number stream, or a number
  passed to [`set.seed()`](https://rdrr.io/r/base/Random.html) before
  drawing.

## Value

A \\p \times p\\ correlation matrix.

## Details

The draws are identical to
`cov2cor(clusterGeneration::genPositiveDefMat(p, covMethod = "onion", eta = eta)$Sigma)`,
including the variances that function draws and
[`stats::cov2cor()`](https://rdrr.io/r/stats/cor.html) removes, so
simulations written with clusterGeneration reproduce exactly; port does
not depend on that package.

## References

Ghosh, S., & Henderson, S. G. (2003). Behavior of the NORTA method for
correlated random vector generation as the dimension increases. *ACM
Transactions on Modeling and Computer Simulation, 13*(3), 276–294.
[doi:10.1145/937332.937336](https://doi.org/10.1145/937332.937336)

Lewandowski, D., Kurowicka, D., & Joe, H. (2009). Generating random
correlation matrices based on vines and extended onion method. *Journal
of Multivariate Analysis, 100*(9), 1989–2001.
[doi:10.1016/j.jmva.2009.04.008](https://doi.org/10.1016/j.jmva.2009.04.008)

## See also

[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)

## Examples

``` r
set.seed(1)
round(gen_onion(4, eta = 1), 2)
#>       [,1]  [,2]  [,3]  [,4]
#> [1,]  1.00 -0.34 -0.27 -0.58
#> [2,] -0.34  1.00  0.57  0.52
#> [3,] -0.27  0.57  1.00  0.75
#> [4,] -0.58  0.52  0.75  1.00
```
