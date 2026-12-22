# Print a simulated correlation matrix and its details

`details = TRUE` in
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md),
its variants and
[`gen_model_error()`](https://ianhussey.github.io/port/reference/gen_model_error.md)
returns a list of class `corr_draw`: the matrix and everything behind
it. Its print method gives a one-screen summary; the elements are
accessed as in any list.

## Usage

``` r
# S3 method for class 'corr_draw'
print(x, digits = 3, ...)
```

## Arguments

- x:

  A `corr_draw` object.

- digits:

  Number of significant digits printed.

- ...:

  Ignored.

## Value

`x`, invisibly.

## Examples

``` r
gen_clustered(8, n = 200, seed = 1, details = TRUE)
#> <corr_draw: gen_clustered>
#> 8 variables; sampled with n = 200.
#> Constructs: 2.
#> Mean r 0.174 (SD 0.182); smallest eigenvalue 0.255.
#> Elements: R, R_pop, n, seed, rng_state, K, cluster, loadings, L, Phi, rho_j, mu_j, params 
```
