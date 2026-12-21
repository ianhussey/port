# Extract the inconsistency certificate from a `corr_psd_check`

Extract the inconsistency certificate from a `corr_psd_check`

## Usage

``` r
certificate(x)
```

## Arguments

- x:

  A `corr_psd_check` object.

## Value

A list with `witness` (the certificate vector `v`, or `NULL` when the
verdict is not `inconsistent` via a vector witness), `witness_matrix`
(the factor `W` of a matrix witness `Z = WW'` found by the `pocs` or SDP
tier, or `NULL`), `margin` (the value
`B = v'Rv + delta*(||v||_1^2 - ||v||_2^2)`), `b_upper` (the rigorous
upper bound `B_upper`), `bracket` (rigorous lower and upper bounds on
the attainable minimum eigenvalue `t*` when the SDP tier computed them),
`t_hat` (the solver's estimate of `t*`, not a certificate), `boundary`,
`verdict` and `tier`.

## Examples

``` r
R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
certificate(check_corr_psd(R, decimals = 2))
#> $witness
#> [1]  0.5773503 -0.5773503 -0.5773503
#> 
#> $witness_matrix
#> NULL
#> 
#> $margin
#> [1] -0.79
#> 
#> $b_upper
#> [1] -0.79
#> 
#> $bracket
#> [1] NA NA
#> 
#> $t_hat
#> [1] NA
#> 
#> $boundary
#> [1] FALSE
#> 
#> $verdict
#> [1] "inconsistent"
#> 
#> $tier
#> [1] "witness"
#> 
```
