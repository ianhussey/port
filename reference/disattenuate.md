# Disattenuate a correlation matrix for measurement (un)reliability

Apply Spearman's correction for attenuation:
`D_ij = R_ij / sqrt(rho_i * rho_j)` with the diagonal held at 1.

## Usage

``` r
disattenuate(R, reliability)
```

## Arguments

- R:

  A correlation table, as for
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
  or with the reliabilities on the diagonal if
  `reliability = "diagonal"`. Missing (`NA`) cells stay missing.

- reliability:

  A single reliability applied to all variables, a length-`p` vector of
  per-variable reliabilities, or `"diagonal"` to take them from the
  diagonal of `R` (see
  [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)).
  Each must be in `(0, 1]`.

## Value

The disattenuated matrix (unit diagonal). Off-diagonals may exceed 1 in
magnitude, which is itself diagnostic (see
[`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)).

## See also

[`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)

## Examples

``` r
R <- matrix(c(1, 0.6, 0.5, 0.6, 1, 0.55, 0.5, 0.55, 1), 3, 3)
disattenuate(R, 0.7)
#>           [,1]      [,2]      [,3]
#> [1,] 1.0000000 0.8571429 0.7142857
#> [2,] 0.8571429 1.0000000 0.7857143
#> [3,] 0.7142857 0.7857143 1.0000000
```
