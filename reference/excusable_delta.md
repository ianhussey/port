# Smallest reporting imprecision that could excuse a matrix

The excusable delta of a reported correlation matrix is the smallest
uniform rounding half-width `w` at which the box `[R_ij - w, R_ij + w]`
(unit diagonal, clipped to `[-1, 1]`) admits a positive semidefinite
matrix. It unifies the verdict and the severity into a single
interpretable statistic in the units of reporting precision:

## Usage

``` r
excusable_delta(R, tol = 1e-06)
```

## Arguments

- R:

  A symmetric numeric correlation matrix with unit diagonal. Missing
  off-diagonal cells may be `NA` (symmetrically).

- tol:

  Bisection tolerance for the threshold.

## Value

A single number: the smallest excusing half-width `w`.

## Details

- the matrix is inconsistent at reporting precision `delta` **iff**
  `excusable_delta(R) > delta`;

- a value like `0.04` reads as "the reported values are inconsistent
  with any correlation matrix unless each entry were misstated by more
  than +/-0.04 – not excusable even by rounding to 1 decimal place
  (+/-0.05 would be needed)".

For a matrix that is already consistent at fine precision the threshold
is ~0. The value is located by bisection over the box feasibility oracle
(witness refutation, Rump-verified POCS and, when the suggested package
Rcsdp is installed, the SDP fallback of
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)),
to tolerance `tol`. A widening counts as too small only when
inconsistency is certified, so the value is never inflated by a failed
search: a matrix that `check_corr_psd(R, delta = d)` does not call
`inconsistent` has `excusable_delta(R) <= d`. Without Rcsdp, the few
boxes near the boundary that alternating projections cannot refute count
as excusable. Set `options(port.sdp = "never")` to skip the solver.

Missing (`NA`) cells are treated as unreported and free in `[-1, 1]`, as
in
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).

## See also

[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
(whose severity carries the same quantity as `excusable_delta`)

## Examples

``` r
R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
excusable_delta(R)   # far above 0.005: 2dp rounding cannot excuse it
#> [1] 0.4000006
excusable_delta(diag(3))   # ~0
#> [1] 0
```
