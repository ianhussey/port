# Decide whether a rounded correlation matrix can be positive semidefinite

Given a reported correlation matrix `R` whose off-diagonal entries are
rounded to `decimals` decimal places, decide whether *any* positive
semidefinite (PSD) matrix is consistent with the induced rounding box.
The box is `X_ii = 1` exactly and, for `i != j`, `X_ij` in
`[R_ij - delta, R_ij + delta]` intersected with `[-1, 1]`, where
`delta = 0.5 * 10^(-decimals)` unless a `delta` is supplied directly.

## Usage

``` r
check_corr_psd(
  R,
  decimals = NULL,
  delta = NULL,
  tau = NULL,
  rounding = c("nearest", "truncate", "floor", "ceiling"),
  sdp = c("fallback", "never", "always"),
  boundary_tol = 1e-08
)
```

## Arguments

- R:

  The reported correlation table: a square matrix or data frame with
  ones on the diagonal. One triangle is enough, and an empty diagonal
  means 1. The values can also be text, as printed (`".50"`, `"-.12**"`,
  a dash for an empty cell), with the variable names as row names or in
  a first column. Text keeps trailing zeros, so `decimals` can then be
  left out. Small asymmetries are symmetrized with a warning; large ones
  error. `p >= 2` is required. Off-diagonal `NA` entries (symmetric) are
  allowed and are freed to `[-1, 1]`: verdicts then hold for *every*
  possible value of the missing cells (an `inconsistent` is the stronger
  claim "inconsistent whatever the unreported values were").

- decimals:

  Decimal places the off-diagonals were rounded to: a single integer, or
  a `p x p` symmetric matrix for mixed-precision tables. Required unless
  `delta` is given or `R` is text, where it is counted in each cell.
  There is no default, because R drops trailing zeros (.50 becomes 0.5),
  so only the article can tell. Declaring too many decimals makes the
  box too narrow and can flag a valid table, so a warning is given if
  every reported value fits fewer decimals.

- delta:

  Optional absolute half-width(s) of the rounding box: a scalar or a
  `p x p` symmetric matrix. Overrides `decimals`; requires
  `rounding = "nearest"`.

- tau:

  Non-negative width of the precision-limited ambiguous zone. When
  neither the cheap tiers nor alternating projections certify a verdict,
  the result is `undecided` if the witness upper bound lies in
  `[0, tau]`, and a presumed (uncertified) `consistent` if it is larger.
  Defaults to `10 *` the (maximum) box half-width.

- rounding:

  The rule that produced the reported values: `"nearest"` (default;
  symmetric box of half-width `0.5 * 10^(-decimals)`), `"truncate"`
  (toward zero), `"floor"`, or `"ceiling"` (asymmetric boxes of width
  `10^(-decimals)`). Using the rule that actually generated the values
  is a soundness requirement: a mismatched symmetric box can exclude the
  true value and mislabel a valid matrix.

- sdp:

  When to call the semidefinite-programming fallback, which finds the
  largest smallest eigenvalue `t*` that any matrix in the box can have.
  `"fallback"` (default) runs it only when the quicker tiers leave the
  result `undecided` or consistent but uncertified; `"never"` skips it;
  `"always"` also attaches the solver's estimate `t_hat` to results the
  quicker tiers already decided (takes a few seconds for tables of 40 or
  more variables). The solver only proposes: a vector or matrix witness
  it suggests is accepted as `inconsistent` only if port's own
  floating-point-safe bound certifies it, and a PSD matrix it suggests
  is accepted as `consistent` only after clipping to the box and Rump
  verification.

- boundary_tol:

  Non-negative tolerance for the `boundary` flag. When the SDP tier can
  rigorously show that the attainable minimum eigenvalue `t*` lies in
  `[-boundary_tol, boundary_tol]` but neither side can be certified, the
  matrix is reported `consistent` with `boundary = TRUE` (generous to
  the authors) and a note explaining that consistency relies on a
  singular or near-singular fit. Default `1e-8`.

## Value

An object of class `corr_psd_check` (a list) with elements `verdict`,
`tier`, `certified`, `witness`, `margin`, `b_upper`, `delta` (maximum
half-width), `p`, `rounding`, `certified_matrix`, `detail`, `note`,
`boundary` (`TRUE` for the boundary case above), `bracket` (rigorous
lower and upper bounds on `t*` from the SDP tier, else `NA`), `t_hat`
(solver estimate of `t*`, else `NA`), `witness_matrix` (factor `W` of a
certified matrix witness `Z = WW'`, else `NULL`), and a summary of the
reported off-diagonal correlations `r_min`, `r_max`, `r_mean`, `r_sd`
(over the unique off-diagonal entries, excluding the unit diagonal and
any `NA` cells; `r_sd` is the sample SD, `NA` when fewer than two
correlations are present). See
[`certificate()`](https://ianhussey.github.io/port/reference/certificate.md)
and the print method.

## Details

The method is a verified witness-vector bound. For any test direction
`v`, the most PSD-favourable in-box matrix along `v` attains
`max_{X in box} v'Xv = v'Rv + delta*(||v||_1^2 - ||v||_2^2)`. If this
maximum is negative, no in-box matrix is PSD and `v` certifies
inconsistency. The evaluation of this quantity is bounded by a rigorous
a-priori floating-point error model (Higham 2002, Ch. 3), so the
inconsistency verdict does not depend on any solver tolerance.

## Verdicts, tiers and certification

- `inconsistent`:

  No PSD matrix exists in the rounding box. Reached at tier `precheck`
  (a reported entry is out of range even at its nearest box edge),
  `witness` (a test vector `v` gives a rigorously-negative upper bound
  `B_upper < 0`) or `pocs` (alternating projections find a vector or
  matrix witness with such a bound). Always certified.

- `consistent`:

  `certified = TRUE` when an explicit in-box matrix was verified PSD
  (Rump 2006) – a rigorous existence certificate. `certified = FALSE`
  marks a *presumed* consistent: the witness margin is comfortably
  positive but no in-box PSD matrix was exhibited, so the verdict means
  only "not shown inconsistent".

- `undecided`:

  The witness margin sits in the precision-limited ambiguous zone
  `[0, tau]` and alternating projections could certify neither an in-box
  PSD matrix nor an inconsistency.

## Rigor guarantee (and what it does not prove)

If `verdict == "inconsistent"`, then no PSD matrix exists in the
rounding box, subject to the stated floating-point error model (IEEE
double precision, round-to-nearest, unit roundoff
`u = .Machine$double.eps / 2`, with Higham `gamma_n` backward/forward
error bounds applied conservatively). The verdict does not rely on
solver tolerances. Equivalently: the reported values cannot be the
**complete-data, single-sample Pearson** correlation matrix of any
dataset, up to the stated rounding. The inference from there to a
reporting error requires ruling out legitimate generators of non-PSD
reported matrices – pairwise deletion (per-cell n),
polychoric/tetrachoric estimation, meta-analytically assembled cells, or
upstream disattenuation; large severities (see
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md))
are hard to explain by any of these. The complementary guarantee also
holds: because the bound is a sound over-estimate, a rounding box that
contains any PSD matrix can never be reported `inconsistent`.

## See also

[`certificate()`](https://ianhussey.github.io/port/reference/certificate.md),
[`check_witness()`](https://ianhussey.github.io/port/reference/check_witness.md),
[`check_corr_psd_batch()`](https://ianhussey.github.io/port/reference/check_corr_psd_batch.md)

## Examples

``` r
# Strongly inconsistent 3x3: r12 = r13 = 0.9, r23 = -0.9.
R <- matrix(c(1, 0.9, 0.9,
              0.9, 1, -0.9,
              0.9, -0.9, 1), 3, 3)
check_corr_psd(R, decimals = 2)
#> <corr_psd_check>
#>   verdict : INCONSISTENT  (no PSD matrix fits the rounding box)
#>   tier    : witness
#>   p       : 3      delta : 0.005
#>   corr    : min -0.9  max 0.9  mean 0.3  sd 1.04  (off-diagonal)
#>   margin  : B = -0.79  (B_upper = -0.79 < 0)
#>   witness : v = (0.577, -0.577, -0.577) 
#>   certificate: v'Rv + delta*(||v||_1^2 - ||v||_2^2) = -0.79 < 0
#>   caution : pairwise deletion, combined samples, meta-analytic assembly,
#>             polychoric or partial correlations, corrections for
#>             unreliability or range restriction, and zeros entered for
#>             non-significant values can also produce this; see README.

# A genuine correlation matrix rounded to 2dp is never inconsistent.
G <- round(cor(matrix(rnorm(200), ncol = 4)), 2)
check_corr_psd(G, decimals = 2)
#> <corr_psd_check>
#>   verdict : CONSISTENT    (certified: in-box PSD matrix exhibited)
#>   tier    : witness
#>   p       : 4      delta : 0.005
#>   corr    : min -0.08  max 0.4  mean 0.0533  sd 0.18  (off-diagonal)
#>   margin  : B_upper = 0.592  (>= 0: no inconsistency certificate)
#>   evidence: the reported matrix itself is PSD
```
