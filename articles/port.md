# Getting started: testing correlation matrices

``` r

library(port)
```

## What `port` is

`port` (Positive-semi-definiteness Of Rounded correlation *r* Tables) is
a trustworthiness-assessment / forensic-metascience tool, in the
tradition of GRIM, GRIMMER, and SPRITE. It asks whether a reported,
rounded Pearson correlation matrix is mathematically possible, and
therefore whether its numbers can be trusted as reported.

A correlation matrix is only valid if it is positive semidefinite (PSD).
Reported matrices in papers, though, are rounded: you see `0.62`, not
the real number behind it. So the honest question is not “is this exact
matrix PSD?” but

> given that every off-diagonal was rounded to `d` decimals, does any
> PSD matrix exist inside the rounding box around the reported values?

`port` answers that box question. Writing `delta = 0.5 * 10^(-d)`, the
box is `X_ii = 1`, and for `i != j`, `X_ij` in
`[R_ij - delta, R_ij + delta]` intersected with `[-1, 1]`. The verdict
is one of:

- `inconsistent`: no PSD matrix fits the box, so the reported values
  cannot be a genuine (complete-data, single-sample Pearson) correlation
  matrix (a rigorous certificate; this is the payload). The label
  follows the convention of other forensic tools such as GRIM;
- `consistent`: a PSD matrix in the box is exhibited (or none was ruled
  out);
- `undecided`: precision-limited; the box grazes the PSD boundary. This
  is rare, because an SDP fallback resolves nearly all of these. It
  flags matrices that fit only a singular matrix as `consistent` with
  `boundary = TRUE`.

## Checking a matrix

A genuine correlation matrix, rounded, comes back `consistent`:

``` r

R_ok <- matrix(c(1,    0.30, 0.20,
                 0.30, 1,    0.25,
                 0.20, 0.25, 1), 3, 3)
check_corr_psd(R_ok, decimals = 2)
#> <corr_psd_check>
#>   verdict : CONSISTENT    (certified: in-box PSD matrix exhibited)
#>   tier    : witness
#>   p       : 3      delta : 0.005
#>   corr    : min 0.2  max 0.3  mean 0.25  sd 0.05  (off-diagonal)
#>   margin  : B_upper = 0.699  (>= 0: no inconsistency certificate)
#>   evidence: the reported matrix itself is PSD
```

An inconsistent one comes back `inconsistent`. The classic case is a
“frustrated triangle”: variables 1 and 2 are both strongly correlated
with 3, yet reported as strongly *negatively* correlated with each
other.

``` r

R_bad <- matrix(c(1,    0.9,  0.9,
                  0.9,  1,   -0.9,
                  0.9, -0.9,  1), 3, 3)
res <- check_corr_psd(R_bad, decimals = 2)
res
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
```

### The certificate and the rigor guarantee

An `inconsistent` verdict carries a witness vector `v`: a direction
along which no in-box matrix has a nonnegative quadratic form, so none
can be PSD. Extract it with
[`certificate()`](https://ianhussey.github.io/port/reference/certificate.md):

``` r

certificate(res)
#> $witness
#> [1]  0.5774 -0.5774 -0.5774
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
```

The guarantee is that the verdict is floating-point-safe: the witness
quantity `v'Rv + delta * (||v||_1^2 - ||v||_2^2)` is evaluated with a
rigorous a-priori error bound (Higham 2002), so `inconsistent` never
rests on a solver tolerance. A corollary is soundness in the other
direction: because the bound is a sound over-estimate, a box that
contains any PSD matrix can never be reported `inconsistent`. In
particular a real correlation matrix rounded to `d` decimals is never a
false positive.

Every verdict also carries a `certified` flag. `inconsistent` is always
certified; a `consistent` is certified when an explicit in-box PSD
matrix was exhibited and Rump-verified, and marked presumed otherwise
(“not shown inconsistent”).

Be precise about what `inconsistent` proves: the reported values cannot
be the complete-data, single-sample Pearson correlation matrix of any
dataset, up to rounding. Genuinely non-PSD reported matrices can arise
legitimately, from pairwise deletion, polychoric/tetrachoric estimation,
meta-analytically assembled cells, or upstream disattenuation, so the
print enumerates these cautions, and the severity output (below) is the
discriminator: those mechanisms rarely produce violations far beyond the
rounding step.

A useful headline statistic folds the verdict and the severity into one
number in precision units, the smallest reporting imprecision that could
excuse the matrix:

``` r

excusable_delta(R_bad)
#> [1] 0.4
```

Here no conventional rounding could excuse the matrix: entries would
have to be mis-stated by more than ±0.4 each.

## From a printed table to numbers

The functions that test a table take only numbers.
[`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
turns a printed table into numbers and lists every change it makes:

``` r

printed <- data.frame(
  variable = c("1. Stress", "2. Mood", "3. Sleep"),
  c1 = c("(.85)", "-.42***", ".05***"),
  c2 = c("", "(.79)", ".25*"),
  c3 = c("", "", "(.81)")
)
tab <- parse_corr_table(printed)
#> Significance symbols read with the APA levels: * p < .05, ** p < .01, *** p < .001. Check the note under the table, and set `key` if it differs.
tab
#> <corr_table>  3 variables
#>   correlations : 3 of 3 cells
#>   decimals     : 2 
#>   significance : p < 0.001 (2 cells), p < 0.05 (1 cell) 
#>                  APA levels assumed, check the note under the table
#>   diagonal     : 0.85 0.79 0.81 
#>   changes, listed in `$changes`:
#>     parentheses removed (3)
#>     significance symbol moved to `sig` (3)
#>     empty upper triangle filled from the other triangle
#>     value on the diagonal moved to `diagonal` (3)
check_corr_psd(tab$R, decimals = tab$decimals)$verdict
#> [1] "consistent"
```

The table is possible, but it can still be wrong. Typing errors often
leave a possible table, so there are two more checks.
[`check_corr_input()`](https://ianhussey.github.io/port/reference/check_corr_input.md)
lists signs that values were mistyped, for example when two and three
decimals are mixed or a cell is exactly 0.
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
gives the same list as a warning.
[`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md)
compares the significance symbols with the correlations and the sample
size:

``` r

check_corr_stars(tab$R, tab$sig, n = 100, tails = 2, decimals = tab$decimals)
#> <corr_star_check>  INCONSISTENT
#>   1 of 3 tested cells do not fit their significance level
#>   levels: 0.001, 0.05; tails: 2
#>   (1,3) 1. Stress & 3. Sleep: r = 0.05 is too small for p < 0.001; p is 0.59 to 0.66
#>   Check these cells in the article: the correlation or its symbol may be
#>   wrong. Corrections for multiple tests and other tests than that of a
#>   Pearson correlation can also cause this.
```

A correlation of .05 cannot have p \< .001 with 100 people. The article
may print .50.

The article [Checking a printed table, step by
step](https://ianhussey.github.io/port/articles/checking-a-printed-table.html)
on the website explains these steps in full: other significance symbols,
tables with two samples, what to do about each warning, and how to read
flagged stars.

## Screening a corpus

[`check_corr_psd_batch()`](https://ianhussey.github.io/port/reference/check_corr_psd_batch.md)
runs the check over a list of matrices and returns a tidy table, useful
for screening many reported matrices at once.

``` r

mats <- list(ok = R_ok, frustrated_triangle = R_bad)
check_corr_psd_batch(mats, decimals = 2, quiet = TRUE)
#> # A tibble: 2 × 15
#>   id     verdict tier  certified boundary margin b_upper delta     p r_min r_max
#>   <chr>  <chr>   <chr> <lgl>     <lgl>     <dbl>   <dbl> <dbl> <int> <dbl> <dbl>
#> 1 ok     consis… witn… TRUE      FALSE     0.699   0.699 0.005     3   0.2   0.3
#> 2 frust… incons… witn… TRUE      FALSE    -0.79   -0.790 0.005     3  -0.9   0.9
#> # ℹ 4 more variables: r_mean <dbl>, r_sd <dbl>, t_hat <dbl>, message <chr>
```

## Localizing the fault

When a matrix is inconsistent,
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
asks where the problem is and how severe it is. Non-PSDness is a global
property, so a unique culprit is often under-identified; the tool
reports an honest localization class rather than inventing one. The
verdict is one of `cell`, `cell_tentative`, `triad`, `cell_ambiguous`,
`variable`, `joint`, `diffuse`, or `none`.

### A frustrated triangle is a `triad`

Fixing *any one* of the three correlations would resolve the violation,
so the fault is not separable to a single cell:

``` r

localize_psd_fault(R_bad, decimals = 2)
#> <corr_psd_fault>
#>   Inconsistent given rounding (delta = 0.005).
#>   Verdict: TRIAD - If only one value is wrong, it is one of these three cells (a triangle) 
#>     cells: (1,2), (1,3), (2,3) 
#>   With more errors than that, the cells or variable named here can be
#>   correct and the wrong ones elsewhere. Compare the whole table with its source.
#>   Structural: Substantive: no correlation matrix lies within rounding of the reported values (smallest correction is ~79x the rounding step), so it is not explained by rounding of a structural dependency. 
#>   Severity: largest single edit needed 0.395 (egregious, rounding cannot excuse it; delta = 0.005);
#>             total mass (Frobenius) 0.684; best achievable lambda_min -0.79.
#>   Excusable only by mis-reporting beyond +-0.4 per entry -- no conventional rounding precision could excuse it.
#>   Caution: rule out legitimate generators of non-PSD reported matrices
#>   first -- pairwise deletion (per-cell n), combined samples, meta-analytic
#>   assembly, polychoric or partial correlations, corrections for unreliability
#>   or range restriction, and zeros entered for non-significant values.
#>   (The required correction here is ~79x the rounding step, which those
#>   rarely produce.)
#>   - Not separable: any one of the three edits would resolve the violation. 
#>   - R^2 localizer: variable(s) {1, 2, 3} are over-determined by the others (R^2 > 100%) -- conditional on the other cells being correct.
```

### A single bad cell

Here one transcription-style error makes a 5-variable matrix
inconsistent. The tool localizes it to the offending cell, states the
interval that cell *should* have occupied, and how far beyond rounding
it must move:

``` r

R_cell <- matrix(c( 1,    0.56,  0.68,  0.05,  0.82,
                    0.56, 1,    -0.26, -0.31, -0.75,
                    0.68, -0.26, 1,    -0.18,  0.50,
                    0.05, -0.31, -0.18, 1,     0.27,
                    0.82, -0.75, 0.50,  0.27,  1), 5, 5, byrow = TRUE)
localize_psd_fault(R_cell, decimals = 2)
#> <corr_psd_fault>
#>   Inconsistent given rounding (delta = 0.005).
#>   Verdict: CELL - If only one value is wrong, it is this cell 
#>     cell (1,2): reported 0.56, but given the other cells (within rounding) it must lie in [-0.884, -0.243];
#>     required edit -0.798, far exceeding the 0.005 rounding tolerance.
#>   With more errors than that, the cells or variable named here can be
#>   correct and the wrong ones elsewhere. Compare the whole table with its source.
#>   Structural: Substantive: no correlation matrix lies within rounding of the reported values (smallest correction is ~42x the rounding step), so it is not explained by rounding of a structural dependency. 
#>   Severity: largest single edit needed 0.209 (egregious, rounding cannot excuse it; delta = 0.005);
#>             total mass (Frobenius) 0.392; best achievable lambda_min -0.459.
#>   Excusable only by mis-reporting beyond +-0.214 per entry -- no conventional rounding precision could excuse it.
#>   Caution: rule out legitimate generators of non-PSD reported matrices
#>   first -- pairwise deletion (per-cell n), combined samples, meta-analytic
#>   assembly, polychoric or partial correlations, corrections for unreliability
#>   or range restriction, and zeros entered for non-significant values.
#>   (The required correction here is ~42x the rounding step, which those
#>   rarely produce.)
#>   - The only cell that could explain the table alone, corroborated by the sparse correction and an inconsistent triple. 
#>   - R^2 localizer: variable(s) {1, 2} are over-determined by the others (R^2 > 100%) -- conditional on the other cells being correct.
```

### A joint fault (no single cell suffices)

Two independent inconsistencies mean no single edit repairs the matrix:

``` r

blk <- matrix(c(1, 0.92, 0.92, 0.92, 1, -0.92, 0.92, -0.92, 1), 3, 3)
R_joint <- matrix(0, 6, 6); R_joint[1:3, 1:3] <- blk; R_joint[4:6, 4:6] <- blk
diag(R_joint) <- 1
localize_psd_fault(R_joint, decimals = 2)$verdict
#> Warning: Check the input. 9 correlations are exactly 0, but only 0 are close to
#> it, so most are probably not real. Values that stand for blank or
#> non-significant cells must be NA. Cells: (1,4), (2,4), (3,4), (1,5), (2,5) and
#> 4 more.
#> [1] "joint"
```

### The raw evidence

Every verdict carries the full box-aware evidence behind it: per-cell
implied intervals (A), rounding-robust inconsistent triples (B),
leave-one-out (C), the sparse minimal correction (D), and the R² / VIF
variable localizer. Get it with
[`fault_evidence()`](https://ianhussey.github.io/port/reference/fault_evidence.md):

``` r

ev <- fault_evidence(localize_psd_fault(R_bad, decimals = 2))
names(ev)
#> [1] "sole_culprit_cells"   "inconsistent_triples" "lofo_restoring"      
#> [4] "sparse_support"       "rsquared"
```

The inconsistent-triple scan (component B) is also exposed on its own;
it is pure interval arithmetic and needs no solver:

``` r

inconsistent_triples(R_bad, decimals = 2)
#> # A tibble: 1 × 7
#>       i     j     k box_max_det var_i var_j var_k
#>   <int> <int> <int>       <dbl> <chr> <chr> <chr>
#> 1     1     2     3       -2.84 NA    NA    NA
```

## Benign causes come first

Non-PSDness is *often benign*. A composite score plus its subscores, or
a full set of category dummies, is exactly rank-deficient by
construction, not a sign of a data problem (van Tilburg & van Tilburg
2023; Lorenzo-Seva & Ferrando 2021). Beyond structure, whole classes of
reported matrices are legitimately non-PSD: pairwise-deletion tables
(each cell from different available cases), polychoric/tetrachoric
matrices, meta-analytically assembled cells, and already-disattenuated
matrices. For a forensic tool this matters, so every inconsistent result
carries a `structural` diagnosis that separates a benign near-boundary
rank-deficiency from a substantive over-the-boundary violation, and the
print lists the generators to rule out before inferring a reporting
error.

Here a composite equal to the sum of three subscores is nudged just past
the rounding boundary. The cellular verdict is `cell_ambiguous` (a small
change to any of several cells would repair it, so none can be singled
out), but the structural read names the likely cause:

``` r

Sig <- matrix(0.5, 3, 3); diag(Sig) <- 1
a <- c(1, 1, 1); r <- as.numeric(Sig %*% a) / sqrt(sum(a * (Sig %*% a)))
R_comp <- rbind(cbind(Sig, r), c(r, 1))
for (k in 1:3) R_comp[k, 4] <- R_comp[4, k] <- r[k] + 0.02   # nudge past the boundary
lf <- localize_psd_fault(round(R_comp, 2), decimals = 2)
lf$structural$severity_class
#> [1] "near-boundary"
lf$structural$pattern
#> [1] "composite"
```

Contrast this with the frustrated triangle, whose severity is far beyond
rounding:

``` r

localize_psd_fault(R_bad, decimals = 2)$structural$severity_class
#> [1] "substantive"
```

Severity, the `excusable_delta` scale, is the discriminator. A benign
near-boundary violation (composite-plus-subscores, pairwise deletion, or
meta-analytic assembly) needs only a whisker of extra imprecision to
excuse; a violation that would require corrections many times the
rounding step survives all of those excuses. At that substantive extreme
the remaining explanations are a transcription or data-extraction error
or, in the worst case, alteration or fabrication of the reported
results. `port` quantifies *where on that scale* a matrix sits and rules
out the benign generators first; it does not, on its own, adjudicate
intent.

## Plausibility, even when consistent

When a matrix passes the inconsistency test it can still sit implausibly
close to the boundary. For `consistent` matrices the result reports a
plausibility gradient: the per-variable reported-point R² and its
closest approach to the 100% ceiling. The exactly-singular composite
matrix (before the nudge) rounds to `consistent`, but one variable’s R²
exceeds 100% at face value:

``` r

R_exact <- round(rbind(cbind(Sig, r), c(r, 1)), 2)   # composite = sum of subscores
lf0 <- localize_psd_fault(R_exact, decimals = 2)
lf0$verdict        # "none": consistent given rounding
#> [1] "none"
lf0$plausibility$max_r2         # ... but a variable's reported-point R^2 exceeds 1
#> [1] 1.055
```

## Implied intervals and imputation

[`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
reports the interval a cell could occupy for the matrix to be valid,
given the others. Point it at a missing (`NA`) entry and it imputes the
interval that entry must have occupied, a forensic “impute and check”:

``` r

R_miss <- round(rbind(cbind(Sig, r), c(r, 1)), 2)
R_miss[1, 4] <- R_miss[4, 1] <- NA        # pretend this correlation was unreported
implied_interval(R_miss, decimals = 2)
#> # A tibble: 1 × 12
#>       i     j reported    lo    hi box_lo box_hi required_edit hold  status  
#>   <int> <int>    <dbl> <dbl> <dbl>  <dbl>  <dbl>         <dbl> <chr> <chr>   
#> 1     1     4       NA 0.255 0.825     NA     NA            NA box   feasible
#> # ℹ 2 more variables: var_i <chr>, var_j <chr>
```

## Rounding rules, mixed precision, and missing cells

The box must match how the numbers were actually produced. If a table
was truncated rather than rounded, the error is one-sided and up to
`10^(-d)`; a mismatched symmetric box can exclude the true value. Pass
the rule:

``` r

check_corr_psd(R_ok, decimals = 2, rounding = "truncate")$verdict
#> [1] "consistent"
```

Mixed-precision tables (say, one variable reported at 1 decimal) take a
`decimals` matrix:

``` r

dec <- matrix(2L, 3, 3); dec[1, ] <- dec[, 1] <- 1L
check_corr_psd(R_ok, decimals = dec)$verdict
#> [1] "consistent"
```

A symmetric `NA` cell is freed to `[-1, 1]`, so the verdict holds for
*every* value the missing entry could take. Freeing a cell can rescue a
matrix, or not, which is then the stronger claim “inconsistent whatever
the unreported value was”:

``` r

R_na <- R_bad; R_na[1, 2] <- R_na[2, 1] <- NA
check_corr_psd(R_na, decimals = 2)$verdict     # some value of (1,2) would work
#> [1] "consistent"

blk <- matrix(c(1, 0.92, 0.92, 0.92, 1, -0.92, 0.92, -0.92, 1), 3, 3)
J <- matrix(0, 6, 6); J[1:3, 1:3] <- blk; J[4:6, 4:6] <- blk; diag(J) <- 1
J[2, 3] <- J[3, 2] <- NA                        # free a cell of triangle 1
check_corr_psd(J, decimals = 2)$verdict         # triangle 2 still inconsistent
#> Warning: Check the input. 9 correlations are exactly 0, but only 0 are close to
#> it, so most are probably not real. Values that stand for blank or
#> non-significant cells must be NA. Cells: (1,4), (2,4), (3,4), (1,5), (2,5) and
#> 4 more.
#> [1] "inconsistent"
```

## Disattenuated correlations

Reported correlations are often corrected for measurement
(un)reliability, Spearman’s disattenuation,
`D_ij = R_ij / sqrt(rho_i · rho_j)`. Because reliabilities are ≤ 1 this
*inflates* every correlation, so a valid observed matrix can become an
inconsistent construct matrix under the reliabilities the authors
themselves report.
[`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
checks that, taking the rounding of both the correlations and the
reliabilities into account.

With a low reliability, the correction easily pushes correlations past
1:

``` r

R_obs <- matrix(c(1, 0.60, 0.55, 0.60, 1, 0.50, 0.55, 0.50, 1), 3, 3)
check_disattenuated_psd(R_obs, reliability = 0.34, decimals = 2,
                        reliability_decimals = 2, max_plausible_r = 0.9)
#> <corr_disattenuation_check>  mode: common 
#>   Observed matrix: consistent given rounding.
#>   Disattenuated (reliability = 0.34): INCONSISTENT.
#>     Largest corrected correlation (at reported values): 1.76.
#>     A corrected correlation exceeds 1: (1,2) disattenuates to 1.76; (1,3) disattenuates to 1.62; (2,3) disattenuates to 1.47 -- an inconsistent correlation.
#>     Scales that share items, such as a total and its subscales, also cause
#>     this: their errors are shared, and the correction does not hold.
#>     Sampling error alone can cause this when constructs correlate highly and n is small; give `n` to check.
#>     Valid only if reliability >= 0.601 (rounding-aware; boundary at exact reported values: 0.608) (it loses positive semidefiniteness below that); valid AND plausible only if >= 0.667.
#>     The reported 0.34 falls 0.26 short of the inconsistency boundary.
#>     (lambda_min(observed) = 0.392; max|r| = 0.600.)
```

`max_plausible_r` adds a third verdict level between `consistent` and
`inconsistent`: a corrected correlation above the cutoff (but ≤ 1) is
`consistent but implausible` rather than outright inconsistent. Two
supposedly distinct constructs correlating at 0.97 is a red flag, not a
mathematical contradiction:

``` r

check_disattenuated_psd(R_obs, reliability = 0.62, decimals = 2,
                        reliability_decimals = 2, max_plausible_r = 0.9)
#> <corr_disattenuation_check>  mode: common 
#>   Observed matrix: consistent given rounding.
#>   Disattenuated (reliability = 0.62): CONSISTENT BUT IMPLAUSIBLE.
#>     Largest corrected correlation (at reported values): 0.97.
#>     Valid, but a corrected correlation exceeds the plausibility cutoff 0.90: (1,2) disattenuates to 0.97.
#>     Valid only if reliability >= 0.601 (rounding-aware; boundary at exact reported values: 0.608) (it loses positive semidefiniteness below that); valid AND plausible only if >= 0.667.
#>     The reported 0.62 clears the inconsistency boundary by 0.02.
#>     (lambda_min(observed) = 0.392; max|r| = 0.600.)
```

The inconsistency can also bind on positive semidefiniteness rather than
on any single correlation exceeding 1, the subtler failure only this
tool catches.

These verdicts allow for rounding, not for sampling error. Corrected
correlations vary a lot between small samples, so a sound study of
closely related constructs can end up past 1. Give the sample size `n`,
and if possible the number of `items` per scale, to check whether
sampling error alone could explain an invalid matrix:

``` r

R_two <- matrix(c(1, 0.72, 0.72, 1), 2, 2)
check_disattenuated_psd(R_two, reliability = 0.7, decimals = 2,
                        reliability_decimals = 2, n = 80, items = 4)
#> <corr_disattenuation_check>  mode: common 
#>   Observed matrix: consistent given rounding.
#>   Disattenuated (reliability = 0.70): WITHIN SAMPLING ERROR.
#>     Largest corrected correlation (at reported values): 1.03.
#>     A corrected correlation exceeds 1: (1,2) disattenuates to 1.03 -- an inconsistent correlation.
#>     Scales that share items, such as a total and its subscales, also cause
#>     this: their errors are shared, and the correction does not hold.
#>     Sampling error can explain this: 47.2% of valid samples of n = 80 look at least this bad.
#>     Valid only if reliability >= 0.715 (rounding-aware; boundary at exact reported values: 0.720) (it loses positive semidefiniteness below that).
#>     The reported 0.70 falls 0.01 short of the inconsistency boundary.
#>     (lambda_min(observed) = 0.280; max|r| = 0.720.)
```

Many tables print the reliabilities on the diagonal. Leave them there
and use `reliability = "diagonal"`. Variables with a 1 or an empty cell
on the diagonal, such as age, are not corrected. Check the note under
the table first: some tables print the square root of the average
variance extracted (AVE) there, which is not a reliability.

``` r

R_alpha <- matrix(c(.81, .60, .20, .60, .74, .15, .20, .15, NA), 3, 3)
check_disattenuated_psd(R_alpha, reliability = "diagonal", decimals = 2,
                        reliability_decimals = 2)
#> <corr_disattenuation_check>  mode: per_variable 
#>   Observed matrix: consistent given rounding.
#>   Disattenuated (per-variable reliabilities (min 0.74)): CONSISTENT.
#>     Not corrected, because their reliability is 1 or was not given: variable(s) 3.
#>     Largest corrected correlation (at reported values): 0.77.
#>     Valid only if reliability >= 0.596 (rounding-aware; boundary at exact reported values: 0.602) (it loses positive semidefiniteness below that).
#>     (Thresholds shown are for the common-reliability model; per-variable critical reliabilities are a separate step.)
#>     (lambda_min(observed) = 0.398; max|r| = 0.600.)
```

When reliabilities are not reported, pass `reliability = NULL` to get
the critical reliability: how reliable the measures would have had to be
for the disattenuation to be valid. An optional `plausible_floor` turns
that into a reachability statement against what the measures could
realistically attain:

``` r

check_disattenuated_psd(R_obs, reliability = NULL, decimals = 2,
                        max_plausible_r = 0.9, plausible_floor = 0.3)
#> <corr_disattenuation_check>  mode: critical 
#>   Observed matrix: consistent given rounding.
#>   Critical reliability: the disattenuated matrix is valid only for reliability >= 0.601 (rounding-aware; boundary at exact reported values: 0.608) (it loses positive semidefiniteness below that).
#>   It is also *plausible* (all corrected |r| <= 0.90) only for reliability >= 0.667.
#>   Taking 0.300 as the lowest reliability these measures plausibly attain, the whole range [0.300, 0.601) yields an INCONSISTENT construct matrix: unless every measure was unusually reliable (>= 0.601), the disattenuation cannot be valid.
#>   (lambda_min(observed) = 0.392; max|r| = 0.600.)
```

The critical reliability is governed by the observed matrix’s smallest
eigenvalue: `rho*_psd = 1 − lambda_min(R)`, with a second constraint
`rho*_range = max|R_ij|` (below which a corrected correlation exceeds
1). The inconsistency side reuses the same witness/Rump engine as
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
so it carries the same floating-point guarantee.

## A note on the engine

Everything above uses one self-contained numerical engine: a verified
witness-vector bound and a one-sided Cholesky test (Rump 2006) for the
rigorous sides, projections onto convex sets (POCS) and a small
interior-point solver for semidefinite programs as the search for both,
and interval arithmetic for the triple scan. No external solver is
needed. The solver only proposes: its solutions are accepted only after
the same rigorous checks. See the package README for the full method
provenance and references.
