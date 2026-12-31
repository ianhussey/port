# port: Positive-semi-definiteness Of Rounded correlation Tables

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21434236.svg)](https://doi.org/10.5281/zenodo.21434236)

`port` is a forensic meta-science R package for conducting
trustworthiness assessments on reported rounded Pearson’s *r*
correlation matrices.

Given a reported correlation matrix whose off-diagonal entries have been
rounded to a fixed number of decimals, it decides whether any positive
semidefinite (PSD) matrix is consistent with the resulting rounding box.
When no PSD matrix fits the box, the reported matrix cannot be a genuine
correlation matrix, and the method labels the matrix “inconsistent”
(following the terminology employed by other forensic meta-science
methods such as GRIM).

## The problem

A reported correlation matrix `R` (`p × p`, symmetric, unit diagonal)
has its off-diagonals rounded to `d` decimals. Let `δ = 0.5·10⁻ᵈ` (or a
user-supplied absolute `δ`). This induces a rounding box of candidate
true matrices `X`:

    X_ii = 1                    (exactly)
    X_ij ∈ [R_ij − δ, R_ij + δ] ∩ [−1, 1]     (i ≠ j)

Question: Does there exist a symmetric `X` in this box that is PSD?

| answer | verdict |
|----|----|
| no such `X` | **`inconsistent`** (a genuine correlation matrix cannot round to `R`) |
| some `X` exists | **`consistent`** |
| can’t tell at this precision | **`undecided`** |

## The method

Verified witness-vector bound. For any test direction `v ≠ 0`, the most
PSD-favourable in-box matrix along `v` gives, *exactly*,

    max_{X in box}  vᵀ X v  =  vᵀRv  +  δ·(‖v‖₁² − ‖v‖₂²).

Clipping the box to `[−1, 1]` only shrinks it, so ignoring that clip
keeps this an upper boundm which is sound for inconsistency. If this
maximum is negative, then no in-box matrix has a nonnegative quadratic
form along `v`, so none is PSD, and `v` is the certificate:

    vᵀRv + δ·(‖v‖₁² − ‖v‖₂²) < 0   ⟹   INCONSISTENT.

The algorithm takes `v` from the smallest eigenvector of `R` (plus cheap
coordinate-pair and 3×3-submatrix directions that connect to the exact
minor conditions), and reports the most inconsistency-favourable one.
`v` need not be an exact eigenvector: it is only a *test direction*, so
its inaccuracy never invalidates the certificate.

### Tiers

1.  `witness`: the rigorous bound above (primary path, all `p`).
2.  `pocs`: a self-contained escalation (alternating projections onto
    the box and the PSD cone) used when the cheap tiers settle nothing.
    It finds an in-box PSD matrix or, from the gap between the two sets,
    an inconsistency certificate; see below.

## The rigor guarantee

If `verdict == "inconsistent"`, then no PSD matrix exists in the
rounding box, subject to the stated floating-point error model.

The verdict does not depend on any solver tolerance. Because the witness
bound `B = vᵀRv + δ·(‖v‖₁² − ‖v‖₂²)` is a short computation, its
rounding error is bounded *a priori* with standard
backward/forward-error analysis (Higham, *Accuracy and Stability of
Numerical Algorithms*, 2002, Ch. 3), using the `γₙ = n·u/(1 − n·u)`
bounds with unit roundoff `u = .Machine$double.eps/2`. That error bound
is added as slack, so the reported `B_upper` rigorously exceeds the true
real-arithmetic maximum. Inconsistency is declared only when
`B_upper < 0`. R offers no portable rounding-mode control, so this
a-priori slack approach, not directed rounding, is the intended design.

A corollary of soundness: because `B_upper` over-estimates the true
maximum, a rounding box that contains any PSD matrix can never be
reported `inconsistent`. In particular, a genuine PSD correlation matrix
rounded to `d` decimals always leaves the original inside the box, so it
is never a false positive. (The package’s property test checks exactly
this over thousands of random PSD matrices.)

### What inconsistency does and does not prove

The precise claim behind an `inconsistent` verdict is:

> the reported values cannot be the complete-data, single-sample Pearson
> correlation matrix of any dataset, up to the stated rounding.

Reasons for port-inconsistent results include the following, which may
or may not be reported in the article. Inferences made on the basis of
port results may rely on assumptions about the results-generating
processing.

- **pairwise deletion**: each correlation computed on different
  available cases; the assembled matrix need not be PSD;
- **polychoric / tetrachoric estimation**: estimated cell-by-cell and
  famously non-positive-definite in ordinary use;
- **meta-analytically assembled matrices**: each cell pooled from a
  different set of studies (the standard MASEM situation);
- **upstream disattenuation**: some papers report reliability-corrected
  matrices, which may legitimately leave the PSD cone;

The `severity` / `excusable_delta` output is the discriminator: these
mechanisms typically produce small violations, so an inconsistency that
would require corrections tens of times the rounding step survives all
of these excuses, while a near-boundary violation does not. The
inconsistent-verdict print enumerates these cautions, and
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
asks the analyst to confirm the matrix is Pearson, complete-case,
single-sample, and uncorrected before reading the flag forensically.

port-inconsistent results can also have more problematic causes,
including errors and research integrity issues (e.g., negligent,
reckless, or intentional alteration of the reported results, or
fabrication of the results).

### One headline number: the excusable imprecision

`excusable_delta(R)` returns the smallest uniform reporting half-width
at which the box admits a PSD matrix: the verdict and the severity
folded into one statistic in precision units. The matrix is inconsistent
at precision `δ` if `excusable_delta(R) > δ`, and a value like `0.4`
reads as *“inconsistent with any correlation matrix unless each entry
were mis-stated by more than ±0.4: no conventional rounding could excuse
it.”* The same quantity appears in
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)’s
severity and print.

### Verdict certification

Every result carries a `certified` flag. `inconsistent` is always
certified (a witness vector). A `consistent` with `certified = TRUE`
exhibits a Rump-verified in-box PSD matrix; `certified = FALSE` marks a
presumed consistent (“not shown inconsistent”: the witness margin is
comfortably positive but no certificate was found). The print labels the
two cases explicitly.

### Rounding rules, mixed precision, and missing cells

[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
also supports:

- **asymmetric rounding rules**:
  `rounding = "truncate" / "floor" / "ceiling"` builds the correct
  one-sided box of width `10^(-d)`. Using the rule that actually
  produced the values is a soundness requirement: a mismatched symmetric
  box can exclude the true value and mislabel a valid matrix (this is
  demonstrated in validation Sim 2);
- **per-cell precision**: `decimals` (or `delta`) may be a `p × p`
  matrix for mixed-precision tables, here and in the other functions
  that take `decimals`;
- **missing cells**: symmetric `NA` off-diagonals are freed to
  `[-1, 1]`, so a verdict holds for *every* value the missing entries
  could take; an `inconsistent` with missing cells is the stronger claim
  “inconsistent whatever the unreported values were”.

### From a printed table to numbers

The functions that test a table take only numbers. They stop at text, at
a cell given in one triangle only, and at values outside -1 to 1 (35 for
.35), and warn about values that look mistyped. They never repair
anything.

[`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
does the tidying. It reads one triangle or both, typographic minus
signs, dashes, significance symbols and the variable names, counts the
decimals of each cell, and lists every change so that you can compare it
with the article:

``` r

printed <- read.csv("table2.csv", colClasses = "character")
tab <- parse_corr_table(printed, key = c("*" = .05, "**" = .01))
tab$changes
check_corr_psd(tab$R, decimals = tab$decimals)
```

The tutorial [Checking a printed table, step by
step](https://ianhussey.github.io/port/articles/checking-a-printed-table.html)
goes through this and the next check with a complete example.

### Do the stars fit?

The p-value of a Pearson correlation follows from r and
n. [`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md)
flags cells whose significance symbol is not possible for the printed
correlation and sample size. It finds errors that leave the matrix
possible, such as a misplaced decimal point:

``` r

check_corr_stars(tab$R, tab$sig, n = 120, tails = 2, decimals = tab$decimals)
```

Take the key, n and the number of tails from the article. If one of them
is wrong, many correct cells are flagged.

### Known failure case: false precision from Excel

Declaring too many decimals can make a valid table `inconsistent`,
because the rounding ranges become too narrow. Excel makes this mistake
easy, **above all if your own code counts the digits to fill in
`decimals`.**

Excel stores .29 as `0.28999999999999998`, although the cell shows 0.29.
The extra digits appear when the value is read as text, for example with
`readxl::read_excel(col_types = "text")`, or when a column mixes numbers
with dashes or stars. Code that counts digits then finds 17 decimals
instead of 2.
[`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
rounds such values to 15 significant digits, with a warning, before it
counts decimals, and the tests stop if `decimals` is above 15, but your
own code may not, and a value such as 9 would pass.

``` r

# Two subscales and their total: valid, and printed with two decimals
R <- matrix(c(1,   .30, .81,
              .30, 1,   .81,
              .81, .81, 1), 3, 3)
check_corr_psd(R, decimals = 2)$verdict
#> [1] "consistent"

# The same values with all the digits that Excel stores
x <- sprintf("%.17g", R[upper.tri(R)])
x
#> [1] "0.29999999999999999" "0.81000000000000005" "0.81000000000000005"
count_decimals <- function(x) max(nchar(sub("^[^.]*\\.?", "", x)))
count_decimals(x)   # wrong
#> [1] 17
check_corr_psd(R, decimals = 9)$verdict   # any number above 2 is wrong here
#> [1] "inconsistent"

# Round the false digits away before counting
count_decimals(as.character(signif(as.numeric(x), 15)))
#> [1] 2
```

There may be no warning. To avoid the problem:

- **Take `decimals` from the article**, not from the file, and pass it
  explicitly: `decimals = 2`.
- **If you must count digits**, round to 15 significant digits first, as
  above, and look at the result. More than three or four decimals is
  almost never what an article printed.
- **Remember that Excel also drops zeros at the end**: .50 becomes 0.5.
  A count per cell is then too low, which cannot flag a valid table but
  can miss an error. Zeros can be kept by formatting the cells as text
  before typing the values.

## The consistent side: verified in-box PSD matrix

Consistency is certified constructively: the tool exhibits an explicit
in-box matrix (the reported matrix itself; the box-edge matrix shrunk
toward the diagonal; the box-clipped PSD projection of `R`) and verifies
it PSD with a one-sided Cholesky test (Rump, *Verification of positive
definiteness*, BIT 46:433–452, 2006): `A` is provably PSD if
`chol(A − c·I)` completes, where `c` rigorously bounds the Cholesky
backward error. Any success is a rigorous proof that a PSD matrix exists
in the box.

When neither the witness search nor a cheap construction succeeds, the
result escalates to a self-contained projections-onto-convex-sets (POCS)
search: alternating Euclidean projections onto the box and onto the PSD
cone (tightened by a small margin `μ` for a strictly positive-definite
result). For two closed convex sets this converges to a point in their
intersection whenever one exists; the recovered in-box matrix is then
independently Rump-verified before a `consistent` verdict is accepted. A
failure to find a verifiable point is never itself read as
inconsistency.

**Inconsistency from the projection gap.** The same iteration also
proves inconsistency. When the box and the PSD cone do not meet,
alternating projections converge to their closest pair of points (Cheney
& Goldstein 1959), and the difference between those points separates the
two sets. That difference is the negative part of the current in-box
matrix, `Z = Σ |λₖ| vₖvₖᵀ` over its negative eigenvalues, so it is PSD
by construction, and it is accepted as a matrix witness only if the
rigorous bound on `max ⟨Z, X⟩` over the box is negative. No external
solver is needed: all 830 inconsistent MetaBUS tables are certified this
way or by the vector search. What remains uncertified is reported
`undecided` when the witness margin lies in `[0, τ]` (default
`τ = 10·δ`), and as a presumed `consistent` above it.

**SDP fallback.** A matrix still `undecided` (or consistent but
uncertified) after these tiers goes to a semidefinite program for the
smallest eigenvalue `t*` attainable in the box (Jaulin & Henrion 2005;
Hladík 2018). It is solved by a primal-dual interior-point method
(Helmberg et al. 1996) written in R, so no other package is needed. The
solver only proposes; it never decides. Its dual eigenvector, or a
matrix witness `Z = WWᵀ` when the dual has rank \> 1, is accepted as
`inconsistent` only if port’s own floating-point-safe bound certifies
it. Its primal matrix is accepted as `consistent` only after clipping to
the box and Rump verification. If both sides can only be bracketed
within `boundary_tol` (default `1e-8`) of zero, the verdict is
`consistent` with `boundary = TRUE`: the reported values fit only a
singular or numerically singular matrix (a composite reported with its
components, dummies, ipsative scores), and a note says so. Control this
with `sdp = "fallback"` (default), `"never"` or `"always"` (also attach
the solver estimate `t_hat`). The other tiers settle nearly all tables,
so it runs only for those that fit only a singular or nearly singular
matrix: 1 of the 1,461 non-PSD MetaBUS tables, which it certifies
consistent.

## Documentation

The website, <https://ianhussey.github.io/port/>, has the function
reference, a [step-by-step tutorial on checking a printed
table](https://ianhussey.github.io/port/articles/checking-a-printed-table.html),
and articles on testing correlation matrices, on why rounded tables need
a weak-PSD test, on diagnosing an inconsistent table, and on generating
realistic correlation matrices.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("ianhussey/port")
```

There are no hard third-party dependencies beyond `tibble` (for the
batch helper’s output).

## Usage

See also the vignette in the R package
([`vignette("port")`](https://ianhussey.github.io/port/articles/port.md))
and the [articles on the
website](https://ianhussey.github.io/port/articles/).

``` r

library(port)

# A strongly inconsistent 3x3: r12 = r13 = 0.9, r23 = -0.9.
R <- matrix(c(1,   0.9,  0.9,
              0.9, 1,   -0.9,
              0.9, -0.9, 1), 3, 3)

check_corr_psd(R, decimals = 2)
#> <corr_psd_check>
#>   verdict : INCONSISTENT  (no PSD matrix fits the rounding box)
#>   tier    : witness
#>   p       : 3      delta : 0.005
#>   margin  : B = -0.79  (B_upper = -0.79 < 0)
#>   witness : v = (0.5774, -0.5774, -0.5774)
#>   certificate: v'Rv + delta*(||v||_1^2 - ||v||_2^2) = -0.79 < 0

# Accessor for the certificate.
certificate(check_corr_psd(R, decimals = 2))

# A genuine correlation matrix rounded to 2dp is never inconsistent.
G <- round(cor(matrix(rnorm(400), ncol = 4)), 2)
check_corr_psd(G, decimals = 2)$verdict
#> [1] "consistent"
```

### Screening a corpus

``` r

R_ok <- matrix(c(1,    0.30, 0.20,
                 0.30, 1,    0.25,
                 0.20, 0.25, 1), 3, 3)
mats <- list(good = R_ok, bad = R)
check_corr_psd_batch(mats, decimals = 2)
#> # A tibble: 2 x 15
#>   id    verdict      tier    certified boundary margin b_upper delta     p
#>   <chr> <chr>        <chr>   <lgl>     <lgl>     <dbl>   <dbl> <dbl> <int>
#> 1 good  consistent   witness TRUE      FALSE     0.699   0.699 0.005     3
#> 2 bad   inconsistent witness TRUE      FALSE    -0.79   -0.79  0.005     3
#> # 6 more variables: r_min, r_max, r_mean, r_sd, t_hat, message
```

The batch helper logs how often the POCS escalation tier fired: it is
expected to be rare, since the cheap rigorous tiers settle most cases.

## Fault localization

When a matrix is inconsistent-given-rounding,
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
supports semi-automated inference about where the non-PSDness comes from
and how severe it is. Non-PSD is a *global* property, so a unique
culprit is generally under-identified: the tool reports an honest
localization class and never manufactures a single culprit when the
evidence only supports a set.

Everything is box-aware: every feasibility/interval computation respects
the rounding box, never the reported point values. Independent,
box-aware components feed a deterministic ruleset:

- **A. per-cell interval / sole culprit**: for each cell, the interval
  it could take given the others within rounding; a nonempty interval
  marks a sole-culprit candidate with a `required_edit` beyond rounding.
- **B. inconsistent triples**: triples whose 3×3 box-max determinant is
  provably negative, via a sound interval bound on
  `det = (1−b²)(1−c²) − (a−bc)²`. Pure arithmetic; exposed on its own as
  [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md).
- **C. leave-one-out**: variables whose removal restores feasibility.
- **D. sparse correction / severity**: the smallest set of cells whose
  joint correction restores feasibility, plus severity measures.
- **R² localizer**: per-variable squared multiple correlation (van
  Tilburg & van Tilburg 2023): variables that are over-determined by the
  others (`R² > 100%`). Implemented as the regression-residual **witness
  direction** `v = (M₋ᵢ⁻¹cᵢ ; −1)`, for which `vᵀMv = 1 − R²ᵢ`, so it
  reuses the box-witness bound exactly: no interval determinant, no
  verified inversion. A variable-level voter, not an arbiter; clean
  blame requires a PD complement.

The verdict is one of `cell`, `cell_tentative`, `triad`,
`cell_ambiguous`, `variable`, `joint`, `diffuse`, or `none`.

### Causes: benign structural vs substantive violation

Non-PSDness is *often benign*: a composite plus its subscores, or a full
set of category dummies, is exactly (rank-)deficient by construction
(van Tilburg & van Tilburg 2023; Lorenzo-Seva & Ferrando 2021). For a
forensic tool the report must surface these before anything that reads
as a data-integrity inference. Every inconsistent result carries a
`structural` diagnosis that separates a benign near-boundary
rank-deficiency from a substantive over-the-boundary violation (using
the severity relative to the rounding step) and names the likely
generator (ipsative / composite / localized) from the near-dependency
direction.

``` r

# A composite ~ its subscores, nudged just past the rounding boundary:
localize_psd_fault(Cn, decimals = 2)
#>   Verdict: CELL_AMBIGUOUS - If only one value is wrong, it is one of these cells
#>   Structural: The matrix sits within rounding of a singular (boundary)
#>     correlation matrix. The near-dependency has one variable opposite a cluster
#>     of {1, 2, 3, 4}, consistent with a composite built from its subscores.
#>     Structural rank-deficiency of this kind is often a benign modelling
#>     artifact, not evidence of a data problem (van Tilburg & van Tilburg 2023;
#>     Lorenzo-Seva & Ferrando 2021).
#>   Severity: largest single edit needed 0.0117 (beyond rounding; delta = 0.005) ...
```

When a matrix is consistent, the result reports a `plausibility`
gradient, the per-variable reported-point `R²` and its closest approach
to the 100% ceiling, so “passes but sits at 96%” (or “exceeds 100% at
face value but survives rounding”) is visible without implying a
verdict.

### Implied intervals and single-cell imputation

[`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
gives the interval a cell could occupy for the matrix to be valid,
letting the others take any value that rounds to the reported one
(`empty` when they are themselves inconsistent). `hold = "points"` holds
them at their reported values instead (a fast closed form, van Tilburg &
van Tilburg 2023). Use it only for exact values: a valid table is often
not PSD as printed, for example when it contains a composite and its
parts. Pointed at a genuinely missing (`NA`) entry, it imputes the
interval that entry must have occupied.

**Same engine.** The localizer reuses the base package’s primitives
throughout: a small built-in interior-point solver and POCS as the
*search* (finding feasible points, intervals and severities) and the
witness bound + Rump verification as the *certificates*. Inconsistency
sub-claims (an empty per-cell interval; “removal still inconsistent”; an
inconsistent triple; an over-determined variable) are sound; feasibility
sub-claims exhibit a Rump-verified witnessing matrix. Pass
`verify = FALSE` to skip the certification and run search-based only. No
CVXR or other optimizer is required.

**Scope.** This is a *forensic, post-hoc, rounding-aware* tool: it
interrogates only the cells actually present in a given reported matrix.
It deliberately does not import van Tilburg & van Tilburg’s design-time
arguments, that a correlation structure is inconsistent because of
*unmeasured population* variables, or the “add a variable and it becomes
inconsistent” construction, which concern populations and hypotheses
rather than a specific reported matrix.

## Disattenuated correlations

Correlations corrected for measurement (un)reliability,
`D_ij = R_ij / sqrt(rho_i·rho_j)`, are *inflated*, so a valid observed
matrix can become an inconsistent construct matrix under the
reliabilities the authors report.
[`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
decides whether the disattenuated matrix is inconsistent (no PSD matrix
fits, or a corrected correlation exceeds 1), consistent but implausible
(a corrected correlation exceeds a `max_plausible_r` cutoff, e.g. 0.9,
but stays ≤ 1), or consistent, taking the rounding of both the
correlations and the reliabilities into account. If the reliabilities
are printed on the diagonal of the table, leave them there and use
`reliability = "diagonal"`. When reliabilities are unreported it returns
the critical reliability `rho* = max(1 − lambda_min(R), max|R_ij|)`, how
reliable the measures must have been, with an optional plausibility
floor for a reachability statement. Alongside the point closed form, the
tool reports a box-sound critical reliability (`rho_inconsistent_box`,
located by bisection over the rigorous box witness): the certified
statement “the disattenuation is inconsistent for any common reliability
below X *even allowing for rounding*”, which is the number quoted in the
print and used for the headroom. The inconsistency side reuses the same
witness/Rump engine, so it carries the same floating-point guarantee. By
default it allows for rounding only: when constructs correlate highly
and samples are small, a sound study can fail this check. Pass the
sample size `n` to test whether sampling error alone could explain it;
the verdict is then `within sampling error`. See the vignette for worked
examples.

## Shiny app

A point-and-click app reads a correlation matrix from a `.csv` or Excel
file, tests it, and shows where an inconsistency comes from. **[Open the
app](https://ianhussey.github.io/port/app/)**: it runs entirely in your
browser, so your data never leaves your computer. The first start
downloads R and the packages, so it can take a minute.

You can also run it from R with
[`run_app()`](https://ianhussey.github.io/port/reference/run_app.md).
This needs a few suggested packages (e.g. ‘shiny’);
[`run_app()`](https://ianhussey.github.io/port/reference/run_app.md)
tells you which are missing.

## API

| function | purpose |
|----|----|
| `parse_corr_table(table, key = NULL, unmarked, triangle)` | turn a printed table into numbers: correlations, decimals and significance level per cell, and the diagonal, with a list of every change |
| `check_corr_psd(R, decimals = NULL, delta = NULL, tau = NULL, rounding = "nearest")` | main entry point; needs `decimals` or `delta`, which may be per-cell matrices, `NA` cells are freed, asymmetric rounding rules supported; returns a `corr_psd_check` with a `certified` flag |
| `certificate(x)` | extract the witness vector and margin |
| `check_witness(R, witness, ...)` | check a given witness vector against a table, without any search → tibble |
| `excusable_delta(R)` | smallest reporting imprecision that could excuse the matrix (verdict + severity in precision units) |
| `check_corr_psd_batch(mats, ...)` | screen a list of matrices, with one setting for all or one per table → tibble |
| `check_corr_input(R, decimals, reliability)` | list signs that the table was typed or read wrongly, even if it is consistent |
| `check_corr_stars(R, sig, n, tails, decimals, ...)` | test whether the significance level of each cell is possible for its correlation and sample size |
| `localize_psd_fault(x, verify = TRUE, sparse_k = 3, rounding = "nearest", ...)` | localize the fault in an inconsistent matrix, under any of the rounding rules; returns a `corr_psd_fault` |
| `fault_evidence(x)` | the raw A–D + R² evidence behind a `corr_psd_fault` |
| `inconsistent_triples(R, decimals, ...)` | standalone component B (rounding-robust inconsistent triples) → tibble |
| `implied_interval(R, cells, ...)` | interval a cell could occupy; imputes a missing (`NA`) entry → tibble |
| `localize_psd_fault_batch(mats, ...)` | localize over a list of matrices → tibble |
| `disattenuate(R, reliability)` | Spearman reliability disattenuation `D_ij = R_ij/sqrt(rho_i·rho_j)` |
| `check_disattenuated_psd(R, reliability, ..., max_plausible_r, n, rounding)` | is the disattenuated matrix inconsistent / consistent but implausible / consistent, rounding-aware, and with `n` also allowing for sampling error; or the critical reliability when unreported |
| `gen_clustered(p, n = NULL, seed = NULL, details = FALSE, mean_r = NULL, ...)` | simulate a realistic correlation matrix (calibrated clustered-constructs model), optionally with a given mean correlation; `details = TRUE` returns loadings, Φ, membership, table-level draws, population matrix, n and seed |
| `gen_clustered_high_loadings(p, ...)`, `gen_clustered_composite(p, ...)` | near-boundary stress-test variants |
| `gen_onion(p, eta = 1)` | LKJ correlation matrix by the onion method |
| `gen_model_error(x, target_rmsea = 0.05, ...)` | add model error at a target RMSEA/CFI to a `gen_clustered(details = TRUE)` draw (needs the suggested package fungible) |
| [`perturb_sign_flip()`](https://ianhussey.github.io/port/reference/perturb_transcription.md), [`perturb_decimal_shift()`](https://ianhussey.github.io/port/reference/perturb_transcription.md), [`perturb_p_hack()`](https://ianhussey.github.io/port/reference/perturb_qrp.md), [`perturb_mediation()`](https://ianhussey.github.io/port/reference/perturb_qrp.md), [`perturb_fabricate()`](https://ianhussey.github.io/port/reference/perturb_qrp.md), … | perturb a matrix with transcription errors, p-hacking or fabrication, with a record of every change (for power simulations) |

## Simulating realistic correlation matrices

[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
draws correlation matrices like the ones published in applied psychology
and management: variables load on a few correlated constructs, with
moderate and varying loadings and some reverse-keyed variables, and
tables differ in how related their constructs are. The defaults were
calibrated on the MetaBUS tables that port finds consistent.
[`gen_clustered_high_loadings()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
and
[`gen_clustered_composite()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
are near-boundary stress tests, and
[`gen_onion()`](https://ianhussey.github.io/port/reference/gen_onion.md)
draws LKJ (onion-method) matrices. With `mean_r`,
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
draws a table with a given mean correlation (exact in the population
matrix) whose other features follow the calibrated generator. With
`details = TRUE` the generators also return the loadings, construct
correlations, construct membership, table-level parameters, population
matrix, n and seed. See the article [“Generating realistic correlation
matrices”](https://ianhussey.github.io/port/articles/realistic-matrices.html)
for how they compare with other generators.

## Provenance of the methods

This package assembles established results from verified numerical
computing; the table records what was drawn from each source, and what
is original here.

| Method (module) | Source | What was used |
|----|----|----|
| **Verified certificate of infeasibility.** The inconsistency verdict is a rigorous certificate that the semidefinite feasibility problem “does a PSD matrix exist in the rounding box?” is *infeasible*, made independent of any solver tolerance by bounding all floating-point rounding *a priori* (no rounding-mode control). | Jansson, Chaykin & Keil (2008); Jansson (2009): the verified-SDP paradigm | The strategy: post-process an approximate/heuristic direction into a rigorous infeasibility verdict via a-priori error bounds instead of trusting a solver’s “infeasible” status. (That a dual direction certifies primal infeasibility is classical SDP duality; Jansson’s contribution is the *verified* version.) |
| A-priori floating-point error bounds `γₙ = nu/(1−nu)` for the witness quadratic form (`R/rigor.R`, `R/witness.R`, `R/box.R`), and the Cholesky backward-error bound behind the PSD test | Higham (2002), *Accuracy and Stability of Numerical Algorithms* | The γₙ inner-product / quadratic-form error bounds and the Cholesky backward-error bound used to size the rigorous slack. |
| Verified positive semidefiniteness by a one-sided Cholesky of `A − cI` (`R/verify.R`) | Rump (2006) | The test itself and the constant `c` that bounds the Cholesky rounding error. |
| Consistency search, inconsistency certificates and feasibility oracle by alternating projection onto the box and the PSD cone; nearest-correlation-matrix helper (`R/pocs.R`, `R/box.R`, `R/localize-sparse.R`) | Higham (2002, *IMA J. Numer. Anal.*); Cheney & Goldstein (1959) | Alternating projection onto the PSD cone and the unit-diagonal set (Higham’s nearest-correlation-matrix iteration); convergence of projections onto two convex sets (Cheney–Goldstein). |
| Fault-localization layer: the R² / VIF variable localizer, the per-cell implied-interval closed form, single-cell imputation, the plausibility gradient, and the benign-vs-substantive causes taxonomy (`R/localize-rsquared.R`, `R/localize-causes.R`, `R/implied-interval.R`) | van Tilburg & van Tilburg (2023); Lorenzo-Seva & Ferrando (2021) | The squared-multiple-correlation inconsistency criterion and its VIF / determinant identities (V1–V2); the closed-form per-cell interval (V3); single-unknown solving / imputation (V8); the consistency-vs-plausibility gradient (V4); and the taxonomy of benign structural causes to surface before any integrity inference (V5–V6). Realized on this package’s box-aware witness/POCS engine rather than via matrix inversion or interval determinants (see below). |

**Original to this package** (derivations, not taken from the above):
the closed-form box quadratic-form maximum `v'Rv + δ(‖v‖₁²−‖v‖₂²)` and
its use as a box-aware witness; the witness-polishing fixed point
(alternate the most PSD-favourable in-box matrix along `v` with its
bottom eigenvector: sound by construction, since every iterate is
re-evaluated through the rigorous bound); the sound interval determinant
bound `det = (1−b²)(1−c²) − (a−bc)²` for the inconsistent-triple scan;
the certificate-screened search for the smallest set of cells to
correct; the excusable-imprecision statistic; the tiered checker and
localization ruleset; and the observation that van Tilburg’s R²\>1
criterion is the regression-residual witness vector `v = (M₋ᵢ⁻¹cᵢ ; −1)`
(since `vᵀMv = 1 − R²ᵢ`), which is what lets the R² localizer reuse the
existing box-witness rigor model instead of an interval determinant or a
verified inverse. These residual directions also seed the main witness
search.

## References

- W. Cheney and A. A. Goldstein (1959), “Proximity maps for convex
  sets,” *Proceedings of the American Mathematical Society*,
  10(3):448–450. [doi:10.2307/2032864](https://doi.org/10.2307/2032864)
- N. J. Higham (2002), “Computing the nearest correlation matrix—a
  problem from finance,” *IMA Journal of Numerical Analysis*,
  22(3):329–343.
  [doi:10.1093/imanum/22.3.329](https://doi.org/10.1093/imanum/22.3.329)
- N. J. Higham (2002), *Accuracy and Stability of Numerical Algorithms*,
  2nd ed., SIAM. (chapter 10 on Cholesky Factorization)
- C. Jansson, D. Chaykin, and C. Keil (2008), “Rigorous error bounds for
  the optimal value in semidefinite programming,” *SIAM Journal on
  Numerical Analysis*, 46(1):180–200.
  [doi:10.1137/050622870](https://doi.org/10.1137/050622870)
- C. Jansson (2009), “On verified numerical computations in convex
  programming,” *Japan Journal of Industrial and Applied Mathematics*,
  26(2–3):337–363.
  [doi:10.1007/BF03186539](https://doi.org/10.1007/BF03186539)
- U. Lorenzo-Seva and P. J. Ferrando (2021), “Not positive definite
  correlation matrices in exploratory item factor analysis: causes,
  consequences and a proposed solution,” *Structural Equation Modeling*,
  28(1):138–147.
  [doi:10.1080/10705511.2020.1735393](https://doi.org/10.1080/10705511.2020.1735393)
- C. Helmberg, F. Rendl, R. J. Vanderbei & H. Wolkowicz (1996), “An
  interior-point method for semidefinite programming,” *SIAM Journal on
  Optimization*, 6(2):342–361.
  [doi:10.1137/0806020](https://doi.org/10.1137/0806020)
- M. Hladík (2018), “Positive semidefiniteness and positive definiteness
  of a linear parametric interval matrix,” in *Constraint Programming
  and Decision Making: Theory and Applications*, Springer.
  [doi:10.1007/978-3-319-61753-4_11](https://doi.org/10.1007/978-3-319-61753-4_11)
- L. Jaulin & D. Henrion (2005), “Contracting optimally an interval
  matrix without loosing any positive semi-definite matrix is a
  tractable problem,” *Reliable Computing*, 11(1):1–17.
  [doi:10.1007/s11155-005-5939-3](https://doi.org/10.1007/s11155-005-5939-3)
- S. M. Rump (2006), “Verification of positive definiteness,” *BIT
  Numerical Mathematics*, 46(2):433–452.
  [doi:10.1007/s10543-006-0056-1](https://doi.org/10.1007/s10543-006-0056-1)
- W. A. P. van Tilburg and L. J. A. van Tilburg (2023), “Inconsistent
  hypotheses and effect-size limits,” *Advances in Methods and Practices
  in Psychological Science*, 6(4).
  [doi:10.1177/25152459231197605](https://doi.org/10.1177/25152459231197605)

## Suggested citation

Hussey, I. (2026). port: Positive-semi-definiteness Of Rounded
correlation Tables. \[Computer software\]
<https://github.com/ianhussey/port>
[doi:10.5281/zenodo.21434236](https://doi.org/10.5281/zenodo.21434236).

## License

Code is MIT licenced © Ian Hussey (2026)

Text and images are CC BY 4.0 (see above citation)
