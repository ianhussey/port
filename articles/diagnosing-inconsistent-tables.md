# Diagnosing an inconsistent table

``` r

library(port)

# Read a correlation table transcribed from an article, with both triangles filled in.
read_table <- function(file) {
  as.matrix(read.csv(file, row.names = 1, check.names = FALSE))
}
```

[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
tells you *whether* a reported table is possible. When it says
`inconsistent`, the next questions are *where* the problem is, *how
large* it is, and *what kind* of problem it is. This article works
through four real tables, transcribed from published articles and
checked against the PDFs. They were among the MetaBUS tables that port
flagged. Each shows a different kind of result.

A non-PSD matrix is a global property, so a single culprit is often not
identifiable.
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
therefore reports a *localization class* (`cell`, `triad`,
`cell_ambiguous`, `variable`, `joint`, `diffuse`) and never names a
single cell unless the evidence supports one. Every claim it makes
allows for rounding: “inconsistent” sub-claims are certified, and
“feasible” sub-claims come with a verified matrix.

## A single wrong cell: a sign typo

Haar & Spell (2009, *International Journal of Human Resource
Management*, 20(8), Table 1) report job satisfaction and turnover
intentions as correlated +.79.

``` r

haar <- read_table("diagnosing/haar_spell_2009.csv")
colnames(haar)[9:10]
#> [1] "Job Satisfaction"    "Turnover Intentions"
haar[9, 10]
#> [1] 0.79
check_corr_psd(haar, decimals = 2)$verdict
#> Warning: Check the input. 1 correlation is exactly 0. Values that stand for blank or
#> non-significant cells must be NA. Cells: (3,4) Total Hours Worked & Organizational Size.
#> [1] "inconsistent"
localize_psd_fault(haar, decimals = 2)
#> Warning: Check the input. 1 correlation is exactly 0. Values that stand for blank or
#> non-significant cells must be NA. Cells: (3,4) Total Hours Worked & Organizational Size.
#> <corr_psd_fault>
#>   Inconsistent given rounding (delta = 0.005).
#>   Verdict: CELL - If only one value is wrong, it is this cell 
#>     cell (9,10) Job Satisfaction & Turnover Intentions: reported 0.79, but given the other cells (within rounding) it must lie in [-0.95, 0.00408];
#>     required edit -0.781, far exceeding the 0.005 rounding tolerance.
#>   With more errors than that, the cells or variable named here can be
#>   correct and the wrong ones elsewhere. Compare the whole table with its source.
#>   Structural: Substantive: no correlation matrix lies within rounding of the reported values (smallest correction is ~37x the rounding step), so it is not explained by rounding of a structural dependency. 
#>   Severity: largest single edit needed 0.186 (egregious, rounding cannot excuse it; delta = 0.005);
#>             total mass (Frobenius) 0.478; best achievable lambda_min -0.554.
#>   Excusable only by mis-reporting beyond +-0.191 per entry -- no conventional rounding precision could excuse it.
#>   Caution: rule out legitimate generators of non-PSD reported matrices
#>   first -- pairwise deletion (per-cell n), combined samples, meta-analytic
#>   assembly, polychoric or partial correlations, corrections for unreliability
#>   or range restriction, and zeros entered for non-significant values.
#>   (The required correction here is ~37x the rounding step, which those
#>   rarely produce.)
#>   - The only cell that could explain the table alone, corroborated by the sparse correction and an inconsistent triple. 
#>   - R^2 localizer: variable(s) {9 (Job Satisfaction), 10 (Turnover Intentions)} are over-determined by the others (R^2 > 100%) -- conditional on the other cells being correct.
```

port attributes the problem to one cell. Given all the other cells
(within rounding), the job satisfaction × turnover intentions
correlation must lie between about −.95 and 0. A reported +.79 is far
outside that range, and four triples involving the same two variables
are inconsistent on their own:

``` r

implied_interval(haar, cells = cbind(9, 10), decimals = 2)
#> Warning: Check the input. 1 correlation is exactly 0. Values that stand for blank or
#> non-significant cells must be NA. Cells: (3,4) Total Hours Worked & Organizational Size.
#> # A tibble: 1 × 12
#>       i     j reported     lo      hi box_lo box_hi required_edit hold  status var_i var_j
#>   <int> <int>    <dbl>  <dbl>   <dbl>  <dbl>  <dbl>         <dbl> <chr> <chr>  <chr> <chr>
#> 1     9    10     0.79 -0.950 0.00408  0.785  0.795        -0.781 box   feasi… Job … Turn…
inconsistent_triples(haar, decimals = 2)
#> Warning: Check the input. 1 correlation is exactly 0. Values that stand for blank or
#> non-significant cells must be NA. Cells: (3,4) Total Hours Worked & Organizational Size.
#> # A tibble: 4 × 7
#>       i     j     k box_max_det var_i                var_j            var_k              
#>   <int> <int> <int>       <dbl> <chr>                <chr>            <chr>              
#> 1     1     9    10    -0.0677  Tenure               Job Satisfaction Turnover Intentions
#> 2     2     9    10    -0.00742 Age                  Job Satisfaction Turnover Intentions
#> 3     7     9    10    -0.863   Distributive Justice Job Satisfaction Turnover Intentions
#> 4     8     9    10    -0.945   Job Autonomy         Job Satisfaction Turnover Intentions
```

The obvious explanation is a dropped minus sign: with −.79 the table is
a valid correlation matrix (smallest eigenvalue +0.13).
[`excusable_delta()`](https://ianhussey.github.io/port/reference/excusable_delta.md)
gives a single number for how bad the table is: the rounding half-width
that would be needed to make it consistent. Here it is about .19,
against .005 for two-decimal rounding.

``` r

excusable_delta(haar)
#> Warning: Check the input. 1 correlation is exactly 0. Values that stand for blank or
#> non-significant cells must be NA. Cells: (3,4) Total Hours Worked & Organizational Size.
#> [1] 0.191
```

## An inconsistent triangle

Martin-Krumm et al. (2003, *Personality and Individual Differences*,
35(7), Table 1) report three correlations among a second success
expectation, state anxiety and percentage of rebound that cannot all be
true.

``` r

mk <- read_table("diagnosing/martin_krumm_2003.csv")
localize_psd_fault(mk, decimals = 2)
#> <corr_psd_fault>
#>   Inconsistent given rounding (delta = 0.005).
#>   Verdict: TRIAD - If only one value is wrong, it is one of these three cells (a triangle) 
#>     cells: (6,7) Success expect 2 & State Anxiety, (6,8) Success expect 2 & Percentage of rebound, (7,8) State Anxiety & Percentage of rebound 
#>   With more errors than that, the cells or variable named here can be
#>   correct and the wrong ones elsewhere. Compare the whole table with its source.
#>   Structural: Substantive: no correlation matrix lies within rounding of the reported values (smallest correction is ~16x the rounding step), so it is not explained by rounding of a structural dependency. 
#>   Severity: largest single edit needed 0.0804 (egregious, rounding cannot excuse it; delta = 0.005);
#>             total mass (Frobenius) 0.18; best achievable lambda_min -0.212.
#>   Excusable only by mis-reporting beyond +-0.0854 per entry -- no conventional rounding precision could excuse it.
#>   Caution: rule out legitimate generators of non-PSD reported matrices
#>   first -- pairwise deletion (per-cell n), combined samples, meta-analytic
#>   assembly, polychoric or partial correlations, corrections for unreliability
#>   or range restriction, and zeros entered for non-significant values.
#>   (The required correction here is ~16x the rounding step, which those
#>   rarely produce.)
#>   - Not separable: any one of the three edits would resolve the violation. 
#>   - R^2 localizer: variable(s) {7 (State Anxiety), 8 (Percentage of rebound)} are over-determined by the others (R^2 > 100%) -- conditional on the other cells being correct.
```

Here port does not pick one cell, because changing any one of the three
would fix the table. That is the honest answer: the numbers alone cannot
say which one is wrong. The source check found anxiety × rebound = +.56,
which is likely a sign typo (with −.56 the table is valid). Telling
which of the three is wrong needs substantive knowledge or the raw data.

## No small explanation: pairwise deletion and country-level variables

Hyun et al. (2015, *International Journal of Human Resource Management*,
26(6), Table 1) combine subsidiary-level variables with country-level
institutional indicators assigned to each subsidiary, and the text says
correlations were computed with pairwise deletion.

``` r

hyun <- read_table("diagnosing/hyun_2015.csv")
loc <- localize_psd_fault(hyun, decimals = 2)
#> Warning: Check the input. 1 correlation is exactly 0. Values that stand for blank or
#> non-significant cells must be NA. Cells: (6,8) Subsidiary age & GDP.
loc
#> <corr_psd_fault>
#>   Inconsistent given rounding (delta = 0.005).
#>   Verdict: JOINT - No single cell explains it; these cells together could 
#>     cells: (9,12) Population & Property right protection, (13,15) Law and order & (Control of) corruption, (14,15) Bureaucracy quality & (Control of) corruption 
#>   With more errors than that, the cells or variable named here can be
#>   correct and the wrong ones elsewhere. Compare the whole table with its source.
#>   Structural: Substantive: no correlation matrix lies within rounding of the reported values (smallest correction is ~14x the rounding step), so it is not explained by rounding of a structural dependency. 
#>   Severity: largest single edit needed 0.0693 (egregious, rounding cannot excuse it; delta = 0.005);
#>             total mass (Frobenius) 0.25; best achievable lambda_min -0.296.
#>   Excusable only by mis-reporting beyond +-0.0743 per entry -- no conventional rounding precision could excuse it.
#>   Caution: rule out legitimate generators of non-PSD reported matrices
#>   first -- pairwise deletion (per-cell n), combined samples, meta-analytic
#>   assembly, polychoric or partial correlations, corrections for unreliability
#>   or range restriction, and zeros entered for non-significant values.
#>   (The required correction here is ~14x the rounding step, which those
#>   rarely produce.)
#>   - Requires simultaneous correction of >= 2 cells; no single cell suffices.
```

The verdict is `diffuse`: no single cell, triad or variable explains the
problem, and leaving out any one variable does not fix it. The
inconsistent triples all involve the country-level indicators (property
rights, law and order, bureaucracy quality, corruption, population,
geographic distance):

``` r

tr <- inconsistent_triples(hyun, decimals = 2)
#> Warning: Check the input. 1 correlation is exactly 0. Values that stand for blank or
#> non-significant cells must be NA. Cells: (6,8) Subsidiary age & GDP.
tr$variables <- apply(tr[, c("i", "j", "k")], 1, function(v) paste(colnames(hyun)[v], collapse = " / "))
tr[, c("variables", "box_max_det")]
#> # A tibble: 4 × 2
#>   variables                                                                 box_max_det
#>   <chr>                                                                           <dbl>
#> 1 Population / Law and order / (Control of) corruption                          -0.127 
#> 2 Geographic distance / Law and order / (Control of) corruption                 -0.161 
#> 3 Property right protection / Law and order / (Control of) corruption           -0.0674
#> 4 Property right protection / Bureaucracy quality / (Control of) corruption     -0.0638
```

That points to the block of country-level variables rather than to a
single typo. In the source check, that block alone was already non-PSD
(smallest eigenvalue −0.30). Country scores assigned to subsidiaries in
many countries, combined with pairwise deletion, mean that different
correlations rest on different sets of cases. The matrix is then no
longer the correlation matrix of any one data set, and nothing
guarantees that it is PSD. This is why every `inconsistent` result comes
with a caution to rule out pairwise deletion, polychoric or tetrachoric
correlations, correlations pooled from different sources, and
disattenuation before reading the result as an error. The table alone
cannot say whether this one is benign. The print also notes that a
correction 14 times the rounding step is larger than those causes
usually produce. `fault_evidence(loc)` returns all the ranked evidence
behind the verdict.

## Consistent, but only just: composites

Gunia et al. (2011, *Journal of Applied Psychology*, 96(4), Table 3)
report coded questions, coded answers and their sum (“Q&A”), and
likewise for two other codes. A sum of variables is perfectly predicted
by its parts, so the true matrix is singular. As printed, the table has
a slightly negative eigenvalue:

``` r

gunia <- read_table("diagnosing/gunia_2011.csv")
min(eigen(gunia, symmetric = TRUE, only.values = TRUE)$values)
#> [1] -0.00412
check_corr_psd(gunia, decimals = 2)$verdict
#> [1] "consistent"
localize_psd_fault(gunia, decimals = 2)
#> <corr_psd_fault>
#>   localization: NONE - Matrix is 'consistent' given rounding; localization not applicable. 
#>   Plausibility: variable 2 (Coded questions) has reported-point R^2 = 106.7% -- exceeds 100% at the exact reported values, but consistent within rounding.
```

port finds it consistent: a valid matrix lies within rounding of the
printed values. The localizer still reports that one variable is
predicted by the others with R² above 100% at face value. That warns
that the table sits on the boundary, as composites (and exhaustive sets
of dummy variables) do by construction, without implying an error.

## A checklist

1.  **Check:** `check_corr_psd(R, decimals = d)`. Use the precision
    actually printed, cell by cell if it varies, and mark missing cells
    as `NA`.
2.  **Localize:** `localize_psd_fault(R, decimals = d)` for the class,
    the cells or variables, and the severity.
    [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md),
    [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
    and
    [`fault_evidence()`](https://ianhussey.github.io/port/reference/fault_evidence.md)
    show the details.
3.  **Measure:** `excusable_delta(R)` gives the rounding half-width that
    would be needed to excuse the table. Compare it with δ = 0.5 ×
    10^(−d).
4.  **Rule out benign causes:** pairwise deletion or varying n,
    composites and exhaustive dummy sets, correlations of different
    types (polychoric, latent, disattenuated), and variables measured at
    a different level (country scores assigned to individuals).
5.  **Go to the source:** in the MetaBUS checks, about half of the
    flagged tables were extraction errors in the database (mostly
    dropped minus signs, misread digits, shifted columns), and the rest
    were problems in the printed tables themselves (sign typos, swapped
    columns, impossible dummy correlations, pairwise deletion). A `cell`
    or `triad` verdict tells you which numbers to compare first.
