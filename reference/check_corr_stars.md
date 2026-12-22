# Check significance levels against the correlations and the sample size

The p-value of a Pearson correlation follows from r and n. This function
checks whether the significance level that a table claims for each
correlation, usually with stars, is possible for the printed correlation
and sample size. It finds errors that leave the matrix possible, such as
a misplaced decimal point (.05 for .50), which
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
often misses.

## Usage

``` r
check_corr_stars(
  R,
  sig,
  n,
  tails,
  decimals = NULL,
  delta = NULL,
  levels = NULL,
  rounding = c("nearest", "truncate", "floor", "ceiling")
)
```

## Arguments

- R:

  The reported correlation table: a symmetric matrix or data frame of
  numbers with ones on the diagonal and at least 2 variables. Use `NA`,
  in both triangles, for cells that were not reported. They are freed to
  `[-1, 1]`: verdicts then hold for *every* possible value of the
  missing cells (an `inconsistent` is the stronger claim "inconsistent
  whatever the unreported values were"). A value outside `[-1, 1]` is an
  error, since it was typed or read wrongly. For a table as it is
  printed, with text, stars or one empty triangle, use
  [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
  first.

- sig:

  The significance level that each cell claims, a symmetric matrix: .05
  for p \< .05, 1 for "not significant", `NA` if the table does not say.
  [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
  returns it as `sig`.

- n:

  The sample size: one number, the smallest and the largest if it
  differs between cells (`c(180, 200)`), or a matrix with one per cell.

- tails:

  2 or 1, for two-tailed or one-tailed tests. There is no default,
  because the wrong number flags correct tables. If the article does not
  say, use `c(1, 2)`: a cell is then flagged only if it fits neither.

- decimals:

  Decimal places the off-diagonals were rounded to: a single integer, or
  a `p x p` symmetric matrix for mixed-precision tables. Required unless
  `delta` is given. There is no default, because R drops trailing zeros
  (.50 becomes 0.5), so only the article can tell. Declaring too many
  decimals makes the box too narrow and can flag a valid table, so a
  warning is given if every reported value fits fewer decimals.

- delta:

  Optional absolute half-width(s) of the rounding box: a scalar or a
  `p x p` symmetric matrix. Overrides `decimals`; requires
  `rounding = "nearest"`.

- levels:

  All levels that the table marks, such as `c(.05, .01, .001)`. `NULL`
  (default) uses those that occur in `sig`.

- rounding:

  The rule that produced the reported values: `"nearest"` (default;
  symmetric box of half-width `0.5 * 10^(-decimals)`), `"truncate"`
  (toward zero), `"floor"`, or `"ceiling"` (asymmetric boxes of width
  `10^(-decimals)`). Using the rule that actually generated the values
  is a soundness requirement: a mismatched symmetric box can exclude the
  true value and mislabel a valid matrix.

## Value

A list of class `corr_star_check` with

- `verdict`: `"inconsistent"` if any cell is, otherwise `"consistent"`;

- `cells`: a data frame with one row per cell above the diagonal: `i`,
  `j`, `r`, `sig`, `p_min` and `p_max` (the possible p-values),
  `verdict` (`"consistent"`, `"inconsistent"`, or `"not tested"` for
  cells without a correlation, level or sample size), `problem`
  (`"r too small"` or `"r too large"` for the level), and the names
  `var_i` and `var_j`;

- `levels`, `tails` and `rounding`: the settings used.

## Details

A cell is `inconsistent` only if no value that rounds to the printed
correlation, and no sample size in the given range, gives a p-value that
fits the claim.

## What a level claims

If a table uses the levels .05, .01 and .001, a correlation marked .01
claims .001 \<= p \< .01: with a smaller p-value it would have the next
mark. A correlation that is not significant (1 in `sig`) claims p \>=
.05. Only levels that occur in `sig` are used for this, unless you give
`levels`.

## Before reading a flag as an error

One flagged cell among many that fit points to a typing error in that
cell, in the correlation or in its symbol. Many flagged cells usually
mean that an assumption is wrong: the key, the sample size, or the
number of tails. Other causes are p-values corrected for multiple tests,
other kinds of correlation or test (Spearman, partial, multilevel,
bootstrap), and pairwise deletion with a sample size that differs more
than stated. Cells close to a limit can also be flagged if the article
used Fisher's z instead of the t-test.

## See also

[`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md),
which reads the symbols;
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
The tutorial [Checking a printed table, step by
step](https://ianhussey.github.io/port/articles/checking-a-printed-table.html).

## Examples

``` r
R <- matrix(c(1,   .42, .05,
              .42, 1,   .25,
              .05, .25, 1), 3, 3)
# .42 and .05 marked p < .001, .25 marked p < .05
sig <- matrix(c(NA,   .001, .001,
                .001, NA,   .05,
                .001, .05,  NA), 3, 3)
check_corr_stars(R, sig, n = 100, tails = 2, decimals = 2)
#> <corr_star_check>  INCONSISTENT
#>   1 of 3 tested cells do not fit their significance level
#>   levels: 0.001, 0.05; tails: 2
#>   (1,3): r = 0.05 is too small for p < 0.001; p is 0.59 to 0.66
#>   Check these cells in the article: the correlation or its symbol may be
#>   wrong. Corrections for multiple tests and other tests than that of a
#>   Pearson correlation can also cause this.
```
