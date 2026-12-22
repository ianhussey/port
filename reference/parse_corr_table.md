# Read a correlation table as it is printed

Turns a printed correlation table into numbers: the correlations, the
number of decimals of each cell, and the significance level that each
cell claims. The functions that test a table, such as
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
take only numbers, so a table with text, symbols or one empty triangle
goes through this function first.

## Usage

``` r
parse_corr_table(
  table,
  key = NULL,
  unmarked = c("unknown", "ns"),
  triangle = c("both", "lower", "upper")
)
```

## Arguments

- table:

  The table, as a data frame or matrix, with text or numbers. The
  variable names can be in the first column. Remove other columns, such
  as means and standard deviations.

- key:

  The significance level of each symbol, as a named vector such as
  `c("+" = .10, "*" = .05, "**" = .01)`. `NULL` (default) uses the APA
  levels. `"ignore"` removes all symbols without reading them; `sig` is
  then empty.

- unmarked:

  What a value without a symbol means: `"unknown"` (default), or `"ns"`
  if the table marks all significant correlations.

- triangle:

  Which triangle to read. `"both"` (default) uses the one that is
  filled, and stops if both are filled and differ. Use `"lower"` or
  `"upper"` if they hold different things, such as two samples.

## Value

A list of class `corr_table`:

- `R`: the correlations, a symmetric matrix with ones on the diagonal
  and `NA` for empty cells;

- `decimals`: the number of decimals of each cell, a matrix, or `NULL`
  if the table has numbers rather than text;

- `sig`: the significance level of each cell, a matrix: the level of its
  symbol, 1 for "not significant", and `NA` if the table does not say;

- `diagonal`, `diagonal_decimals`: the values printed on the diagonal
  and their decimals, with 1 and `Inf` for empty cells. `NULL` if there
  are only ones;

- `changes`: a data frame with every change (`row`, `col`, `from`, `to`,
  `change`). Changes to a whole triangle have `NA` as `row` and `col`;

- `key`: the levels used, and `key_assumed`: whether the APA default was
  used;

- `notes`: what to check in the article.

## Details

Every change to a cell is listed in `changes`. Compare it with the
article before you use the result.

## What it changes

- Significance symbols after a value are removed, and their level goes
  to `sig`.

- Characters that look like a minus sign, a decimal point or a space are
  replaced.

- Dashes and `NA` are read as empty cells, and so is "ns" without a
  value.

- Values with more than 15 significant digits are rounded to 15, with a
  warning. Excel stores .29 as `0.28999999999999998`.

- An empty triangle is filled from the other one.

- The diagonal is set to 1. Other values there, such as reliabilities,
  go to `diagonal`.

It does not guess. A cell that is not a number, or a symbol that is not
in the key, is an error. Impossible values such as 35 (for .35) or 2.12
(for -.12, in the text of some PDFs) stay as they are, and the functions
that test a table stop at them.

## Significance symbols

The default key is that of the APA: `*` for p \< .05, `**` for p \< .01
and `***` for p \< .001. A message says so when it was used, because
some articles use other levels, and a wrong key makes correct tables
look wrong in
[`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md).
Take the key from the note under the table.

Different characters for the same symbol count as one: the many Unicode
asterisks as `*`, and crosses as a dagger. A `+` is read as a dagger,
unless the key has both.

A value without a symbol says nothing by itself, because some tables
mark only selected results. With `unmarked = "ns"` you state that the
table marks all significant correlations. Values without a symbol are
then claimed to be not significant.

## Decimals

The decimals are counted in each cell, so the values must be text: use
`read.csv(file, colClasses = "character")`. Numbers have lost the zeros
at their end. Excel drops these zeros too (.50 becomes 0.5). If no value
ends in zero, the count is probably too low, and a warning says so. Then
use the number of decimals printed in the article.

## See also

[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
[`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md),
[`check_corr_input()`](https://ianhussey.github.io/port/reference/check_corr_input.md).
The tutorial [Checking a printed table, step by
step](https://ianhussey.github.io/port/articles/checking-a-printed-table.html).

## Examples

``` r
printed <- data.frame(
  variable = c("1. Stress", "2. Mood", "3. Sleep"),
  `1` = c("(.85)", "-.42***", ".10"),
  `2` = c("", "(.79)", ".25*"),
  `3` = c("", "", "-"),
  check.names = FALSE
)
tab <- parse_corr_table(printed)
#> Significance symbols read with the APA levels: * p < .05, ** p < .01, *** p < .001. Check the note under the table, and set `key` if it differs.
tab
#> <corr_table>  3 variables
#>   correlations : 3 of 3 cells
#>   decimals     : 2 
#>   significance : p < 0.001 (1 cell), p < 0.05 (1 cell) 
#>                  APA levels assumed, check the note under the table
#>   diagonal     : 0.85 0.79 1.00 
#>   changes, listed in `$changes`:
#>     read as an empty cell (1)
#>     parentheses removed (2)
#>     significance symbol moved to `sig` (2)
#>     empty upper triangle filled from the other triangle
#>     value on the diagonal moved to `diagonal` (2)
#>     empty cells on the diagonal set to 1
check_corr_psd(tab$R, decimals = tab$decimals)
#> <corr_psd_check>
#>   verdict : CONSISTENT    (certified: in-box PSD matrix exhibited)
#>   tier    : witness
#>   p       : 3      delta : 0.005
#>   corr    : min -0.42  max 0.25  mean -0.0233  sd 0.352  (off-diagonal)
#>   margin  : B_upper = 0.473  (>= 0: no inconsistency certificate)
#>   evidence: the reported matrix itself is PSD

# The reliabilities on the diagonal
check_disattenuated_psd(tab$R, tab$diagonal, decimals = tab$decimals,
                        reliability_decimals = tab$diagonal_decimals)
#> <corr_disattenuation_check>  mode: per_variable 
#>   Observed matrix: consistent given rounding.
#>   Disattenuated (per-variable reliabilities (min 0.79)): CONSISTENT.
#>     Not corrected, because their reliability is 1 or was not given: variable(s) 3 (3. Sleep).
#>     Largest corrected correlation (at reported values): 0.51.
#>     Valid only if reliability >= 0.527 (rounding-aware; boundary at exact reported values: 0.537) (it loses positive semidefiniteness below that).
#>     (Thresholds shown are for the common-reliability model; per-variable critical reliabilities are a separate step.)
#>     (lambda_min(observed) = 0.463; max|r| = 0.420.)

# Do the stars fit the correlations and the sample size?
check_corr_stars(tab$R, tab$sig, n = 80, tails = 2, decimals = tab$decimals)
#> <corr_star_check>  CONSISTENT
#>   0 of 2 tested cells do not fit their significance level (1 not tested)
#>   levels: 0.001, 0.05; tails: 2
```
