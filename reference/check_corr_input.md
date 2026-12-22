# Check a correlation table for typing and reading errors

Lists signs that a table was typed or read wrongly, whether or not they
make it inconsistent. Most such errors leave a table that is still
possible, so
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
alone does not reveal them. All functions that test a table run the same
checks and give one warning; use this function to see the list, or to
check a table before testing it.

## Usage

``` r
check_corr_input(R, decimals = NULL, reliability = NULL)
```

## Arguments

- R:

  A correlation table, as for
  [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
  Text keeps the trailing zeros that numbers lose, so it allows one more
  check.

- decimals:

  Number of decimals the table was printed with, one number or a matrix
  with one per cell. `NULL` (default) skips the check for values with
  more decimals.

- reliability:

  Optional reliabilities, one or one per variable, or `"diagonal"` if
  they are on the diagonal of `R`.

## Value

A data frame of class `corr_input_check` with one row per problem and
the columns `check`, `severity`, `cells` (row and column numbers, with
the names if there are any) and `message`. It has no rows if nothing was
found.

## Details

A listed problem is a reason to look at the source again, not proof of
an error.

## Checks

Problems with severity `"error"` have to be solved before the table can
be tested:

- `names_order`, `reliability_order`: the rows, or the named
  reliabilities, are in another order than the columns.

- `diagonal`: the diagonal is not 1. It may hold reliabilities.

- `triangles`: the two triangles differ.

- `decimal_point`: whole numbers of 2 or more, such as 35 for .35 or 5
  for .05.

- `minus_sign`: values between 2 and 3, such as 2.12. The text of some
  PDFs has a 2 in place of a minus sign (2.12 for -.12).

- `reliability_range`: a reliability outside (0, 1\].

Problems with severity `"warning"`:

- `range`: a correlation beyond 1 or -1. The table is then
  `inconsistent`.

- `false_digits`: for tables given as text only, values with more than
  15 digits, as Excel stores them (0.28999999999999998 for .29). They
  are rounded to 15 significant digits.

- `more_decimals`: values with more decimals than declared.

- `fewer_decimals`: too many values end in zero for the declared
  decimals, or for the largest number of decimals in the table if none
  are declared (binomial test against one in ten, p \< .001). Some cells
  probably have fewer decimals, which can make a valid table look
  inconsistent.

- `typed_decimals`: for tables given as text only, values typed with
  fewer decimals than the others, such as .5, which may be .50 or .05.
  Only if other values keep their zero at the end, because spreadsheets
  drop them all.

- `zeros`: many correlations of exactly 0 but few close to it (Poisson
  test, p \< .001). They may stand for blank or non-significant cells.

- `perfect`: a correlation of exactly 1 or -1 off the diagonal.

- `duplicate`: two variables with the same correlations with all others
  (tables with 6 or more variables).

- `missing`: more than half of the correlations are missing.

## See also

[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)

## Examples

``` r
R <- matrix(c(1, .35, .42, .35, 1, 28, .42, 28, 1), 3)
check_corr_input(R, decimals = 2)
#> <corr_input_check>
#>   error: decimal_point
#>     1 of 3 correlations is a whole number such as 28, probably typed
#>     without the decimal point (35 for .35, 5 for .05). Correct the values.
#>     at: (2,3)

# As text, .5 differs from .50
R <- matrix(c("1", ".35", ".42", ".5",
              ".35", "1", ".20", ".31",
              ".42", ".20", "1", ".17",
              ".5", ".31", ".17", "1"), 4)
check_corr_input(R)
#> <corr_input_check>
#>   warning: typed_decimals
#>     Values typed with fewer decimals than the others, such as .5. A zero
#>     may be missing at the end (.5 for .50) or after the point (.5 for .05).
#>     at: (1,4)
```
