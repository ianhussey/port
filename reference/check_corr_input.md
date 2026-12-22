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

- `not_numeric`: the table has text. It is then the only problem listed.
  Use
  [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
  first.

- `names_order`, `reliability_order`: the rows, or the named
  reliabilities, are in another order than the columns.

- `diagonal`: the diagonal is not 1. It may hold reliabilities.

- `one_sided`: cells with a value in one triangle only.

- `triangles`: the two triangles differ.

- `decimal_point`: whole numbers of 2 or more, such as 35 for .35 or 5
  for .05.

- `minus_sign`: values between 2 and 3, such as 2.12. The text of some
  PDFs has a 2 in place of a minus sign (2.12 for -.12).

- `range`: other values beyond 1 or -1.

- `reliability_range`: a reliability outside (0, 1\].

Problems with severity `"warning"`:

- `more_decimals`: values with more decimals than declared.

- `fewer_decimals`: too many values end in zero for the declared
  decimals, or for the largest number of decimals in the table if none
  are declared (binomial test against one in ten, p \< .001). Some cells
  probably have fewer decimals, which can make a valid table look
  inconsistent.

- `zeros`: correlations of exactly 0. They can be real, or stand for
  blank or non-significant cells, which must be `NA`. The message says
  so if there are many of them and few values close to 0 (Poisson test,
  p \< .001).

- `perfect`: a correlation of exactly 1 or -1 off the diagonal.

- `duplicate`: two variables with the same correlations with all others
  (tables with 6 or more variables).

- `missing`: more than half of the correlations are missing.

## See also

[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
[`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md).
The tutorial [Checking a printed table, step by
step](https://ianhussey.github.io/port/articles/checking-a-printed-table.html).

## Examples

``` r
R <- matrix(c(1, .35, .42, .35, 1, 28, .42, 28, 1), 3)
check_corr_input(R, decimals = 2)
#> <corr_input_check>
#>   error: decimal_point
#>     1 of 3 correlations is a whole number such as 28, probably typed
#>     without the decimal point (35 for .35, 5 for .05). Correct the values.
#>     at: (2,3)
```
