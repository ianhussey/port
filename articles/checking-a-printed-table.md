# Checking a printed table, step by step

``` r

library(port)
```

This tutorial takes a correlation table from the way it is printed in an
article to a checked result, in four steps:

1.  **Read** the table with
    [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md),
    and compare its list of changes with the article.
2.  **Look for typing errors** with
    [`check_corr_input()`](https://ianhussey.github.io/port/reference/check_corr_input.md).
3.  **Test whether the table is possible** with
    [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md).
4.  **Test whether the stars fit** with
    [`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md).

The first function does all the tidying. The other three take only
numbers and never repair anything. If something is wrong with the input,
they say so and leave the correction to you.

## The table

This invented table has the usual features of a printed one:
reliabilities on the diagonal, an empty upper triangle, typographic
minus signs, and a dagger for p \< .10. The note under it reads: “N =
180. Reliabilities are on the diagonal. † *p* \< .10, \* *p* \< .05,
\*\* *p* \< .01, two-tailed.”

``` r

csv <- "Variable,M,SD,1,2,3,4,5
1. Stress,3.10,0.82,(.86),,,,
2. Anxiety,2.74,0.91,.52**,(.88),,,
3. Sleep,3.62,0.77,−.31**,−.28**,(.74),,
4. Support,3.95,0.70,−.17*,−.14†,.22**,(.81),
5. Age,41.20,11.30,−.09,−.12,.05**,.03,—"

printed <- read.csv(text = csv, colClasses = "character", check.names = FALSE)
printed
#>     Variable     M    SD      1      2     3     4 5
#> 1  1. Stress  3.10  0.82  (.86)                     
#> 2 2. Anxiety  2.74  0.91  .52**  (.88)              
#> 3   3. Sleep  3.62  0.77 −.31** −.28** (.74)        
#> 4 4. Support  3.95  0.70  −.17*  −.14† .22** (.81)  
#> 5     5. Age 41.20 11.30   −.09   −.12 .05**   .03 —
```

With your own table, use
`read.csv("my_table.csv", colClasses = "character", check.names = FALSE)`.
The argument `colClasses = "character"` matters: it keeps the values as
text, so that .50 does not lose its zero and the decimals can be
counted.

## Step 1: Read the table

Remove all columns except the variable names and the correlations. Here
these are the means and standard deviations, in columns 2 and 3:

``` r

correlations <- printed[, -(2:3)]
```

### Give the key of the symbols

Take the key from the note under the table. Without one,
[`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
uses the levels of the APA (\* .05, \*\* .01, \*\*\* .001) and says so.
It does not guess what other symbols mean:

``` r

parse_corr_table(correlations)
#> Error:
#> ! 1 cell is a number with something that is not in the key: "−.14†". Cells (row, column): (4,2) 4. Support & 2. Anxiety. Give the level of each symbol, from the note under the table, for example `key = c("*" = .05, "**" = .01)`. `key = "ignore"` removes all symbols.
```

With the key, the table can be read:

``` r

tab <- parse_corr_table(
  correlations,
  key = c("†" = .10, "*" = .05, "**" = .01),
  unmarked = "ns"
)
tab
#> <corr_table>  5 variables
#>   correlations : 10 of 10 cells
#>   decimals     : 2 
#>   significance : p < 0.01 (5 cells), p < 0.05 (1 cell), p < 0.1 (1 cell), not significant (3 cells) 
#>   diagonal     : 0.86 0.88 0.74 0.81 1.00 
#>   changes, listed in `$changes`:
#>     read as an empty cell (1)
#>     another character for the minus sign (6)
#>     parentheses removed (4)
#>     significance symbol moved to `sig` (7)
#>     empty upper triangle filled from the other triangle
#>     value on the diagonal moved to `diagonal` (4)
#>     empty cells on the diagonal set to 1
```

`unmarked = "ns"` states that the table marks every significant
correlation, so a value without a symbol is not significant. Leave it
out if the article does not make this clear. Values without a symbol
then have an unknown level and are not tested in step 4.

You don’t have to type the same character that the file has. The many
asterisks of Unicode count as `*`, and crosses count as a dagger. A `+`
also counts as a dagger, unless the key has both.

### Compare the changes with the article

Every change to a cell is listed:

``` r

tab$changes
#>    row col   from     to                                              change
#> 1    5   5      —                                      read as an empty cell
#> 2    3   1 −.31** -.31**                another character for the minus sign
#> 3    4   1  −.17*  -.17*                another character for the minus sign
#> 4    5   1   −.09   -.09                another character for the minus sign
#> 5    3   2 −.28** -.28**                another character for the minus sign
#> 6    4   2  −.14†  -.14†                another character for the minus sign
#> 7    5   2   −.12   -.12                another character for the minus sign
#> 8    1   1  (.86)    .86                                 parentheses removed
#> 9    2   2  (.88)    .88                                 parentheses removed
#> 10   3   3  (.74)    .74                                 parentheses removed
#> 11   4   4  (.81)    .81                                 parentheses removed
#> 12   2   1  .52**    .52                  significance symbol moved to `sig`
#> 13   3   1 −.31**   -.31                  significance symbol moved to `sig`
#> 14   4   1  −.17*   -.17                  significance symbol moved to `sig`
#> 15   3   2 −.28**   -.28                  significance symbol moved to `sig`
#> 16   4   2  −.14†   -.14                  significance symbol moved to `sig`
#> 17   4   3  .22**    .22                  significance symbol moved to `sig`
#> 18   5   3  .05**    .05                  significance symbol moved to `sig`
#> 19  NA  NA               empty upper triangle filled from the other triangle
#> 20   1   1    .86      1           value on the diagonal moved to `diagonal`
#> 21   2   2    .88      1           value on the diagonal moved to `diagonal`
#> 22   3   3    .74      1           value on the diagonal moved to `diagonal`
#> 23   4   4    .81      1           value on the diagonal moved to `diagonal`
#> 24  NA  NA             1                empty cells on the diagonal set to 1
```

The results are in separate parts, which the other functions take as
arguments:

| part | content |
|----|----|
| `tab$R` | the correlations, symmetric, with 1 on the diagonal and `NA` for empty cells |
| `tab$decimals` | the number of decimals of each cell |
| `tab$sig` | the significance level of each cell: .05 for \*, 1 for “not significant”, `NA` if unknown |
| `tab$diagonal`, `tab$diagonal_decimals` | the values from the diagonal, here the reliabilities, and their decimals |
| `tab$notes` | what to check in the article |

### Other tables

- **No interest in the stars:** `key = "ignore"` removes all symbols
  without reading them.
- **Two samples in one table**, one below and one above the diagonal:
  read each with `triangle = "lower"` and `triangle = "upper"`. If both
  triangles are filled and differ, the default is an error.
- **Tables from Excel:** Excel drops zeros at the end (.50 becomes 0.5),
  and some ways of reading a file show its stored digits
  (0.28999999999999998 for .29). The extra digits are rounded away with
  a warning, but the lost zeros cannot be recovered. Use the number of
  decimals printed in the article, for example `decimals = 2`, in place
  of `tab$decimals`.

## Step 2: Look for typing errors

Most typing errors leave a table that is still possible, so they have to
be looked for separately:

``` r

check_corr_input(tab$R, decimals = tab$decimals)
#> <corr_input_check>
#>   No signs of typing or reading errors.
```

Nothing was found here. The next table has three mistakes, made on
purpose:

``` r

wrong <- tab$R
wrong["1. Stress", "2"] <- wrong["2. Anxiety", "1"] <- 52    # .52 without the point
wrong["4. Support", "1"] <- wrong["1. Stress", "4"] <- 2.17  # a minus sign copied as 2
wrong["5. Age", "4"] <- wrong["4. Support", "5"] <- 0        # an empty cell typed as 0
check_corr_input(wrong, decimals = 2)
#> <corr_input_check>
#>   error: decimal_point
#>     1 of 10 correlations is a whole number such as 52, probably typed
#>     without the decimal point (35 for .35, 5 for .05). Correct the values.
#>     at: (1,2) 1. Stress & 2. Anxiety
#>   error: minus_sign
#>     1 of 10 correlations lie between 2 and 3, such as 2.17. Text copied
#>     from some PDFs has a 2 in place of a minus sign, so this may be -0.17.
#>     Check the article and correct the values.
#>     at: (1,4) 1. Stress & 4. Support
#>   warning: zeros
#>     1 correlation is exactly 0. Values that stand for blank or
#>     non-significant cells must be NA.
#>     at: (4,5) 4. Support & 5. Age
```

An **error** has to be corrected before the table can be tested. All
functions that test a table stop at it:

``` r

check_corr_psd(wrong, decimals = 2)
#> Error:
#> ! 1 of 10 correlations is a whole number such as 52, probably typed without the decimal point (35 for .35, 5 for .05). Correct the values. Cells: (1,2) 1. Stress & 2. Anxiety. 1 of 10 correlations lie between 2 and 3, such as 2.17. Text copied from some PDFs has a 2 in place of a minus sign, so this may be -0.17. Check the article and correct the values. Cells: (1,4) 1. Stress & 4. Support.
```

A **warning** is a reason to look at the article again. The table can
still be tested, and
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
repeats the warning. These are the most common ones:

| warning | what to do |
|----|----|
| `zeros` | A correlation of exactly 0 can be real. If the article leaves the cell blank or prints “ns”, use `NA` instead. If it prints .00, keep the 0. |
| `fewer_decimals` | Too many values end in zero. Some cells were probably printed with fewer decimals, so give `decimals` as a matrix. |
| `more_decimals` | A value has more decimals than you declared. Check `decimals`. |
| `perfect`, `duplicate` | Two variables correlate perfectly or have the same correlations with all others. Check that no row was entered twice. |
| `missing` | More than half of the cells are empty, so few errors can be found. |

The help page of
[`check_corr_input()`](https://ianhussey.github.io/port/reference/check_corr_input.md)
lists all checks.

## Step 3: Is the table possible?

``` r

check_corr_psd(tab$R, decimals = tab$decimals)
#> <corr_psd_check>
#>   verdict : CONSISTENT    (certified: in-box PSD matrix exhibited)
#>   tier    : witness
#>   p       : 5      delta : 0.005
#>   corr    : min -0.31  max 0.52  mean -0.029  sd 0.249  (off-diagonal)
#>   margin  : B_upper = 0.484  (>= 0: no inconsistency certificate)
#>   evidence: the reported matrix itself is PSD
```

The table is `consistent`: there are correlations that round to the
printed ones and can occur together. If the verdict is `inconsistent`,
[Diagnosing an inconsistent
table](https://ianhussey.github.io/port/articles/diagnosing-inconsistent-tables.md)
shows how to find out where the problem is.

If the diagonal has reliabilities, you can also test the correlations
corrected for unreliability. An empty cell on the diagonal, as for age,
counts as a reliability of 1:

``` r

check_disattenuated_psd(
  tab$R, tab$diagonal,
  decimals = tab$decimals, reliability_decimals = tab$diagonal_decimals
)$verdict
#> [1] "consistent"
```

Check first that the diagonal does hold reliabilities. Some articles
print the square root of the average variance extracted there, and the
numbers look alike.

## Step 4: Do the stars fit?

The p-value of a Pearson correlation follows from the correlation and
the sample size.
[`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md)
tests whether the level that each cell claims is possible, given the
rounding of the correlation:

``` r

stars <- check_corr_stars(
  tab$R, tab$sig,
  n = 180, tails = 2, decimals = tab$decimals
)
stars
#> <corr_star_check>  INCONSISTENT
#>   1 of 10 tested cells do not fit their significance level
#>   levels: 0.01, 0.05, 0.1; tails: 2
#>   (3,5) 3. Sleep & 5. Age: r = 0.05 is too small for p < 0.01; p is 0.46 to 0.55
#>   Check these cells in the article: the correlation or its symbol may be
#>   wrong. Corrections for multiple tests and other tests than that of a
#>   Pearson correlation can also cause this.
```

This finds an error that the other steps missed. With 180 people, a
correlation of .05 cannot have p \< .01. Either the correlation or its
stars are wrong. The result does not say which: the correlation could be
.25 with a digit misprinted, or the stars could belong to another cell.
`stars$cells` has the range of possible p-values for every cell:

``` r

stars$cells[, c("var_i", "var_j", "r", "sig", "p_min", "p_max", "verdict")]
#> # A tibble: 10 × 7
#>    var_i      var_j          r   sig    p_min    p_max verdict     
#>    <chr>      <chr>      <dbl> <dbl>    <dbl>    <dbl> <chr>       
#>  1 1. Stress  2. Anxiety  0.52  0.01 3.86e-14 1.40e-13 consistent  
#>  2 1. Stress  3. Sleep   -0.31  0.01 1.66e- 5 3.14e- 5 consistent  
#>  3 1. Stress  4. Support -0.17  0.05 1.88e- 2 2.69e- 2 consistent  
#>  4 1. Stress  5. Age     -0.09  1    2.05e- 1 2.57e- 1 consistent  
#>  5 2. Anxiety 3. Sleep   -0.28  0.01 1.05e- 4 1.87e- 4 consistent  
#>  6 2. Anxiety 4. Support -0.14  0.1  5.21e- 2 7.08e- 2 consistent  
#>  7 2. Anxiety 5. Age     -0.12  1    9.45e- 2 1.24e- 1 consistent  
#>  8 3. Sleep   4. Support  0.22  0.01 2.39e- 3 3.75e- 3 consistent  
#>  9 3. Sleep   5. Age      0.05  0.01 4.63e- 1 5.49e- 1 inconsistent
#> 10 4. Support 5. Age      0.03  1    6.41e- 1 7.39e- 1 consistent
```

### What you need from the article

- **The key** (step 1).
- **`n`**, the sample size of the correlations. If it differs between
  cells, give the smallest and the largest, `n = c(165, 180)`, or a
  matrix with one number per cell.
- **`tails`**, 2 or 1. There is no default. If the article does not say,
  use `tails = c(1, 2)`: a cell is then flagged only if it fits neither.

### One flag or many?

One flagged cell among many that fit, as above, points to an error in
that cell. Many flagged cells usually mean that one of the assumptions
is wrong. This is the same table with a wrong sample size:

``` r

check_corr_stars(tab$R, tab$sig, n = 60, tails = 2, decimals = tab$decimals)
#> <corr_star_check>  INCONSISTENT
#>   6 of 10 tested cells do not fit their significance level
#>   levels: 0.01, 0.05, 0.1; tails: 2
#>   (1,3) 1. Stress & 3. Sleep: r = -0.31 is too small for p < 0.01; p is 0.014 to 0.018
#>   (1,4) 1. Stress & 4. Support: r = -0.17 is too small for p < 0.05; p is 0.18 to 0.21
#>   (2,3) 2. Anxiety & 3. Sleep: r = -0.28 is too small for p < 0.01; p is 0.027 to 0.033
#>   (2,4) 2. Anxiety & 4. Support: r = -0.14 is too small for p < 0.1; p is 0.27 to 0.3
#>   (3,4) 3. Sleep & 4. Support: r = 0.22 is too small for p < 0.01; p is 0.084 to 0.099
#>   (3,5) 3. Sleep & 5. Age: r = 0.05 is too small for p < 0.01; p is 0.68 to 0.73
#>   Many cells do not fit, so check the assumptions first: the key of the
#>   symbols, the sample size and the number of tails. Corrections for
#>   multiple tests and other tests than that of a Pearson correlation can
#>   also cause this.
```

Before you report many flags as errors, check:

- the key, the sample size and the number of tails;
- whether the p-values were corrected for multiple tests, for example
  with Bonferroni;
- whether the values are ordinary Pearson correlations. Partial,
  multilevel and Spearman correlations have other p-values.

A few flags can also come from a wrong assumption, if most cells are far
from a limit. With one-tailed tests, a second cell is flagged in this
table:

``` r

one_tailed <- check_corr_stars(
  tab$R, tab$sig, n = 180, tails = 1, decimals = tab$decimals
)
subset(one_tailed$cells, verdict == "inconsistent", c(var_i, var_j, r, sig, p_min, p_max, problem))
#> # A tibble: 2 × 7
#>   var_i      var_j          r   sig  p_min  p_max problem    
#>   <chr>      <chr>      <dbl> <dbl>  <dbl>  <dbl> <chr>      
#> 1 2. Anxiety 4. Support -0.14  0.1  0.0261 0.0354 r too large
#> 2 3. Sleep   5. Age      0.05  0.01 0.232  0.274  r too small
```

## Reporting the result

A flag from any of these steps shows that the printed numbers do not fit
together. It does not show why. Compare your file with the article
first, because errors in copying are common. Then report which cells do
not fit and which key, sample size, number of tails and decimals you
used.
