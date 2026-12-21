# Perturb a correlation matrix: transcription errors

These functions apply the kinds of error found when published
correlation tables were checked against their source articles (MetaBUS
extraction errors and typos in the printed tables), for simulations of
how often
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
detects them. Each takes a correlation matrix, usually a rounded
"reported" table, changes some of its cells and returns the new matrix
with a record of every change.

## Usage

``` r
perturb_sign_flip(
  R,
  k = 1,
  direction = c("any", "drop_minus", "add_minus"),
  cells = NULL,
  seed = NULL
)

perturb_reverse_variable(R, k = 1, variables = NULL, seed = NULL)

perturb_decimal_shift(
  R,
  k = 1,
  direction = c("drop_zero", "add_zero"),
  cells = NULL,
  variables = NULL,
  decimals = 2,
  seed = NULL
)

perturb_digit_transpose(R, k = 1, cells = NULL, decimals = 2, seed = NULL)

perturb_shift_cells(
  R,
  k = 1,
  variables = NULL,
  direction = c("left", "right"),
  diag_values = NULL,
  decimals = 2,
  seed = NULL
)

perturb_swap_columns(R, k = 1, columns = NULL, seed = NULL)

perturb_fill_order(R)
```

## Arguments

- R:

  A correlation matrix (symmetric, unit diagonal; a data frame is
  converted, and unreported cells may be `NA`).

- k:

  Number of cells (`perturb_sign_flip()`, `perturb_decimal_shift()`,
  `perturb_digit_transpose()`), variables (`perturb_reverse_variable()`,
  `perturb_shift_cells()`) or column pairs (`perturb_swap_columns()`) to
  change, chosen at random among those eligible.

- direction:

  For `perturb_sign_flip()`: `"any"`, `"drop_minus"` or `"add_minus"`.
  For `perturb_decimal_shift()`: `"drop_zero"` or `"add_zero"`. For
  `perturb_shift_cells()`: `"left"` or `"right"`.

- cells:

  Optional two-column matrix (or length-2 vector) of `(i, j)` cells to
  change instead of `k` random ones (`perturb_sign_flip()`,
  `perturb_decimal_shift()`, `perturb_digit_transpose()`).

- seed:

  `NULL` (default) to use the current random number stream, or a number
  passed to [`set.seed()`](https://rdrr.io/r/base/Random.html) first.

- variables:

  Optional indices of the variables to change instead of random ones.

- decimals:

  Number of decimals of the printed table; changed values are rounded to
  it.

- diag_values:

  For `perturb_shift_cells(direction = "left")`: the values printed on
  the diagonal, one per variable. `NULL` draws them from a uniform
  distribution between .70 and .95 (typical reliabilities).

- columns:

  Optional pair of column indices to swap instead of a random pair (then
  `k` is ignored).

## Value

An object of class `corr_perturbation`: a list with

- `R`:

  The perturbed matrix.

- `original`:

  The matrix that was passed in.

- `changes`:

  A [tibble](https://tibble.tidyverse.org/reference/tibble.html) with
  one row per changed cell: `i` \< `j`, `before`, `after`, and further
  columns for some perturbations.

- `type`:

  The perturbation, such as `"sign_flip"`.

- `params`:

  The arguments used.

- `min_eigen`:

  The smallest eigenvalue before and after (`NA` if either matrix has
  missing cells).

## Details

Cells are given as `(i, j)` pairs, as elsewhere in port; every change is
applied to both \\r\_{ij}\\ and \\r\_{ji}\\, so the result stays
symmetric. Descriptions of rows and columns below refer to the lower
triangle, as tables are usually printed.

- `perturb_sign_flip()`: the sign of `k` cells is flipped. With
  `direction = "drop_minus"` only negative cells are eligible (a dropped
  minus sign, the commonest error found), with `"add_minus"` only
  positive ones.

- `perturb_reverse_variable()`: every correlation of `k` variables
  changes sign, as when a reverse-keyed variable is reported unreversed.
  This leaves the matrix positive semidefinite (it is \\DRD\\ with \\D\\
  a diagonal matrix of \\\pm 1\\), so no test of positive
  semidefiniteness can detect it: a negative control.

- `perturb_decimal_shift()`: a zero is dropped after the decimal point
  (`"drop_zero"`: .07 becomes .7, .073 becomes .73) or one is added
  (`"add_zero"`: .7 becomes .07). Either `k` random eligible cells, or
  all eligible cells of the given `variables` (an error repeated down a
  column).

- `perturb_digit_transpose()`: two adjacent decimal decimals are swapped
  (.38 becomes .83).

- `perturb_shift_cells()`: one row of the lower triangle is shifted by
  one column. Shifted `"left"`, its first value is lost and the diagonal
  entry (often a reliability coefficient, such as Cronbach's alpha)
  moves into the last off-diagonal cell; shifted `"right"`, its last
  value is lost and its first cell is left empty (`NA`).

- `perturb_swap_columns()`: two columns of the lower triangle are
  swapped below both (cells \\(i, j)\\ and \\(i, l)\\ trade values for
  \\i \> l\\), as when values are entered under the wrong heading. A
  full swap of two variables (rows and columns) would only relabel them,
  so it is not an error.

- `perturb_fill_order()`: the lower triangle is read row by row and
  entered column by column, scrambling the whole table. (For a symmetric
  matrix, "transposing" the lower and upper triangles changes nothing,
  so this is the form a transposition error takes in a correlation
  table.) Tables of fewer than 4 variables are unchanged.

The severity knobs are in real units: the number of cells, variables or
columns affected (`k`). Changed values are rounded to `decimals`
decimals, as they would be printed.

## See also

[`perturb_p_hack()`](https://ianhussey.github.io/port/reference/perturb_qrp.md),
[`perturb_mediation()`](https://ianhussey.github.io/port/reference/perturb_qrp.md)
and
[`perturb_fabricate()`](https://ianhussey.github.io/port/reference/perturb_qrp.md)
for questionable research practices and fabrication;
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
for the test.

## Examples

``` r
R <- round(gen_clustered(8, n = 200, seed = 1), 2)
x <- perturb_sign_flip(R, k = 2, seed = 2)
x$changes
#> # A tibble: 2 × 4
#>       i     j before after
#>   <int> <int>  <dbl> <dbl>
#> 1     3     5   0.06 -0.06
#> 2     4     7   0.18 -0.18
check_corr_psd(x$R, decimals = 2)$verdict
#> [1] "consistent"

perturb_decimal_shift(R, k = 1, direction = "add_zero", seed = 3)$changes
#> # A tibble: 1 × 4
#>       i     j before after
#>   <int> <int>  <dbl> <dbl>
#> 1     1     6   0.45 0.045
perturb_shift_cells(R, variables = 6)$changes
#> # A tibble: 5 × 4
#>       i     j before after
#>   <int> <int>  <dbl> <dbl>
#> 1     1     6   0.45  0.48
#> 2     2     6   0.48  0.26
#> 3     3     6   0.26  0.17
#> 4     4     6   0.17  0.11
#> 5     5     6   0.11  0.73
```
