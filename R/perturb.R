#' Perturb a correlation matrix: transcription errors
#'
#' These functions apply the kinds of error found when published correlation
#' tables were checked against their source articles (MetaBUS extraction
#' errors and typos in the printed tables), for simulations of how often
#' [check_corr_psd()] detects them. Each takes a correlation matrix, usually
#' a rounded "reported" table, changes some of its cells and returns the new
#' matrix with a record of every change.
#'
#' @details
#' Cells are given as `(i, j)` pairs, as elsewhere in port; every change is
#' applied to both \eqn{r_{ij}} and \eqn{r_{ji}}, so the result stays
#' symmetric. Descriptions of rows and columns below refer to the lower
#' triangle, as tables are usually printed.
#'
#' * `perturb_sign_flip()`: the sign of `k` cells is flipped. With
#'   `direction = "drop_minus"` only negative cells are eligible (a dropped
#'   minus sign, the commonest error found), with `"add_minus"` only
#'   positive ones.
#' * `perturb_reverse_variable()`: every correlation of `k` variables
#'   changes sign, as when a reverse-keyed variable is reported unreversed.
#'   This leaves the matrix positive semidefinite (it is \eqn{DRD} with
#'   \eqn{D} a diagonal matrix of \eqn{\pm 1}), so no test of positive
#'   semidefiniteness can detect it: a negative control.
#' * `perturb_decimal_shift()`: a zero is dropped after the decimal point
#'   (`"drop_zero"`: .07 becomes .7, .073 becomes .73) or one is added
#'   (`"add_zero"`: .7 becomes .07). Either `k` random eligible cells, or
#'   all eligible cells of the given `variables` (an error repeated down a
#'   column).
#' * `perturb_digit_transpose()`: two adjacent decimal decimals are swapped
#'   (.38 becomes .83).
#' * `perturb_shift_cells()`: one row of the lower triangle is shifted by one
#'   column. Shifted `"left"`, its first value is lost and the diagonal entry
#'   (often a reliability coefficient, such as Cronbach's alpha) moves into
#'   the last off-diagonal cell; shifted `"right"`, its last value is lost
#'   and its first cell is left empty (`NA`).
#' * `perturb_swap_columns()`: two columns of the lower triangle are swapped
#'   below both (cells \eqn{(i, j)} and \eqn{(i, l)} trade values for
#'   \eqn{i > l}), as when values are entered under the wrong heading. A
#'   full swap of two variables (rows and columns) would only relabel them,
#'   so it is not an error.
#' * `perturb_fill_order()`: the lower triangle is read row by row and
#'   entered column by column, scrambling the whole table. (For a
#'   symmetric matrix, "transposing" the lower and upper triangles changes
#'   nothing, so this is the form a transposition error takes in a
#'   correlation table.) Tables of fewer than 4 variables are unchanged.
#'
#' The severity knobs are in real units: the number of cells, variables or
#' columns affected (`k`). Changed values are rounded to `decimals` decimals,
#' as they would be printed.
#'
#' @param R A correlation matrix (symmetric, unit diagonal).
#' @param k Number of cells (`perturb_sign_flip()`, `perturb_decimal_shift()`,
#'   `perturb_digit_transpose()`), variables (`perturb_reverse_variable()`,
#'   `perturb_shift_cells()`) or column pairs (`perturb_swap_columns()`) to
#'   change, chosen at random among those eligible.
#' @param cells Optional two-column matrix (or length-2 vector) of `(i, j)`
#'   cells to change instead of `k` random ones (`perturb_sign_flip()`,
#'   `perturb_decimal_shift()`, `perturb_digit_transpose()`).
#' @param variables Optional indices of the variables to change instead of
#'   random ones.
#' @param columns Optional pair of column indices to swap instead of a random
#'   pair (then `k` is ignored).
#' @param direction For `perturb_sign_flip()`: `"any"`, `"drop_minus"` or
#'   `"add_minus"`. For `perturb_decimal_shift()`: `"drop_zero"` or
#'   `"add_zero"`. For `perturb_shift_cells()`: `"left"` or `"right"`.
#' @param diag_values For `perturb_shift_cells(direction = "left")`: the
#'   values printed on the diagonal, one per variable. `NULL` draws them from
#'   a uniform distribution between .70 and .95 (typical reliabilities).
#' @param decimals Number of decimals of the printed table; changed values are
#'   rounded to it.
#' @param seed `NULL` (default) to use the current random number stream, or a
#'   number passed to [set.seed()] first.
#'
#' @return An object of class `corr_perturbation`: a list with
#'   \describe{
#'     \item{`R`}{The perturbed matrix.}
#'     \item{`original`}{The matrix that was passed in.}
#'     \item{`changes`}{A [tibble][tibble::tibble] with one row per changed
#'       cell: `i` < `j`, `before`, `after`, and further columns for some
#'       perturbations.}
#'     \item{`type`}{The perturbation, such as `"sign_flip"`.}
#'     \item{`params`}{The arguments used.}
#'     \item{`min_eigen`}{The smallest eigenvalue before and after (`NA` if
#'       either matrix has missing cells).}
#'   }
#'
#' @seealso [perturb_p_hack()], [perturb_mediation()] and
#'   [perturb_fabricate()] for questionable research practices and
#'   fabrication; [check_corr_psd()] for the test.
#'
#' @examples
#' R <- round(gen_clustered(8, n = 200, seed = 1), 2)
#' x <- perturb_sign_flip(R, k = 2, seed = 2)
#' x$changes
#' check_corr_psd(x$R, decimals = 2)$verdict
#'
#' perturb_decimal_shift(R, k = 1, direction = "add_zero", seed = 3)$changes
#' perturb_shift_cells(R, variables = 6)$changes
#' @name perturb_transcription
NULL

#' @rdname perturb_transcription
#' @export
perturb_sign_flip <- function(R, k = 1, direction = c("any", "drop_minus", "add_minus"),
                              cells = NULL, seed = NULL) {
  check_perturb_R(R)
  direction <- match.arg(direction)
  if (!is.null(seed)) set.seed(seed)
  lt <- lower_cells(R)
  v <- R[lt]
  ok <- !is.na(v) & switch(direction, any = v != 0, drop_minus = v < 0, add_minus = v > 0)
  idx <- pick_cells(lt, ok, k, cells, R)
  R1 <- set_cells(R, lt[idx, , drop = FALSE], -R[lt[idx, , drop = FALSE]])
  perturb_result(R, R1, lt[idx, , drop = FALSE], "sign_flip",
                 list(k = length(idx), direction = direction))
}

#' @rdname perturb_transcription
#' @export
perturb_reverse_variable <- function(R, k = 1, variables = NULL, seed = NULL) {
  check_perturb_R(R)
  if (!is.null(seed)) set.seed(seed)
  p <- ncol(R)
  vars <- pick_variables(p, k, variables, seq_len(p))
  d <- rep(1, p); d[vars] <- -1
  R1 <- R * outer(d, d)
  lt <- lower_cells(R)
  changed <- lt[which(R1[lt] != R[lt] & !is.na(R[lt])), , drop = FALSE]
  perturb_result(R, R1, changed, "reverse_variable", list(variables = vars))
}

#' @rdname perturb_transcription
#' @export
perturb_decimal_shift <- function(R, k = 1, direction = c("drop_zero", "add_zero"),
                                  cells = NULL, variables = NULL, decimals = 2,
                                  seed = NULL) {
  check_perturb_R(R)
  check_decimals(decimals)
  direction <- match.arg(direction)
  if (!is.null(seed)) set.seed(seed)
  lt <- lower_cells(R)
  a <- abs(round(R[lt], decimals))
  ok <- !is.na(a) & if (direction == "drop_zero") a > 0 & a < 0.1 else a >= 0.1
  if (!is.null(variables)) {
    variables <- check_variables(variables, ncol(R))
    sel <- which(ok & (lt[, 1] %in% variables | lt[, 2] %in% variables))
    if (!length(sel)) stop("None of these variables' cells can take this shift.", call. = FALSE)
  } else {
    sel <- pick_cells(lt, ok, k, cells, R)
  }
  v <- round(R[lt[sel, , drop = FALSE]], decimals)
  new <- if (direction == "drop_zero") round(v * 10, decimals) else round(v / 10, decimals + 1)
  R1 <- set_cells(R, lt[sel, , drop = FALSE], new)
  perturb_result(R, R1, lt[sel, , drop = FALSE], "decimal_shift",
                 list(direction = direction, variables = variables, decimals = decimals))
}

#' @rdname perturb_transcription
#' @export
perturb_digit_transpose <- function(R, k = 1, cells = NULL, decimals = 2, seed = NULL) {
  check_perturb_R(R)
  check_decimals(decimals)
  if (decimals < 2) stop("`decimals` must be at least 2 to swap two decimals.", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  lt <- lower_cells(R)
  dig <- digit_matrix(R[lt], decimals)
  ok <- !is.na(R[lt]) & apply(dig, 1, function(d) any(diff(d) != 0))
  sel <- pick_cells(lt, ok, k, cells, R)
  new <- vapply(sel, function(s) {
    d <- dig[s, ]
    pos <- which(diff(d) != 0)
    q <- pos[sample.int(length(pos), 1L)]
    d[c(q, q + 1)] <- d[c(q + 1, q)]
    sign(R[lt[s, 1], lt[s, 2]]) * sum(d * 10^-(seq_along(d)))
  }, numeric(1))
  new <- round(new, decimals)
  R1 <- set_cells(R, lt[sel, , drop = FALSE], new)
  perturb_result(R, R1, lt[sel, , drop = FALSE], "digit_transpose", list(decimals = decimals))
}

#' @rdname perturb_transcription
#' @export
perturb_shift_cells <- function(R, k = 1, variables = NULL, direction = c("left", "right"),
                                diag_values = NULL, decimals = 2, seed = NULL) {
  check_perturb_R(R)
  check_decimals(decimals)
  direction <- match.arg(direction)
  if (!is.null(seed)) set.seed(seed)
  p <- ncol(R)
  if (p < 2) stop("`R` must have at least 2 variables.", call. = FALSE)
  rows <- pick_variables(p, k, variables, 2:p)
  if (direction == "left") {
    if (is.null(diag_values)) diag_values <- round(stats::runif(p, 0.70, 0.95), decimals)
    if (!is.numeric(diag_values) || length(diag_values) != p) {
      stop("`diag_values` must be NULL or a numeric vector with one value per variable.",
           call. = FALSE)
    }
  }
  R1 <- R
  cells <- NULL
  for (i in rows) {
    old <- R[i, seq_len(i - 1)]
    new <- if (direction == "left") c(old[-1], diag_values[i]) else c(NA, old[-length(old)])
    R1[i, seq_len(i - 1)] <- new
    R1[seq_len(i - 1), i] <- new
    cells <- rbind(cells, cbind(i, seq_len(i - 1)))
  }
  changed <- cells[!same_value(R1[cells], R[cells]), , drop = FALSE]
  perturb_result(R, R1, changed, "shift_cells",
                 list(rows = rows, direction = direction,
                      diag_values = if (direction == "left") diag_values[rows] else NULL))
}

#' @rdname perturb_transcription
#' @export
perturb_swap_columns <- function(R, k = 1, columns = NULL, seed = NULL) {
  check_perturb_R(R)
  if (!is.null(seed)) set.seed(seed)
  p <- ncol(R)
  if (p < 3) stop("`R` must have at least 3 variables to swap two columns.", call. = FALSE)
  if (!is.null(columns)) {
    columns <- check_variables(columns, p)
    if (length(columns) != 2L || columns[1] == columns[2] || max(columns) >= p) {
      stop("`columns` must be two different columns, both before the last variable.",
           call. = FALSE)
    }
    pairs <- matrix(sort(columns), 1)
  } else {
    all_pairs <- t(utils::combn(p - 1, 2))
    if (k > nrow(all_pairs)) stop("`k` is larger than the number of column pairs.", call. = FALSE)
    pairs <- all_pairs[sample.int(nrow(all_pairs), k), , drop = FALSE]
  }
  R1 <- R
  cells <- NULL
  for (s in seq_len(nrow(pairs))) {
    j <- pairs[s, 1]; l <- pairs[s, 2]
    i <- (l + 1):p
    a <- R1[i, j]; b <- R1[i, l]
    R1[i, j] <- b; R1[j, i] <- b
    R1[i, l] <- a; R1[l, i] <- a
    cells <- rbind(cells, cbind(i, j), cbind(i, l))
  }
  cells <- unique(cells)
  changed <- cells[!same_value(R1[cells], R[cells]), , drop = FALSE]
  perturb_result(R, R1, changed, "swap_columns", list(columns = pairs))
}

#' @rdname perturb_transcription
#' @export
perturb_fill_order <- function(R) {
  check_perturb_R(R)
  p <- ncol(R)
  by_row <- lower_cells(R, by = "row")
  by_col <- lower_cells(R, by = "col")
  R1 <- set_cells(R, by_col, R[by_row])
  lt <- lower_cells(R)
  changed <- lt[!same_value(R1[lt], R[lt]), , drop = FALSE]
  perturb_result(R, R1, changed, "fill_order", list())
}

#' Perturb a correlation matrix: p-hacking and fabrication
#'
#' Questionable research practices and fabrication, for simulations of how
#' often [check_corr_psd()] detects them. Like the transcription errors in
#' [perturb_sign_flip()] and related functions, each function returns the
#' changed matrix with a record of every change. None of them knows about
#' positive semidefiniteness: they change the reported values as a
#' researcher might, without checking that a real data set could have
#' produced them.
#'
#' @details
#' The three functions replace a set of cells with new values; they differ
#' in which cells are chosen and where the new values come from.
#'
#' * `perturb_p_hack()`: `k` correlations that are not significant at the
#'   sample size `n` (two-sided test of \eqn{r = 0}) are each moved, keeping
#'   their sign, to a value whose p-value is drawn uniformly from `p_range`,
#'   so that the hacked results vary (by default between p = .01 and .04)
#'   rather than all sitting just below .05. The new values are rounded to
#'   `decimals` decimals, and the p-value is recomputed from the rounded value:
#'   if rounding made it non-significant, the value is moved one rounding step
#'   further. The other cells are left alone, including those correlated
#'   with the hacked ones.
#' * `perturb_mediation()`: a simple mediation model X -> M -> Y is hacked
#'   so that its indirect effect becomes significant by the Sobel test, at a
#'   p-value drawn from `p_range`; with `full = TRUE` the direct effect of X
#'   on Y is also removed ("full mediation"). The change to the three
#'   correlations \eqn{r_{XM}}, \eqn{r_{MY}} and \eqn{r_{XY}} is the smallest
#'   (in the sum of squared changes) that reaches the target, so it models a
#'   cautious researcher. The values are then rounded; if rounding made the
#'   indirect effect non-significant, the change is enlarged slightly.
#' * `perturb_fabricate()`: values are invented, independently for each
#'   cell, from a simple distribution: `"normal"` (on the correlation scale,
#'   kept within \eqn{\pm}.99), `"fisher_z"` (normal on the Fisher z scale),
#'   `"uniform"`, or a function of the number of values that returns them.
#'   By default the distribution has the mean and SD (or range) of the cells
#'   it replaces, a fabricator with a fair sense of the field's values. The
#'   `scope` is the whole table, the correlations of `k` variables, or `k`
#'   random cells.
#'
#' Severity is in real units: the number of cells or variables (`k`), the
#' range of p-values, and the distribution's parameters.
#'
#' @param R A correlation matrix (symmetric, unit diagonal), usually rounded
#'   to `decimals` as reported.
#' @param n Sample size behind the correlations.
#' @param k Number of correlations (`perturb_p_hack()`; for
#'   `perturb_fabricate()` with `scope = "cells"`) or variables
#'   (`perturb_fabricate()` with `scope = "variable"`).
#' @param p_range Range of the p-values the hacked results get, drawn
#'   uniformly from it. Must lie within (0, `alpha`).
#' @param alpha Significance level.
#' @param cells Optional two-column matrix (or length-2 vector) of `(i, j)`
#'   cells to change instead of `k` random ones (`perturb_p_hack()`, where they must be
#'   non-significant; `perturb_fabricate(scope = "cells")`).
#' @param predictor,mediator,outcome For `perturb_mediation()`: the indices
#'   of X, M and Y. `NULL` picks a random ordered triple whose
#'   indirect effect is not significant (and, with `full = TRUE`, whose
#'   direct effect is significant or whose indirect effect is not).
#' @param full For `perturb_mediation()`: also remove the direct effect of X
#'   on Y.
#' @param scope For `perturb_fabricate()`: `"table"`, `"variable"` or
#'   `"cells"`.
#' @param variables For `perturb_fabricate(scope = "variable")`: optional
#'   indices of the variables instead of `k` random ones.
#' @param dist For `perturb_fabricate()`: `"normal"`, `"fisher_z"`,
#'   `"uniform"`, or a function taking the number of values and returning
#'   them.
#' @param mean,sd Mean and SD of the `"normal"` (correlation scale) or
#'   `"fisher_z"` (Fisher z scale) distribution. `NULL` uses those of the
#'   replaced cells.
#' @param min,max Range of the `"uniform"` distribution. `NULL` uses that of
#'   the replaced cells.
#' @param decimals Number of decimals of the printed table.
#' @param seed `NULL` (default) to use the current random number stream, or a
#'   number passed to [set.seed()] first.
#'
#' @return An object of class `corr_perturbation` (see
#'   [perturb_sign_flip()]). In `changes`, `perturb_p_hack()` adds `p_before`,
#'   `p_target` and `p_after` (from the rounded value). `perturb_mediation()`
#'   adds an element `mediation`: a data frame with the paths a, b and c'
#'   (standardized), the indirect effect, its Sobel z and p, and the direct
#'   effect's p, before and after.
#'
#' @references
#' Sobel, M. E. (1982). Asymptotic confidence intervals for indirect effects
#' in structural equation models. *Sociological Methodology, 13*, 290--312.
#' \doi{10.2307/270723}
#'
#' @seealso [perturb_sign_flip()] and related functions for transcription
#'   errors; [gen_clustered()] for realistic matrices to perturb.
#'
#' @examples
#' R <- round(gen_clustered(10, n = 120, seed = 4), 2)
#' x <- perturb_p_hack(R, n = 120, k = 3, seed = 1)
#' x$changes
#'
#' med <- perturb_mediation(R, n = 120, full = TRUE, seed = 2)
#' med$mediation
#'
#' fab <- perturb_fabricate(R, scope = "variable", dist = "uniform", seed = 3)
#' fab$changes
#' check_corr_psd(fab$R, decimals = 2)$verdict
#' @name perturb_qrp
NULL

#' @rdname perturb_qrp
#' @export
perturb_p_hack <- function(R, n, k = 1, p_range = c(0.01, 0.04), alpha = 0.05,
                           decimals = 2, cells = NULL, seed = NULL) {
  check_perturb_R(R)
  check_n(n, 4)
  check_decimals(decimals)
  check_p_range(p_range, alpha)
  if (!is.null(seed)) set.seed(seed)
  lt <- lower_cells(R)
  p0 <- r_pvalue(R[lt], n)
  ok <- !is.na(p0) & p0 >= alpha
  sel <- pick_cells(lt, ok, k, cells, R, what = "non-significant cells")
  r0 <- R[lt[sel, , drop = FALSE]]
  p_target <- stats::runif(length(sel), p_range[1], p_range[2])
  sgn <- ifelse(r0 == 0, sample(c(-1, 1), length(sel), replace = TRUE), sign(r0))
  new <- round(sgn * r_critical(p_target, n), decimals)
  step <- 10^-decimals
  for (s in seq_along(new)) {
    while (r_pvalue(new[s], n) >= alpha && abs(new[s]) + step < 1) {
      new[s] <- round(new[s] + sgn[s] * step, decimals)
    }
  }
  R1 <- set_cells(R, lt[sel, , drop = FALSE], new)
  out <- perturb_result(R, R1, lt[sel, , drop = FALSE], "p_hack",
                        list(n = n, p_range = p_range, alpha = alpha, decimals = decimals))
  cl <- lt[sel, , drop = FALSE]
  m <- match(paste(out$changes$i, out$changes$j),
             paste(pmin(cl[, 1], cl[, 2]), pmax(cl[, 1], cl[, 2])))
  out$changes$p_before <- p0[sel][m]
  out$changes$p_target <- p_target[m]
  out$changes$p_after <- r_pvalue(new, n)[m]
  out
}

#' @rdname perturb_qrp
#' @export
perturb_mediation <- function(R, n, predictor = NULL, mediator = NULL, outcome = NULL,
                              full = FALSE,
                              p_range = c(0.01, 0.04), alpha = 0.05, decimals = 2,
                              seed = NULL) {
  check_perturb_R(R)
  check_n(n, 5)
  check_decimals(decimals)
  check_p_range(p_range, alpha)
  if (!is.null(seed)) set.seed(seed)
  p <- ncol(R)
  if (p < 3) stop("`R` must have at least 3 variables.", call. = FALSE)

  hackable <- function(tr) {
    r <- c(R[tr[1], tr[2]], R[tr[2], tr[3]], R[tr[1], tr[3]])
    if (anyNA(r)) return(FALSE)
    st <- mediation_stats(r, n)
    if (!is.finite(st$z) || !is.finite(st$p_direct)) return(FALSE)
    if (full) st$p_indirect >= alpha || st$p_direct < alpha else st$p_indirect >= alpha
  }
  if (is.null(predictor) && is.null(mediator) && is.null(outcome)) {
    triples <- as.matrix(expand.grid(x = seq_len(p), m = seq_len(p), y = seq_len(p)))
    triples <- triples[apply(triples, 1, function(t) length(unique(t)) == 3L), , drop = FALSE]
    triples <- triples[sample.int(nrow(triples)), , drop = FALSE]
    tr <- NULL
    for (s in seq_len(nrow(triples))) if (hackable(triples[s, ])) { tr <- triples[s, ]; break }
    if (is.null(tr)) stop("No triple of variables has a mediation effect left to hack.", call. = FALSE)
  } else {
    tr <- check_variables(c(predictor, mediator, outcome), p)
    if (length(tr) != 3L || length(unique(tr)) != 3L) {
      stop("`predictor`, `mediator` and `outcome` must be three different variables.",
           call. = FALSE)
    }
    if (!hackable(tr)) {
      stop("This mediation effect is already significant (or cannot be computed).", call. = FALSE)
    }
  }
  tr <- unname(tr)

  r0 <- c(xm = R[tr[1], tr[2]], my = R[tr[2], tr[3]], xy = R[tr[1], tr[3]])
  before <- mediation_stats(r0, n)
  p_target <- stats::runif(1, p_range[1], p_range[2])
  sgn <- if (before$indirect == 0) sample(c(-1, 1), 1) else sign(before$indirect)
  z_target <- sgn * stats::qnorm(1 - p_target / 2)

  r1 <- solve_mediation(r0, n, z_target, full)
  r1r <- round(r1, decimals)
  # Enlarge the change slightly until the rounded values are significant.
  grow <- 1
  not_done <- function(r) {
    st <- mediation_stats(r, n)
    !is.finite(st$z) || st$p_indirect >= alpha || (full && st$p_direct < alpha)
  }
  while (not_done(r1r) && grow < 3) {
    grow <- grow + 0.05
    r1r <- round(pmin(pmax(r0 + grow * (r1 - r0), -0.99), 0.99), decimals)
    if (full) r1r["xy"] <- round(r1r["xm"] * r1r["my"], decimals)
  }
  after <- mediation_stats(r1r, n)

  cells <- rbind(sort(tr[1:2], decreasing = TRUE), sort(tr[2:3], decreasing = TRUE),
                 sort(tr[c(1, 3)], decreasing = TRUE))
  R1 <- set_cells(R, cells, r1r)
  changed <- cells[!same_value(R1[cells], R[cells]), , drop = FALSE]
  out <- perturb_result(R, R1, changed, "mediation",
                        list(n = n, predictor = tr[1], mediator = tr[2], outcome = tr[3], full = full,
                             p_range = p_range, p_target = p_target, alpha = alpha,
                             decimals = decimals))
  out$mediation <- tibble::tibble(
    when = c("before", "after"),
    a = c(before$a, after$a), b = c(before$b, after$b), c_prime = c(before$c, after$c),
    indirect = c(before$indirect, after$indirect),
    z_indirect = c(before$z, after$z),
    p_indirect = c(before$p_indirect, after$p_indirect),
    p_direct = c(before$p_direct, after$p_direct)
  )
  out
}

#' @rdname perturb_qrp
#' @export
perturb_fabricate <- function(R, scope = c("table", "variable", "cells"), k = 1,
                              cells = NULL, variables = NULL, dist = "normal", mean = NULL, sd = NULL,
                              min = NULL, max = NULL, decimals = 2, seed = NULL) {
  check_perturb_R(R)
  check_decimals(decimals)
  scope <- match.arg(scope)
  if (!is.function(dist)) {
    if (!is.character(dist) || length(dist) != 1L ||
        !dist %in% c("normal", "fisher_z", "uniform")) {
      stop('`dist` must be "normal", "fisher_z", "uniform" or a function.', call. = FALSE)
    }
  }
  if (!is.null(seed)) set.seed(seed)
  p <- ncol(R)
  lt <- lower_cells(R)
  sel <- switch(scope,
    table = seq_len(nrow(lt)),
    variable = {
      vars <- pick_variables(p, k, variables, seq_len(p))
      which(lt[, 1] %in% vars | lt[, 2] %in% vars)
    },
    cells = pick_cells(lt, rep(TRUE, nrow(lt)), k, cells, R)
  )
  old <- R[lt[sel, , drop = FALSE]]
  ref <- old[!is.na(old)]
  if (!length(ref)) ref <- 0
  q <- length(sel)
  new <- if (is.function(dist)) {
    v <- dist(q)
    if (!is.numeric(v) || length(v) != q) {
      stop("`dist` must return as many numbers as it is asked for.", call. = FALSE)
    }
    v
  } else switch(dist,
    normal = stats::rnorm(q, if (is.null(mean)) base::mean(ref) else mean,
                          if (is.null(sd)) sd_or_zero(ref) else sd),
    fisher_z = tanh(stats::rnorm(q, if (is.null(mean)) base::mean(atanh(pmin(pmax(ref, -0.99), 0.99))) else mean,
                                 if (is.null(sd)) sd_or_zero(atanh(pmin(pmax(ref, -0.99), 0.99))) else sd)),
    uniform = stats::runif(q, if (is.null(min)) base::min(ref) else min,
                           if (is.null(max)) base::max(ref) else max)
  )
  new <- round(pmin(pmax(new, -0.99), 0.99), decimals)
  R1 <- set_cells(R, lt[sel, , drop = FALSE], new)
  changed <- lt[sel, , drop = FALSE][!same_value(new, old), , drop = FALSE]
  perturb_result(R, R1, changed, "fabricate",
                 list(scope = scope, variables = if (scope == "variable") vars else NULL,
                      dist = if (is.function(dist)) "custom" else dist,
                      mean = mean, sd = sd, min = min, max = max, decimals = decimals))
}

#' @export
print.corr_perturbation <- function(x, ...) {
  cat(sprintf("<corr_perturbation: %s>\n", x$type))
  cat(sprintf("%d cell(s) changed in a %d x %d matrix.\n",
              nrow(x$changes), ncol(x$R), ncol(x$R)))
  if (all(is.finite(x$min_eigen))) {
    cat(sprintf("Smallest eigenvalue: %.4f before, %.4f after.\n",
                x$min_eigen[1], x$min_eigen[2]))
  }
  if (nrow(x$changes)) print(x$changes, n = 10)
  invisible(x)
}

# Internal helpers ---------------------------------------------------------

check_perturb_R <- function(R) {
  if (!is.matrix(R) || !is.numeric(R) || nrow(R) != ncol(R) || nrow(R) < 2) {
    stop("`R` must be a square numeric matrix with at least 2 variables.", call. = FALSE)
  }
  if (!isSymmetric(unname(R), tol = 1e-8)) stop("`R` must be symmetric.", call. = FALSE)
  if (anyNA(diag(R)) || any(abs(diag(R) - 1) > 1e-8)) {
    stop("`R` must have a unit diagonal.", call. = FALSE)
  }
  invisible(TRUE)
}

check_decimals <- function(decimals) {
  if (!is.numeric(decimals) || length(decimals) != 1L || !is.finite(decimals) ||
      decimals != round(decimals) || decimals < 1) {
    stop("`decimals` must be a single whole number of at least 1.", call. = FALSE)
  }
  invisible(TRUE)
}

check_n <- function(n, min_n) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < min_n) {
    stop(sprintf("`n` must be a single number of at least %d.", min_n), call. = FALSE)
  }
  invisible(TRUE)
}

check_p_range <- function(p_range, alpha) {
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!is.numeric(p_range) || length(p_range) != 2L || anyNA(p_range) ||
      p_range[1] <= 0 || p_range[2] >= alpha || p_range[1] > p_range[2]) {
    stop("`p_range` must be two increasing numbers between 0 and `alpha`.", call. = FALSE)
  }
  invisible(TRUE)
}

check_variables <- function(v, p) {
  if (!is.numeric(v) || anyNA(v) || any(v != round(v)) || any(v < 1) || any(v > p)) {
    stop(sprintf("Variable indices must be whole numbers between 1 and %d.", p), call. = FALSE)
  }
  as.integer(v)
}

# Lower-triangle positions (row > col), in column order by default.
lower_cells <- function(R, by = c("col", "row")) {
  by <- match.arg(by)
  p <- ncol(R)
  lt <- which(lower.tri(R), arr.ind = TRUE)
  lt <- if (by == "col") lt[order(lt[, 2], lt[, 1]), , drop = FALSE]
        else lt[order(lt[, 1], lt[, 2]), , drop = FALSE]
  colnames(lt) <- c("row", "col")
  unname(lt)
}

pick_cells <- function(lt, ok, k, cells, R, what = "eligible cells") {
  if (!is.null(cells)) {
    if (is.null(dim(cells)) && length(cells) == 2L) cells <- matrix(cells, 1)
    cells <- as.matrix(cells)
    if (!is.numeric(cells) || ncol(cells) != 2L) {
      stop("`cells` must be a two-column matrix of row and column positions.", call. = FALSE)
    }
    cells <- t(apply(cells, 1, sort, decreasing = TRUE))
    if (any(cells[, 1] == cells[, 2]) || any(cells < 1) || any(cells > ncol(R))) {
      stop("`cells` must name off-diagonal cells of `R`.", call. = FALSE)
    }
    idx <- match(paste(cells[, 1], cells[, 2]), paste(lt[, 1], lt[, 2]))
    if (any(!ok[idx])) stop(sprintf("Some `cells` are not %s.", what), call. = FALSE)
    return(unique(idx))
  }
  if (!is.numeric(k) || length(k) != 1L || k < 1 || k != round(k)) {
    stop("`k` must be a single whole number of at least 1.", call. = FALSE)
  }
  cand <- which(ok)
  if (k > length(cand)) {
    stop(sprintf("`k` = %d, but the matrix has only %d %s.", k, length(cand), what),
         call. = FALSE)
  }
  cand[sample.int(length(cand), k)]
}

pick_variables <- function(p, k, variables, eligible) {
  if (!is.null(variables)) {
    v <- check_variables(variables, p)
    if (!all(v %in% eligible)) stop("Some `variables` cannot take this change.", call. = FALSE)
    return(unique(v))
  }
  if (!is.numeric(k) || length(k) != 1L || k < 1 || k != round(k)) {
    stop("`k` must be a single whole number of at least 1.", call. = FALSE)
  }
  if (k > length(eligible)) {
    stop(sprintf("`k` = %d, but only %d variables can take this change.", k, length(eligible)),
         call. = FALSE)
  }
  eligible[sample.int(length(eligible), k)]
}

set_cells <- function(R, cells, values) {
  R[cells] <- values
  R[cells[, 2:1, drop = FALSE]] <- values
  R
}

same_value <- function(a, b) (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & a == b)

perturb_result <- function(R0, R1, cells, type, params) {
  cells <- matrix(cells, ncol = 2)
  ij <- cbind(pmin(cells[, 1], cells[, 2]), pmax(cells[, 1], cells[, 2]))
  ord <- order(ij[, 1], ij[, 2])
  ij <- ij[ord, , drop = FALSE]
  changes <- tibble::tibble(i = as.integer(ij[, 1]), j = as.integer(ij[, 2]),
                            before = R0[ij], after = R1[ij])
  min_eig <- function(M) {
    if (anyNA(M)) return(NA_real_)
    min(eigen(M, symmetric = TRUE, only.values = TRUE)$values)
  }
  structure(list(R = R1, original = R0, changes = changes, type = type, params = params,
                 min_eigen = c(before = min_eig(R0), after = min_eig(R1))),
            class = "corr_perturbation")
}

# Decimal decimals of |x| rounded to `decimals`, one row per value.
digit_matrix <- function(x, decimals) {
  a <- round(abs(x) * 10^decimals)
  a[is.na(a)] <- 0
  a <- pmin(a, 10^decimals - 1)
  t(vapply(a, function(v) as.integer(strsplit(formatC(v, width = decimals, flag = "0"), "")[[1]]),
           integer(decimals)))
}

sd_or_zero <- function(x) if (length(x) > 1) stats::sd(x) else 0

# Two-sided p-value of a correlation and the correlation with a given p.
r_pvalue <- function(r, n) {
  t <- r * sqrt((n - 2) / pmax(1 - r^2, .Machine$double.eps))
  2 * stats::pt(-abs(t), n - 2)
}
r_critical <- function(p, n) {
  t <- stats::qt(1 - p / 2, n - 2)
  t / sqrt(n - 2 + t^2)
}

# Simple mediation X -> M -> Y from the three correlations (standardized
# paths; Sobel test of a*b; t test of the direct effect).
mediation_stats <- function(r, n) {
  rxm <- r[[1]]; rmy <- r[[2]]; rxy <- r[[3]]
  a <- rxm
  den <- 1 - rxm^2
  b <- (rmy - rxy * rxm) / den
  cp <- (rxy - rmy * rxm) / den
  r2 <- (rxy^2 + rmy^2 - 2 * rxy * rmy * rxm) / den
  se_a <- sqrt((1 - a^2) / (n - 2))
  se_b <- sqrt(max(1 - r2, 1e-12) / ((n - 3) * den))
  ab <- a * b
  se_ab <- sqrt(b^2 * se_a^2 + a^2 * se_b^2)
  z <- ab / se_ab
  if (!is.finite(z)) z <- NA_real_
  list(a = a, b = b, c = cp, indirect = ab, z = z,
       p_indirect = 2 * stats::pnorm(-abs(z)),
       p_direct = 2 * stats::pt(-abs(cp / se_b), n - 3))
}

# Smallest change (sum of squares) to (r_xm, r_my, r_xy) that gives a Sobel
# z of z_target (and, with full = TRUE, a zero direct effect: r_xy = r_xm r_my).
solve_mediation <- function(r0, n, z_target, full) {
  build <- function(u) {
    r <- tanh(atanh(pmin(pmax(r0, -0.99), 0.99)) + u)
    if (full) r[3] <- r[1] * r[2]
    stats::setNames(r, c("xm", "my", "xy"))
  }
  obj <- function(u) {
    r <- build(u)
    st <- mediation_stats(r, n)
    if (!is.finite(st$z) || any(abs(r) > 0.99)) return(1e6)
    sum((r - r0)^2) + 50 * (st$z - z_target)^2
  }
  starts <- list(c(0, 0, 0), c(0.1, 0.1, 0) * sign(z_target),
                 c(0, 0.3, 0) * sign(z_target), c(0.3, 0, 0) * sign(z_target))
  best <- NULL
  for (s in starts) {
    fit <- stats::optim(s, obj, method = "BFGS")
    if (is.null(best) || fit$value < best$value) best <- fit
  }
  r1 <- build(best$par)
  # Polish along the same direction so that z hits the target.
  f <- function(t) mediation_stats(build(t * best$par), n)$z - z_target
  lo <- f(0.5); hi <- f(2)
  if (is.finite(lo) && is.finite(hi) && lo * hi < 0) {
    t <- stats::uniroot(f, c(0.5, 2), tol = 1e-10)$root
    r1 <- build(t * best$par)
  }
  r1
}
