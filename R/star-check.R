# -----------------------------------------------------------------------------
# Do the significance levels that a table claims fit its correlations and n?
#
# For a Pearson correlation, r and n give the p-value. The printed r stands for a
# range of values, and so does an n that differs between cells, so each cell has a
# range of possible p-values. A cell is flagged only if no p-value in that range
# fits its level.
# -----------------------------------------------------------------------------

# Two-sided p-value of a Pearson correlation of size `a` >= 0.
.cor_p <- function(a, n) {
  a <- pmin(a, 1)
  2 * stats::pt(-a * sqrt((n - 2) / (1 - a^2)), n - 2)
}

# Smallest and largest sample size per cell, as two matrices.
.n_range <- function(n, p) {
  whole <- function(x) {
    x <- x[!is.na(x)]
    is.numeric(x) && length(x) && all(is.finite(x) & x >= 3 & x == round(x))
  }
  if (is.matrix(n)) {
    ok <- is.numeric(n) && all(dim(n) == p) && whole(n[upper.tri(n)]) &&
      isTRUE(all.equal(unname(n)[upper.tri(n)], t(unname(n))[upper.tri(n)]))
    if (!ok) {
      stop(
        sprintf("A matrix `n` must be symmetric, %d x %d, with ", p, p),
        "whole numbers of 3 or more.", call. = FALSE
      )
    }
    return(list(min = unname(n), max = unname(n)))
  }
  if (!is.numeric(n) || !length(n) %in% 1:2 || anyNA(n) || !whole(n)) {
    stop(
      "`n` must be the sample size: one whole number of 3 or more, the smallest and ",
      "largest (`c(180, 200)`), or a matrix with one per cell.",
      call. = FALSE
    )
  }
  list(min = matrix(min(n), p, p), max = matrix(max(n), p, p))
}

.validate_sig <- function(sig, p) {
  off <- if (is.matrix(sig) && all(dim(sig) == p)) sig[row(sig) != col(sig)]
  if (is.character(sig)) {
    stop("`sig` must hold significance levels (.05), not symbols. ",
      "`parse_corr_table()` reads symbols.", call. = FALSE)
  }
  sig <- if (is.matrix(sig)) unname(sig) else sig
  ok <- !is.null(off) && (is.numeric(off) || all(is.na(off))) &&
    all(is.na(off) | (off > 0 & off <= 1)) &&
    identical(is.na(sig[upper.tri(sig)]), is.na(t(sig)[upper.tri(sig)])) &&
    all(sig[upper.tri(sig)] == t(sig)[upper.tri(sig)], na.rm = TRUE)
  if (!ok) {
    stop(
      sprintf(
        paste0(
          "`sig` must be a symmetric %d x %d matrix with the significance level of ",
          "each cell: .05 for p < .05, 1 for not significant, NA for not stated."
        ),
        p, p
      ),
      call. = FALSE
    )
  }
  if (!any(!is.na(off))) {
    stop("`sig` states no significance level for any cell.", call. = FALSE)
  }
  sig
}

#' Check significance levels against the correlations and the sample size
#'
#' The p-value of a Pearson correlation follows from r and n. This function checks
#' whether the significance level that a table claims for each correlation, usually
#' with stars, is possible for the printed correlation and sample size. It finds
#' errors that leave the matrix possible, such as a misplaced decimal point (.05 for
#' .50), which [check_corr_psd()] often misses.
#'
#' A cell is `inconsistent` only if no value that rounds to the printed correlation,
#' and no sample size in the given range, gives a p-value that fits the claim.
#'
#' @section What a level claims:
#' If a table uses the levels .05, .01 and .001, a correlation marked .01 claims
#' .001 <= p < .01: with a smaller p-value it would have the next mark. A
#' correlation that is not significant (1 in `sig`) claims p >= .05. Only levels that
#' occur in `sig` are used for this, unless you give `levels`.
#'
#' @section Before reading a flag as an error:
#' One flagged cell among many that fit points to a typing error in that cell, in the
#' correlation or in its symbol. Many flagged cells usually mean that an assumption is
#' wrong: the key, the sample size, or the number of tails. Other causes are
#' p-values corrected for multiple tests, other kinds of correlation or test
#' (Spearman, partial, multilevel, bootstrap), and pairwise deletion with a sample
#' size that differs more than stated. Cells close to a limit can also be flagged if
#' the article used Fisher's z instead of the t-test.
#'
#' @inheritParams check_corr_psd
#' @param sig The significance level that each cell claims, a symmetric matrix: .05
#'   for p < .05, 1 for "not significant", `NA` if the table does not say.
#'   [parse_corr_table()] returns it as `sig`.
#' @param n The sample size: one number, the smallest and the largest if it differs
#'   between cells (`c(180, 200)`), or a matrix with one per cell.
#' @param tails 2 or 1, for two-tailed or one-tailed tests. There is no default,
#'   because the wrong number flags correct tables. If the article does not say, use
#'   `c(1, 2)`: a cell is then flagged only if it fits neither.
#' @param levels All levels that the table marks, such as `c(.05, .01, .001)`.
#'   `NULL` (default) uses those that occur in `sig`.
#' @return A list of class `corr_star_check` with
#'   * `verdict`: `"inconsistent"` if any cell is, otherwise `"consistent"`;
#'   * `cells`: a data frame with one row per cell above the diagonal: `i`, `j`, `r`,
#'     `sig`, `p_min` and `p_max` (the possible p-values), `verdict`
#'     (`"consistent"`, `"inconsistent"`, or `"not tested"` for cells without a
#'     correlation, level or sample size), `problem` (`"r too small"` or
#'     `"r too large"` for the level), and the names `var_i` and `var_j`;
#'   * `levels`, `tails` and `rounding`: the settings used.
#' @examples
#' R <- matrix(c(1,   .42, .05,
#'               .42, 1,   .25,
#'               .05, .25, 1), 3, 3)
#' # .42 and .05 marked p < .001, .25 marked p < .05
#' sig <- matrix(c(NA,   .001, .001,
#'                 .001, NA,   .05,
#'                 .001, .05,  NA), 3, 3)
#' check_corr_stars(R, sig, n = 100, tails = 2, decimals = 2)
#' @seealso [parse_corr_table()], which reads the symbols; [check_corr_psd()]. The tutorial
#'   [Checking a printed table, step by step](https://ianhussey.github.io/port/articles/checking-a-printed-table.html).
#' @export
check_corr_stars <- function(
  R,
  sig,
  n,
  tails,
  decimals = NULL,
  delta = NULL,
  levels = NULL,
  rounding = c("nearest", "truncate", "floor", "ceiling")
) {
  rounding <- match.arg(rounding)
  if (missing(tails) || !is.numeric(tails) || !length(tails) ||
    !all(tails %in% 1:2)) {
    stop(
      "Set `tails`: 2 for two-tailed tests, 1 for one-tailed tests, or `c(1, 2)` if ",
      "the article does not say.",
      call. = FALSE
    )
  }
  if (missing(n)) {
    stop("Set `n`, the sample size of the correlations.", call. = FALSE)
  }
  tab <- .numeric_table(R)
  R <- unname(.validate_corr(tab$R))
  p <- nrow(R)
  .validate_precision(decimals, delta, rounding, p)
  .report_input(tab$R, if (is.null(delta)) decimals)
  sig <- .validate_sig(sig, p)
  size <- .n_range(n, p)
  if (is.null(levels)) {
    levels <- unique(sig[upper.tri(sig)])
    levels <- levels[!is.na(levels) & levels < 1]
    if (!length(levels)) {
      stop("No cell in `sig` has a level below 1. Set `levels` to the levels that the ",
        "table marks, for example `levels = .05`.", call. = FALSE)
    }
  } else if (!is.numeric(levels) || !length(levels) || anyNA(levels) ||
    any(levels <= 0 | levels >= 1) ||
    !all(sig[upper.tri(sig)] %in% c(NA, 1, levels))) {
    stop("`levels` must lie between 0 and 1 and include every level in `sig`.",
      call. = FALSE)
  }
  levels <- sort(unique(levels))

  box <- .table_box(R, decimals, delta, rounding)
  at <- which(upper.tri(R), arr.ind = TRUE)
  at <- at[order(at[, 1L], at[, 2L]), , drop = FALSE]
  r <- R[at]
  level <- sig[at]
  lo <- box$lo[at]
  hi <- box$hi[at]
  smallest <- ifelse(lo <= 0 & hi >= 0, 0, pmin(abs(lo), abs(hi)))
  largest <- pmax(abs(lo), abs(hi))
  p_min <- .cor_p(largest, size$max[at]) / if (1 %in% tails) 2 else 1
  p_max <- .cor_p(smallest, size$min[at]) / if (2 %in% tails) 1 else 2
  # Not significant in a one-tailed test: the correlation may have the unexpected
  # sign, and its p-value is then above one half.
  if (1 %in% tails) {
    p_max[!is.na(level) & level == 1] <- 1
  }
  below <- vapply(level, function(l) max(0, levels[levels < l]), numeric(1))
  # Rounding errors in the p-value may not flag a cell.
  slack <- 1e-9
  tested <- !is.na(r) & !is.na(level) & !is.na(p_min) & !is.na(p_max)
  small <- tested & p_min > level * (1 + slack)
  large <- tested & p_max < below * (1 - slack)
  verdict <- ifelse(!tested, "not tested",
    ifelse(small | large, "inconsistent", "consistent"))
  p_min[!tested] <- p_max[!tested] <- NA
  cells <- tibble::tibble(
    i = as.integer(at[, 1L]), j = as.integer(at[, 2L]), r = r, sig = level,
    p_min = p_min, p_max = p_max, verdict = verdict,
    problem = ifelse(small, "r too small", ifelse(large, "r too large", NA_character_)),
    var_i = .var_names(at[, 1L], tab$vars), var_j = .var_names(at[, 2L], tab$vars)
  )
  structure(
    list(
      verdict = if (any(small | large)) "inconsistent" else "consistent",
      cells = cells, levels = levels, tails = sort(unique(tails)), rounding = rounding
    ),
    class = "corr_star_check"
  )
}

#' @export
print.corr_star_check <- function(x, max = 10L, ...) {
  cells <- x$cells
  bad <- cells[cells$verdict == "inconsistent", ]
  tested <- sum(cells$verdict != "not tested")
  cat("<corr_star_check>  ", toupper(x$verdict), "\n", sep = "")
  cat(sprintf("  %d of %d tested cells do not fit their significance level",
    nrow(bad), tested))
  if (tested < nrow(cells)) cat(sprintf(" (%d not tested)", nrow(cells) - tested))
  cat("\n")
  cat(sprintf("  levels: %s; tails: %s\n", paste(format(x$levels, drop0trailing = TRUE,
    trim = TRUE), collapse = ", "), paste(x$tails, collapse = " or ")))
  if (!nrow(bad)) {
    return(invisible(x))
  }
  vars <- if (anyNA(cells$var_i)) NULL else TRUE
  shown <- utils::head(bad, max)
  for (k in seq_len(nrow(shown))) {
    b <- shown[k, ]
    range <- unique(formatC(c(b$p_min, b$p_max), format = "g", digits = 2))
    cat(sprintf(
      "  (%d,%d)%s: r = %s is too %s for %s; p is %s\n", b$i, b$j,
      if (is.null(vars)) "" else paste0(" ", b$var_i, " & ", b$var_j),
      format(b$r), sub("r too ", "", b$problem),
      if (b$sig == 1) "\"not significant\"" else paste("p <", format(b$sig)),
      if (length(range) == 1L) paste("about", range) else {
        paste(range, collapse = " to ")
      }
    ))
  }
  if (nrow(bad) > max) cat(sprintf("  ... and %d more, see `$cells`\n", nrow(bad) - max))
  cat(strwrap(paste0(
    if (nrow(bad) > 0.2 * tested && nrow(bad) > 1L) {
      paste0("Many cells do not fit, so check the assumptions first: the key of the ",
        "symbols, the sample size and the number of tails. ")
    } else {
      "Check these cells in the article: the correlation or its symbol may be wrong. "
    },
    "Corrections for multiple tests and other tests than that of a Pearson ",
    "correlation can also cause this."
  ), width = 76, prefix = "  "), sep = "\n")
  invisible(x)
}
