# -----------------------------------------------------------------------------
# Checks for input that was probably typed or read wrongly.
#
# Most such errors leave a table that is still possible, so the verdict alone does
# not reveal them. .input_problems() lists them all; check_corr_input() returns the
# list, and the functions that test a table report it as one warning
# (or error). Every check has to stay quiet on nearly all correct tables.
# -----------------------------------------------------------------------------

# One row of the list. severity: "error" (the table cannot be tested as it stands)
# or "warning" (check it against the source).
.problem <- function(check, severity, cells, message) {
  data.frame(
    check = check, severity = severity, cells = cells, message = message,
    stringsAsFactors = FALSE
  )
}

# "(1,2), (1,5), (3,4) and 7 more", or variable names / numbers.
.fmt_cells <- function(idx, max = 5L) {
  if (is.matrix(idx)) {
    names_idx <- rownames(idx)
    idx <- .cell_label(idx)
    if (!is.null(names_idx)) idx <- paste(idx, names_idx)
  }
  n <- length(idx)
  out <- paste(idx[seq_len(min(n, max))], collapse = ", ")
  if (n > max) sprintf("%s and %d more", out, n - max) else out
}

# Row names that .fmt_cells() adds to the positions. They survive taking a subset.
.name_cells <- function(idx, vars) {
  rownames(idx) <- if (!is.null(vars) && nrow(idx)) {
    paste(vars[idx[, 1L]], "&", vars[idx[, 2L]])
  }
  idx
}

.fits_decimals <- function(x, d) {
  abs(x * 10^d - round(x * 10^d)) < 1e-6
}

# R: a square numeric matrix, possibly with NA, not yet validated. `decimals` is
# NULL, a number or a matrix; `text` the values as typed, if known.
.input_problems <- function(R, decimals = NULL, reliability = NULL, text = NULL) {
  p <- nrow(R)
  vars <- .table_vars(R)
  out <- list(
    .names_order_problem(R, reliability),
    .diagonal_problem(R),
    .triangles_problem(R)
  )
  # The cells of the upper triangle, taken from the lower one where that is all
  # there is.
  dimnames(R) <- NULL
  low <- is.na(R) & !is.na(t(R))
  R[low] <- t(R)[low]
  cells <- .name_cells(which(upper.tri(R), arr.ind = TRUE), vars)
  r <- R[cells]
  D <- if (is.matrix(decimals)) {
    if (all(dim(decimals) == p)) decimals[cells] else NULL
  } else if (length(decimals) == 1L) {
    rep(decimals, length(r))
  }
  if (!is.numeric(D) || anyNA(D)) {
    D <- NULL
  }
  long <- attr(text, "false_digits")
  if (!is.null(text)) {
    text[low] <- t(text)[low]
    text <- text[cells]
  }
  # Used where the declared decimals are not known: the largest number shown.
  shown <- NULL
  if (is.null(D)) {
    x <- r[!is.na(r)]
    shown <- Find(function(d) all(.fits_decimals(x, d)), 0:6) %||% 7L
  }
  out <- c(out, list(
    .range_problem(r, cells),
    .false_digits_problem(long, vars),
    .precision_problem(r, D %||% rep(shown, length(r)), cells, !is.null(D)),
    .typed_decimals_problem(text, r, cells),
    .zeros_problem(r, D %||% rep(shown, length(r)), cells),
    .unit_problem(r, cells),
    .duplicate_problem(R, vars),
    .missing_problem(r),
    .reliability_problem(reliability, vars)
  ))
  do.call(rbind, c(list(.problem(
    character(), character(), character(), character()
  )), out))
}

# --- layout ------------------------------------------------------------------

.same_set_other_order <- function(a, b) {
  !is.null(a) && !is.null(b) && length(a) == length(b) &&
    !anyDuplicated(a) && !anyDuplicated(b) &&
    setequal(a, b) && !identical(as.character(a), as.character(b))
}

.names_order_problem <- function(R, reliability) {
  rn <- rownames(R)
  cn <- colnames(R)
  out <- NULL
  if (.same_set_other_order(rn, cn)) {
    out <- .problem(
      "names_order", "error", .fmt_cells(rn[rn != cn]),
      paste0(
        "The rows are in another order than the columns. Use the same order, ",
        "for example `R[colnames(R), ]`."
      )
    )
  }
  vars <- cn %||% rn
  if (length(reliability) == nrow(R) &&
    .same_set_other_order(names(reliability), vars)) {
    out <- rbind(out, .problem(
      "reliability_order", "error", .fmt_cells(vars[names(reliability) != vars]),
      paste0(
        "The named reliabilities are in another order than the variables. Use ",
        "`reliability[colnames(R)]`."
      )
    ))
  }
  out
}

.diagonal_problem <- function(R) {
  d <- diag(R)
  bad <- which(is.na(d) | abs(d - 1) > 1e-8)
  if (!length(bad)) {
    return(NULL)
  }
  .problem(
    "diagonal", "error", .fmt_cells(.var_label(bad, .table_vars(R))),
    paste0(
      "The diagonal is not 1.",
      .diagonal_hint(d),
      if (anyNA(d)) " Set empty diagonal cells to 1."
    )
  )
}

# A cell given in both triangles with different values.
.triangle_differences <- function(R, tol = 1e-4) {
  vars <- .table_vars(R)
  dimnames(R) <- NULL
  bad <- which(upper.tri(R) & !is.na(R) & !is.na(t(R)) & abs(R - t(R)) > tol,
    arr.ind = TRUE)
  .name_cells(bad, vars)
}

.triangles_problem <- function(R) {
  bad <- .triangle_differences(R)
  if (!nrow(bad)) {
    return(NULL)
  }
  .problem("triangles", "error", .fmt_cells(bad), .triangles_message(R, bad))
}

.triangles_message <- function(R, bad = .triangle_differences(R)) {
  sprintf(
    paste0(
      "The two triangles differ in %d of %d cells. If they hold two samples, or ",
      "raw and corrected correlations, test one triangle at a time. If it is only ",
      "one or a few cells, one of the two values is wrong."
    ),
    nrow(bad), nrow(R) * (nrow(R) - 1L) / 2L
  )
}

# --- values ------------------------------------------------------------------

.range_problem <- function(r, cells) {
  big <- !is.na(r) & abs(r) > 1
  if (!any(big)) {
    return(NULL)
  }
  # 35 for .35, 5 for .05: a whole number of 2 or more.
  whole <- big & abs(r) >= 2 & .fits_decimals(r, 0)
  out <- NULL
  if (any(whole)) {
    out <- .problem(
      "decimal_point", "error", .fmt_cells(cells[whole, , drop = FALSE]),
      .decimal_point_message(r, whole)
    )
  }
  minus <- .minus_as_2(r)
  if (any(minus)) {
    out <- rbind(out, .problem(
      "minus_sign", "error", .fmt_cells(cells[minus, , drop = FALSE]),
      .minus_sign_message(r, minus)
    ))
  }
  if (any(big & !whole & !minus)) {
    out <- rbind(out, .problem(
      "range", "warning", .fmt_cells(cells[big & !whole & !minus, , drop = FALSE]),
      "Correlations lie between -1 and 1."
    ))
  }
  out
}

.decimal_point_message <- function(r, whole) {
  n <- sum(whole)
  total <- sum(!is.na(r))
  sprintf(
    paste0(
      "%d of %d correlations %s such as %s, probably typed without the decimal ",
      "point (35 for .35, 5 for .05). %s"
    ),
    n, total, if (n == 1L) "is a whole number" else "are whole numbers",
    format(r[whole][1L]),
    if (n > total / 2) {
      "For two decimals, use `R / 100` with the diagonal set back to 1."
    } else {
      "Correct the values."
    }
  )
}

# The minus sign of some PDFs is copied as a 2, so that -.12 becomes 2.12.
.minus_as_2 <- function(r) {
  !is.na(r) & r > 2 & r < 3 & !.fits_decimals(r, 0)
}

.minus_sign_message <- function(r, minus) {
  first <- r[minus][1L]
  sprintf(
    paste0(
      "%d of %d correlations lie between 2 and 3, such as %s. Text copied from some ",
      "PDFs has a 2 in place of a minus sign, so this may be %s. Check the article ",
      "and correct the values."
    ),
    sum(minus), sum(!is.na(r)), format(first), format(-(first - 2))
  )
}

# More digits than a double holds reliably, rounded by .round_false_digits(). `long`
# marks them in the whole table: the diagonal can hold reliabilities.
.false_digits_problem <- function(long, vars) {
  if (is.null(long) || !any(long)) {
    return(NULL)
  }
  long <- long | t(long)
  cells <- .name_cells(
    which(long & upper.tri(long, diag = TRUE), arr.ind = TRUE), vars
  )
  .problem(
    "false_digits", "warning", .fmt_cells(cells),
    paste0(
      "Values with more than 15 digits, as Excel stores them (0.28999999999999998 ",
      "for .29). They were rounded to 15 digits. Excel also drops zeros at the end, ",
      "so set `decimals` to the number printed in the article."
    )
  )
}

# Stop for whole numbers of 2 or more and for a minus sign read as a 2. Called
# wherever a table is validated: "inconsistent" would present a typing error as a
# finding.
.stop_misread_values <- function(R) {
  r <- R[upper.tri(R)]
  whole <- !is.na(r) & abs(r) >= 2 & .fits_decimals(r, 0)
  if (any(whole)) {
    cells <- .name_cells(which(upper.tri(R), arr.ind = TRUE), .table_vars(R))
    cells <- cells[whole, , drop = FALSE]
    stop(.decimal_point_message(r, whole), " Cells: ", .fmt_cells(cells), ".",
      call. = FALSE)
  }
  minus <- .minus_as_2(r)
  if (any(minus)) {
    cells <- .name_cells(which(upper.tri(R), arr.ind = TRUE), .table_vars(R))
    cells <- cells[minus, , drop = FALSE]
    stop(.minus_sign_message(r, minus), " Cells: ", .fmt_cells(cells), ".",
      call. = FALSE)
  }
  invisible()
}

# Values against the declared decimals: more decimals than declared, or too many
# values that end in zero. In a table that really has d decimals, one value in ten
# ends in zero. Zeros and ones say nothing about precision.
.precision_problem <- function(r, D, cells, declared, level = 0.001) {
  out <- NULL
  if (declared) {
    finer <- !is.na(r) & !.fits_decimals(r, D)
    if (any(finer)) {
      out <- .problem(
        "more_decimals", "warning", .fmt_cells(cells[finer, , drop = FALSE]),
        sprintf(
          paste0(
            "%d of %d values have more decimals than declared. The rounding ",
            "range is then too wide, and errors can be missed."
          ),
          sum(finer), sum(!is.na(r))
        )
      )
    }
  }
  use <- !is.na(r) & r != 0 & abs(r) != 1 & D >= 2
  if (sum(use) < 4L) {
    return(out)
  }
  short <- use & .fits_decimals(r, D - 1)
  n <- sum(use)
  k <- sum(short)
  if (k < n && stats::pbinom(k - 1, n, 0.1, lower.tail = FALSE) >= level) {
    return(out)
  }
  d <- sort(unique(D[use]))
  msg <- if (k == n && length(d) == 1L) {
    sprintf(
      paste0(
        "Every reported value fits %d decimal place(s), but %s. If the table was ",
        "printed to fewer decimals, set `decimals` accordingly: a range that is ",
        "too narrow can flag a valid table."
      ),
      as.integer(d - 1),
      sprintf("`decimals = %d`", as.integer(d))
    )
  } else {
    sprintf(
      paste0(
        "%d of %d values end in zero at %s decimals, where one in ten is expected. ",
        "Some cells were probably printed with fewer decimals. Give `decimals` as ",
        "a matrix with the number for each cell: a range that is too narrow can ",
        "flag a valid table."
      ),
      k, n, if (length(d) == 1L) as.integer(d) else "the declared"
    )
  }
  rbind(out, .problem(
    "fewer_decimals", "warning", .fmt_cells(cells[short, , drop = FALSE]), msg
  ))
}

# Values as typed: .5 among values with two decimals is .50 or .05.
.typed_decimals_problem <- function(text, r, cells) {
  if (is.null(text)) {
    return(NULL)
  }
  d <- .typed_decimals(text)
  use <- !is.na(r) & r != 0 & abs(r) != 1 & abs(r) < 2
  if (sum(use) < 4L) {
    return(NULL)
  }
  usual <- stats::median(d[use])
  short <- use & d < usual
  # Spreadsheets drop all zeros at the end. Only a table that keeps some of them
  # shows that .5 was not meant as .50.
  keeps_zeros <- any(use & d >= usual & grepl("0$", text))
  if (!any(short) || !keeps_zeros) {
    return(NULL)
  }
  .problem(
    "typed_decimals", "warning", .fmt_cells(cells[short, , drop = FALSE]),
    sprintf(
      paste0(
        "Values typed with fewer decimals than the others, such as %s. A zero may ",
        "be missing at the end (.5 for .50) or after the point (.5 for .05)."
      ),
      text[short][1L]
    )
  )
}

# Number of decimals in values typed as text.
.typed_decimals <- function(text) {
  frac <- sub("^[^.]*\\.?", "", trimws(text))
  nchar(frac)
}

# Many exact zeros, few values close to zero. The density of correlations is flat
# over a few rounding steps, so a zero should be about as common as .01.
.zeros_problem <- function(r, D, cells, level = 0.001) {
  use <- !is.na(r) & D >= 2 & D <= 6
  if (!any(use)) {
    return(NULL)
  }
  zero <- use & r == 0
  near <- use & r != 0 & abs(r) <= 5 * 10^-D + 1e-9
  expected <- (sum(near) + 1) / 10
  if (stats::ppois(sum(zero) - 1, expected, lower.tail = FALSE) >= level) {
    return(NULL)
  }
  .problem(
    "zeros", "warning", .fmt_cells(cells[zero, , drop = FALSE]),
    sprintf(
      paste0(
        "%d correlations are exactly 0, but only %d are close to it. If the zeros ",
        "stand for blank or non-significant cells, set them to NA."
      ),
      sum(zero), sum(near)
    )
  )
}

.unit_problem <- function(r, cells) {
  one <- !is.na(r) & abs(r) == 1
  if (!any(one)) {
    return(NULL)
  }
  .problem(
    "perfect", "warning", .fmt_cells(cells[one, , drop = FALSE]),
    paste0(
      "A correlation of exactly 1 or -1 between two variables. Check that a row ",
      "was not entered twice."
    )
  )
}

# Two variables with the same correlations with all others.
.duplicate_problem <- function(R, vars = NULL) {
  p <- nrow(R)
  if (p < 6L) {
    return(NULL)
  }
  diag(R) <- NA
  found <- NULL
  for (i in seq_len(p - 1L)) {
    for (j in seq(i + 1L, p)) {
      a <- R[i, -c(i, j)]
      b <- R[j, -c(i, j)]
      both <- !is.na(a) & !is.na(b)
      if (sum(both) >= 4L && all(abs(a[both] - b[both]) < 1e-9) &&
        length(unique(a[both])) >= 3L) {
        found <- rbind(found, c(i, j))
      }
    }
  }
  if (is.null(found)) {
    return(NULL)
  }
  .problem(
    "duplicate", "warning", .fmt_cells(.name_cells(found, vars)),
    paste0(
      "Two variables have the same correlations with all others. Check that a row ",
      "was not entered twice."
    )
  )
}

.missing_problem <- function(r) {
  share <- mean(is.na(r))
  if (is.nan(share) || share <= 0.5) {
    return(NULL)
  }
  .problem(
    "missing", "warning", "",
    sprintf(
      paste0(
        "%.0f%% of the correlations are missing. Missing cells can take any value, ",
        "so few errors can be found."
      ),
      100 * share
    )
  )
}

.reliability_problem <- function(reliability, vars = NULL) {
  if (!is.numeric(reliability)) {
    return(NULL)
  }
  bad <- which(!is.na(reliability) & (reliability <= 0 | reliability > 1))
  if (!length(bad)) {
    return(NULL)
  }
  .problem(
    "reliability_range", "error",
    .fmt_cells(.var_label(bad, if (length(reliability) > 1L) vars)),
    .reliability_range_message(reliability)
  )
}

.reliability_range_message <- function(reliability) {
  paste0(
    "`reliability` values must lie in (0, 1].",
    if (any(reliability >= 2, na.rm = TRUE)) {
      " Was the decimal point left out (85 for .85)?"
    }
  )
}

# --- reporting ---------------------------------------------------------------

# Raise the problems from inside a test: an error for wrongly ordered names, else
# one warning that lists everything. The other errors are left to the validation,
# which stops for them in every function. The warning has a class, so that it can
# be muffled on its own.
.report_input <- function(R, decimals = NULL, reliability = NULL, text = NULL) {
  if (!is.matrix(R) || !is.numeric(R) || nrow(R) != ncol(R) || nrow(R) < 2L ||
    any(is.infinite(R))) {
    return(invisible())
  }
  pr <- .input_problems(R, decimals, reliability, text)
  order <- pr$check %in% c("names_order", "reliability_order")
  if (any(order)) {
    stop(paste(pr$message[order], collapse = " "), call. = FALSE)
  }
  # Out-of-range values are the stated reason of the verdict already.
  pr <- pr[pr$severity == "warning" & pr$check != "range", , drop = FALSE]
  if (nrow(pr)) {
    msg <- paste0(pr$message, ifelse(pr$cells == "", "",
      sprintf(" Cells: %s.", pr$cells)))
    if (length(msg) > 1L) {
      msg <- paste0("\n", paste0("* ", msg, collapse = "\n"))
    }
    warning(structure(
      class = c("corr_input_warning", "warning", "condition"),
      list(message = paste0("Check the input. ", paste(msg, collapse = "")), call = NULL)
    ))
  }
  invisible()
}

.muffle_input_warnings <- function(expr) {
  withCallingHandlers(expr, corr_input_warning = function(w) {
    invokeRestart("muffleWarning")
  })
}

# Warn if one variable is almost fully predicted by the others, as a total score is by
# its subscales. Their measurement errors are then shared, so the correction for
# attenuation does not hold. Rounding can make such a table slightly non-PSD, so the
# smallest eigenvalue is first raised to `floor`.
.warn_total <- function(R, vars = NULL, max_r2 = 0.98, floor = 1e-3) {
  p <- nrow(R)
  if (p < 3L || anyNA(R)) {
    return(invisible())
  }
  low <- min(eigen(R, symmetric = TRUE, only.values = TRUE)$values)
  if (low < -0.1) {
    return(invisible())
  }
  shift <- max(0, floor - low)
  r2 <- 1 - 1 / ((1 + shift) * diag(solve(R + shift * diag(p))))
  if (max(r2) > max_r2) {
    warning(structure(
      class = c("corr_input_warning", "warning", "condition"),
      list(
        message = sprintf(
          paste0(
            "Check the input. Variable %s is almost fully predicted by the others ",
            "(R squared %.2f). If the table has a total score with its subscales, ",
            "remove the total: their measurement errors are shared, and the ",
            "correction for attenuation then gives invalid matrices."
          ),
          .var_label(which.max(r2), vars), max(r2)
        ),
        call = NULL
      )
    ))
  }
  invisible()
}

#' Check a correlation table for typing and reading errors
#'
#' Lists signs that a table was typed or read wrongly, whether or not they make it
#' inconsistent. Most such errors leave a table that is still possible, so
#' [check_corr_psd()] alone does not reveal them. All functions that test a table
#' run the same checks and give one warning; use this
#' function to see the list, or to check a table before testing it.
#'
#' A listed problem is a reason to look at the source again, not proof of an error.
#'
#' @section Checks:
#' Problems with severity `"error"` have to be solved before the table can be
#' tested:
#' * `names_order`, `reliability_order`: the rows, or the named reliabilities, are
#'   in another order than the columns.
#' * `diagonal`: the diagonal is not 1. It may hold reliabilities.
#' * `triangles`: the two triangles differ.
#' * `decimal_point`: whole numbers of 2 or more, such as 35 for .35 or 5 for .05.
#' * `minus_sign`: values between 2 and 3, such as 2.12. The text of some PDFs has a 2
#'   in place of a minus sign (2.12 for -.12).
#' * `reliability_range`: a reliability outside (0, 1].
#'
#' Problems with severity `"warning"`:
#' * `range`: a correlation beyond 1 or -1. The table is then `inconsistent`.
#' * `false_digits`: for tables given as text only, values with more than 15 digits, as
#'   Excel stores them (0.28999999999999998 for .29). They are rounded to 15
#'   significant digits.
#' * `more_decimals`: values with more decimals than declared.
#' * `fewer_decimals`: too many values end in zero for the declared decimals, or for
#'   the largest number of decimals in the table if none are declared (binomial test
#'   against one in ten, p < .001). Some cells probably have fewer decimals, which can
#'   make a valid table look inconsistent.
#' * `typed_decimals`: for tables given as text only, values typed with fewer
#'   decimals than the others, such as .5, which may be .50 or .05. Only if other
#'   values keep their zero at the end, because spreadsheets drop them all.
#' * `zeros`: many correlations of exactly 0 but few close to it (Poisson test,
#'   p < .001). They may stand for blank or non-significant cells.
#' * `perfect`: a correlation of exactly 1 or -1 off the diagonal.
#' * `duplicate`: two variables with the same correlations with all others (tables
#'   with 6 or more variables).
#' * `missing`: more than half of the correlations are missing.
#'
#' @param R A correlation table, as for [check_corr_psd()]. Text keeps the trailing
#'   zeros that numbers lose, so it allows one more check.
#' @param decimals Number of decimals the table was printed with, one number or a
#'   matrix with one per cell. `NULL` (default) skips the check for values with more
#'   decimals.
#' @param reliability Optional reliabilities, one or one per variable, or
#'   `"diagonal"` if they are on the diagonal of `R`.
#' @return A data frame of class `corr_input_check` with one row per problem and
#'   the columns `check`, `severity`, `cells` (row and column numbers, with the names if there are any)
#'   and `message`. It has no rows if nothing was found.
#' @examples
#' R <- matrix(c(1, .35, .42, .35, 1, 28, .42, 28, 1), 3)
#' check_corr_input(R, decimals = 2)
#'
#' # As text, .5 differs from .50
#' R <- matrix(c("1", ".35", ".42", ".5",
#'               ".35", "1", ".20", ".31",
#'               ".42", ".20", "1", ".17",
#'               ".5", ".31", ".17", "1"), 4)
#' check_corr_input(R)
#' @seealso [check_corr_psd()]
#' @export
check_corr_input <- function(R, decimals = NULL, reliability = NULL) {
  tab <- .read_table(R)
  R <- tab$R
  if (!is.matrix(R) || nrow(R) != ncol(R) || nrow(R) < 2L) {
    stop("`R` must be a square matrix with at least 2 variables.", call. = FALSE)
  }
  if (!is.null(decimals)) {
    .validate_precision(decimals, NULL, "nearest", nrow(R))
  }
  if (!is.numeric(R) || any(is.infinite(R))) {
    stop("`R` must be numeric, or numbers as text, without infinite values.",
      call. = FALSE)
  }
  if (identical(reliability, "diagonal")) {
    from <- .split_diagonal(R)
    R <- from$R
    reliability <- from$reliability
  }
  out <- .input_problems(R, decimals, reliability, tab$text)
  rownames(out) <- NULL
  class(out) <- c("corr_input_check", "data.frame")
  out
}

#' @export
print.corr_input_check <- function(x, ...) {
  cat("<corr_input_check>\n")
  if (!all(c("check", "severity", "cells", "message") %in% names(x))) {
    print(as.data.frame(x), ...)
  } else if (!nrow(x)) {
    cat("  No signs of typing or reading errors.\n")
  } else {
    for (i in seq_len(nrow(x))) {
      cat(sprintf("  %s: %s\n", x$severity[i], x$check[i]))
      cat(strwrap(x$message[i], width = 76, prefix = "    "), sep = "\n")
      if (nzchar(x$cells[i])) {
        cat(sprintf("    at: %s\n", x$cells[i]))
      }
    }
  }
  invisible(x)
}
