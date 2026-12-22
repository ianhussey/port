# -----------------------------------------------------------------------------
# Input validation and symmetrization.
# -----------------------------------------------------------------------------

# Validate a reported correlation matrix and return a cleaned, symmetric copy.
#
# Rules (see ?check_corr_psd):
#   * must be a numeric, square matrix with p >= 2;
#   * no NA / non-finite entries;
#   * unit diagonal (within a tight tolerance);
#   * non-symmetric input is symmetrized (with a warning) if the asymmetry is
#     small, and errors if the asymmetry is large.
#
# Returns the symmetric numeric matrix.
.validate_corr <- function(
  R,
  sym_warn = 1e-8,
  sym_error = 1e-4,
  diag_tol = 1e-8
) {
  if (is.data.frame(R)) {
    R <- as.matrix(R)
  }
  if (!is.matrix(R) || !is.numeric(R)) {
    stop(
      "`R` must be a numeric matrix (or a data frame coercible to one).",
      call. = FALSE
    )
  }
  if (nrow(R) != ncol(R)) {
    stop(
      sprintf("`R` must be square; got %d x %d.", nrow(R), ncol(R)),
      call. = FALSE
    )
  }
  p <- nrow(R)
  if (p < 2L) {
    stop("`R` must have at least 2 variables (p >= 2).", call. = FALSE)
  }
  if (anyNA(R) || any(!is.finite(R))) {
    stop(
      "`R` contains NA or non-finite entries; please supply a complete, ",
      "finite matrix.",
      call. = FALSE
    )
  }

  # Diagonal must be (numerically) 1.
  d <- diag(R)
  if (any(abs(d - 1) > diag_tol)) {
    bad <- which(abs(d - 1) > diag_tol)
    stop(
      sprintf(
        "Diagonal entries must equal 1; entry/entries %s = %s.%s",
        paste(.var_label(bad, .table_vars(R)), collapse = ", "),
        paste(format(d[bad]), collapse = ", "),
        .diagonal_hint(d)
      ),
      call. = FALSE
    )
  }

  # Symmetry.
  asym <- max(abs(R - t(R)))
  if (asym > sym_error) {
    stop(
      sprintf(
        "`R` is not symmetric (max |R - t(R)| = %.3g > %.3g). %s",
        asym,
        sym_error,
        .triangles_message(R)
      ),
      call. = FALSE
    )
  }
  if (asym > sym_warn) {
    warning(
      sprintf(
        paste0(
          "`R` is not exactly symmetric (max |R - t(R)| = %.3g); ",
          "symmetrizing as (R + t(R)) / 2."
        ),
        asym
      ),
      call. = FALSE
    )
  }
  .stop_misread_values(R)
  R <- (R + t(R)) / 2
  diag(R) <- 1 # pin diagonal to exactly 1 after averaging
  dimnames(R) <- NULL
  R
}

# What to do with a diagonal that may hold reliabilities.
.diagonal_hint <- function(d) {
  if (mean(!is.na(d) & d > 0 & d < 1) < 0.5) {
    return("")
  }
  paste0(
    " If it holds reliabilities, set it to 1 for this test, and use ",
    "`check_disattenuated_psd(R, reliability = \"diagonal\")` to test the ",
    "corrected correlations."
  )
}

# The decimals a table was printed with have no default: numbers drop trailing
# zeros, so only the article can tell, and too many decimals can flag a valid
# table.
.require_decimals <- function(decimals, delta = NULL) {
  if (is.null(decimals) && is.null(delta)) {
    stop(
      "Set `decimals`: how many decimal places were the correlations printed ",
      "with? For example, .50 has two, so `decimals = 2`. R drops trailing ",
      "zeros, so check the article itself.",
      call. = FALSE
    )
  }
  invisible()
}

# Numbers in R hold 15 to 17 digits, so no table can have been read with more
# than 15 decimals. A larger number comes from counting the digits of a value as
# it is stored, 0.28999999999999998 for .29.
.stop_false_decimals <- function(x, arg) {
  if (is.numeric(x) && any(is.finite(x) & x > 15)) {
    stop(
      sprintf("`%s` is %s, which no article prints. ", arg,
        format(max(x[is.finite(x)]))),
      "Excel stores .29 as 0.28999999999999998, so counting the digits of stored ",
      "values gives far too many. Use the number of decimals printed in the ",
      "article.",
      if (arg == "decimals") {
        " For exact values, use `delta = 0` in the functions that have it."
      } else {
        " For exact values, use `Inf`."
      },
      call. = FALSE
    )
  }
  invisible()
}

# Precision arguments of check_disattenuated_psd(). Reliabilities known exactly
# have `reliability_decimals = Inf`; without reliabilities it is not needed.
.validate_reliability_precision <- function(decimals, reliability,
                                            reliability_decimals, p) {
  .require_decimals(decimals)
  if (is.null(reliability)) {
    return(invisible())
  }
  if (is.null(reliability_decimals)) {
    stop(
      "Set `reliability_decimals`: how many decimal places were the ",
      "reliabilities printed with? For example, .80 has two, so ",
      "`reliability_decimals = 2`. Use `Inf` for exact values.",
      call. = FALSE
    )
  }
  .stop_false_decimals(reliability_decimals, "reliability_decimals")
  ok <- is.numeric(reliability_decimals) &&
    length(reliability_decimals) %in% c(1L, p) &&
    !anyNA(reliability_decimals) &&
    all(reliability_decimals >= 0) &&
    all(reliability_decimals == round(reliability_decimals))
  if (!ok) {
    stop(
      sprintf(
        paste0(
          "`reliability_decimals` must be a single non-negative integer or ",
          "`Inf`, or one per variable (%d)."
        ),
        p
      ),
      call. = FALSE
    )
  }
  invisible()
}

# Half the rounding step of each cell: one number, or a matrix if `decimals` or
# `delta` is one.
.half_step <- function(decimals, delta, rounding, p) {
  .validate_precision(decimals, delta, rounding, p)
  if (is.null(delta)) 0.5 * 10^(-decimals) else delta
}

# Validate the precision arguments shared by check_corr_psd() and
# check_witness(): `decimals` or `delta` (scalar or p x p matrix) and the
# rounding rule. Errors on invalid input; returns nothing.
.validate_precision <- function(decimals, delta, rounding, p) {
  .require_decimals(decimals, delta)
  dec_ok <- function(x) {
    is.numeric(x) &&
      !anyNA(x) &&
      all(is.finite(x)) &&
      all(x >= 0) &&
      all(x == round(x))
  }
  if (is.null(delta)) {
    .stop_false_decimals(decimals, "decimals")
    if (is.matrix(decimals)) {
      if (
        !all(dim(decimals) == p) ||
          !dec_ok(decimals) ||
          max(abs(decimals - t(decimals))) > 0
      ) {
        stop(
          "A `decimals` matrix must be p x p, symmetric, with non-negative ",
          "integer entries.",
          call. = FALSE
        )
      }
    } else if (!(length(decimals) == 1L && dec_ok(decimals))) {
      stop(
        "`decimals` must be a single non-negative integer (or a p x p matrix).",
        call. = FALSE
      )
    }
  } else {
    if (!identical(rounding, "nearest")) {
      stop(
        "Supply `decimals` (not `delta`) when `rounding` is not \"nearest\": ",
        "asymmetric boxes are derived from the decimal width.",
        call. = FALSE
      )
    }
    if (is.matrix(delta)) {
      if (
        !all(dim(delta) == p) ||
          anyNA(delta) ||
          any(!is.finite(delta)) ||
          any(delta < 0) ||
          max(abs(delta - t(delta))) > 0
      ) {
        stop(
          "A `delta` matrix must be p x p, symmetric, non-negative and finite.",
          call. = FALSE
        )
      }
    } else if (
      !(is.numeric(delta) &&
        length(delta) == 1L &&
        is.finite(delta) &&
        delta >= 0)
    ) {
      stop(
        "`delta` must be a single non-negative finite number (or a p x p matrix).",
        call. = FALSE
      )
    }
    # `delta` is in units of r; 2 is a likely slip for `decimals = 2`.
    if (any(delta >= 0.5)) {
      warning(
        "`delta` is half the rounding step in correlation units, so 0.005 for two ",
        "decimals. With 0.5 or more almost any table is consistent. Did you mean ",
        "`decimals`?",
        call. = FALSE
      )
    }
  }
  invisible()
}

# Prefix warnings raised for one table of a batch with that table's id.
.warn_with_id <- function(expr, id) {
  withCallingHandlers(expr, warning = function(w) {
    warning(sprintf("Table %s: %s", id, conditionMessage(w)), call. = FALSE)
    invokeRestart("muffleWarning")
  })
}
