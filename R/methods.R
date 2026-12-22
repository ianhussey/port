# -----------------------------------------------------------------------------
# S3 methods and accessors for corr_psd_check.
# -----------------------------------------------------------------------------

#' @export
print.corr_psd_check <- function(x, digits = 3, ...) {
  head <- switch(
    x$verdict,
    inconsistent = "INCONSISTENT  (no PSD matrix fits the rounding box)",
    consistent = if (isTRUE(x$certified)) {
      "CONSISTENT    (certified: in-box PSD matrix exhibited)"
    } else if (isTRUE(x$boundary)) {
      "CONSISTENT (boundary)  (only singular or near-singular fits)"
    } else {
      "CONSISTENT    (presumed: not shown inconsistent)"
    },
    undecided = "UNDECIDED     (ambiguous at this precision)",
    x$verdict
  )
  cat("<corr_psd_check>\n")
  cat(sprintf("  verdict : %s\n", head))
  cat(sprintf("  tier    : %s\n", x$tier))
  mixed <- isTRUE(attr(x, "table_box")$mixed)
  cat(sprintf(
    "  p       : %d      delta : %s%g", x$p, if (mixed) "up to " else "", x$delta
  ))
  if (!identical(x$rounding %||% "nearest", "nearest")) {
    cat(sprintf("      rounding : %s", x$rounding))
  }
  cat("\n")
  if (!is.null(x$r_min)) {
    cat(sprintf(
      "  corr    : min %.*g  max %.*g  mean %.*g  sd %.*g  (off-diagonal)\n",
      digits,
      x$r_min,
      digits,
      x$r_max,
      digits,
      x$r_mean,
      digits,
      x$r_sd
    ))
  }

  if (identical(x$verdict, "inconsistent")) {
    if (identical(x$tier, "precheck")) {
      cat("  reason  : ", paste(x$note, collapse = " "), "\n", sep = "")
    } else {
      v <- x$witness
      if (is.null(v) && !is.null(x$witness_matrix)) {
        cat(sprintf(
          "  margin  : B_upper = %.*g < 0  (matrix witness Z = WW', rank %d)\n",
          digits,
          x$b_upper,
          ncol(x$witness_matrix)
        ))
        cat(
          "  certificate: <R, Z> + box slack < 0 for PSD Z; see certificate()\n"
        )
        if (length(x$note)) {
          cat("  note    : ", paste(x$note, collapse = " "), "\n", sep = "")
        }
      } else {
      cat(sprintf(
        "  margin  : B = %.*g  (B_upper = %.*g < 0)\n",
        digits,
        x$margin,
        digits,
        x$b_upper
      ))
      cat("  witness : v =", .fmt_vec(v, digits, attr(x, "vars")), "\n")
      cat(sprintf(
        "  certificate: v'Rv + delta*(||v||_1^2 - ||v||_2^2) = %.*g < 0\n",
        digits,
        x$margin
      ))
      if (length(x$note)) {
        cat("  note    : ", paste(x$note, collapse = " "), "\n", sep = "")
      }
      }
    }
    cat(
      "  caution : pairwise deletion, combined samples, meta-analytic assembly,\n",
      "            polychoric or partial correlations, corrections for\n",
      "            unreliability or range restriction, and zeros entered for\n",
      "            non-significant values can also produce this; see README.\n",
      sep = ""
    )
  } else {
    br <- x$bracket %||% c(NA_real_, NA_real_)
    if (any(!is.na(br))) {
      cat(sprintf(
        "  bracket : t* in [%.*g, %.*g]  (smallest attainable min eigenvalue)\n",
        digits,
        br[1],
        digits,
        br[2]
      ))
    }
    if (!is.null(x$t_hat) && !is.na(x$t_hat)) {
      cat(sprintf("  t_hat   : %.*g  (SDP estimate, not a certificate)\n", digits, x$t_hat))
    }
    if (!is.na(x$b_upper)) {
      cat(sprintf(
        "  margin  : B_upper = %.*g  (>= 0: no inconsistency certificate)\n",
        digits,
        x$b_upper
      ))
    }
    if (!is.null(x$certified_matrix)) {
      cat(
        "  evidence: ",
        paste(x$note %||% "an in-box PSD matrix was verified", collapse = " "),
        "\n",
        sep = ""
      )
    } else if (!is.null(x$note)) {
      cat("  note    : ", paste(x$note, collapse = " "), "\n", sep = "")
    }
  }
  invisible(x)
}

# Compact vector formatter for printing certificates.
.fmt_vec <- function(v, digits = 4, vars = NULL) {
  paste0(
    "(",
    paste(vars %||% character(length(v)), formatC(v, digits = digits, format = "g"),
      sep = if (is.null(vars)) "" else " ", collapse = ", "),
    ")"
  )
}

#' Extract the inconsistency certificate from a `corr_psd_check`
#'
#' @param x A `corr_psd_check` object.
#' @return A list with `witness` (the certificate vector `v`, or `NULL` when the
#'   verdict is not `inconsistent` via a vector witness), `witness_matrix` (the
#'   factor `W` of a matrix witness `Z = WW'` found by the `pocs` or SDP tier, or `NULL`),
#'   `margin` (the value `B = v'Rv + delta*(||v||_1^2 - ||v||_2^2)`), `b_upper`
#'   (the rigorous upper bound `B_upper`), `bracket` (rigorous lower and upper
#'   bounds on the attainable minimum eigenvalue `t*` when the SDP tier
#'   computed them), `t_hat` (the solver's estimate of `t*`, not a
#'   certificate), `boundary`, `verdict` and `tier`.
#' @examples
#' R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
#' certificate(check_corr_psd(R, decimals = 2))
#' @export
certificate <- function(x) {
  UseMethod("certificate")
}

#' @export
certificate.corr_psd_check <- function(x) {
  vars <- attr(x, "vars")
  if (!is.null(vars)) {
    if (!is.null(x$witness)) names(x$witness) <- vars
    if (!is.null(x$witness_matrix)) rownames(x$witness_matrix) <- vars
  }
  list(
    witness = x$witness,
    witness_matrix = x$witness_matrix,
    margin = x$margin,
    b_upper = x$b_upper,
    bracket = x$bracket %||% c(NA_real_, NA_real_),
    t_hat = x$t_hat %||% NA_real_,
    boundary = isTRUE(x$boundary),
    verdict = x$verdict,
    tier = x$tier
  )
}

#' @export
certificate.default <- function(x) {
  stop("`certificate()` expects a <corr_psd_check> object.", call. = FALSE)
}
