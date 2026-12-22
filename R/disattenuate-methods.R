# -----------------------------------------------------------------------------
# Print method for corr_disattenuation_check: the plain-language forensic conclusion.
# -----------------------------------------------------------------------------

.fmt_cell <- function(cells, D, vars = NULL) {
  if (is.null(cells) || nrow(cells) == 0L) {
    return(character(0))
  }
  sprintf("%s disattenuates to %.2f", .cell_label(cells, vars), D[cells])
}

#' @export
print.corr_disattenuation_check <- function(x, digits = 3, ...) {
  cat("<corr_disattenuation_check>  mode:", x$mode, "\n")
  thr <- x$thresholds
  cut <- x$max_plausible_r
  cat(sprintf(
    "  Observed matrix: %s given rounding%s.\n",
    x$observed_verdict,
    if (identical(x$rounding %||% "nearest", "nearest")) {
      ""
    } else {
      sprintf(" (rule: %s)", x$rounding)
    }
  ))

  bind_txt <- function(which_bind) {
    if (identical(which_bind, "PSD")) {
      "loses positive semidefiniteness"
    } else {
      "produces a corrected correlation above 1"
    }
  }
  # Box-sound boundary when available; the point closed form as reference.
  rho_box <- thr$rho_inconsistent_box
  rho_hdl <- if (is.finite(rho_box %||% NA_real_) && (rho_box %||% 0) > 0) {
    rho_box
  } else {
    thr$rho_inconsistent
  }
  box_txt <- if (identical(rho_hdl, rho_box)) {
    sprintf(
      " (rounding-aware; boundary at exact reported values: %.*f)",
      digits,
      thr$rho_inconsistent
    )
  } else {
    ""
  }

  # ---- critical mode (reliabilities not reported) -------------------------
  if (identical(x$mode, "critical")) {
    cat(sprintf(
      paste0(
        "  Critical reliability: the disattenuated matrix is valid ",
        "only for reliability >= %.*f%s (it %s below that).\n"
      ),
      digits,
      rho_hdl,
      box_txt,
      bind_txt(thr$inconsistent_binds)
    ))
    if (cut < 1) {
      cat(sprintf(
        paste0(
          "  It is also *plausible* (all corrected |r| <= %.2f) ",
          "only for reliability >= %.*f.\n"
        ),
        cut,
        digits,
        thr$rho_plausible
      ))
    }
    fl <- x$plausible_floor
    if (!is.null(fl)) {
      if (fl < rho_hdl) {
        cat(sprintf(
          paste0(
            "  Taking %.*f as the lowest reliability these measures ",
            "plausibly attain, the whole range [%.*f, %.*f) yields an INCONSISTENT ",
            "construct matrix: unless every measure was unusually reliable ",
            "(>= %.*f), the disattenuation cannot be valid.\n"
          ),
          digits,
          fl,
          digits,
          fl,
          digits,
          rho_hdl,
          digits,
          rho_hdl
        ))
      } else {
        cat(sprintf(
          paste0(
            "  Even the lowest reliability these measures plausibly ",
            "attain (%.*f) clears the %.*f threshold, so no reachable reliability ",
            "makes the disattenuated matrix inconsistent.\n"
          ),
          digits,
          fl,
          digits,
          rho_hdl
        ))
      }
    }
    cat(sprintf(
      "  (lambda_min(observed) = %.*f; max|r| = %.*f.)\n",
      digits,
      thr$lambda_min,
      digits,
      thr$max_r
    ))
    return(invisible(x))
  }

  # ---- reported reliabilities ---------------------------------------------
  rel_txt <- if (x$mode == "common") {
    sprintf("reliability = %.2f", x$reliability)
  } else {
    sprintf("per-variable reliabilities (min %.2f)", min(x$reliability))
  }
  cat(sprintf("  Disattenuated (%s): %s.\n", rel_txt, toupper(x$verdict)))
  if (length(x$uncorrected)) {
    cat(sprintf(
      "    Not corrected, because the diagonal has no reliability for them: variable(s) %s.\n",
      .fmt_cells(.var_label(x$uncorrected, x$vars))
    ))
  }
  cat(sprintf(
    "    Largest corrected correlation (at reported values): %.2f.\n",
    x$max_disattenuated
  ))

  fwd <- x$forward
  D <- x$disattenuated
  if (x$verdict %in% c("inconsistent", "within sampling error")) {
    if (fwd$range_inconsistent) {
      cells <- .fmt_cell(fwd$inconsistent_cells, D, x$vars)
      cat(
        "    A corrected correlation exceeds 1: ",
        paste(cells, collapse = "; "),
        " -- an inconsistent correlation.\n",
        sep = ""
      )
    }
    if (fwd$psd_inconsistent) {
      cat(
        "    The disattenuated matrix is not positive semidefinite ",
        "(no valid construct correlation matrix fits, even within rounding).\n",
        sep = ""
      )
    }
    if (!identical(x$observed_verdict, "inconsistent")) {
      cat(
        "    Scales that share items, such as a total and its subscales, also cause\n",
        "    this: their errors are shared, and the correction does not hold.\n",
        sep = ""
      )
    }
    smp <- x$sampling
    if (!is.null(smp)) {
      cat(sprintf(
        paste0(
          "    Sampling error %s: %s of valid samples of n = %s look at ",
          "least this bad.\n"
        ),
        if (smp$explains) "can explain this" else "does not explain this",
        if (smp$p_value < 0.001) "less than 0.1%" else sprintf("%.1f%%", 100 * smp$p_value),
        format(smp$n)
      ))
    } else if (identical(x$observed_verdict, "inconsistent")) {
      cat("    The observed matrix is already inconsistent before the correction.\n")
    } else {
      cat(
        "    Sampling error alone can cause this when constructs correlate highly ",
        "and n is small; give `n` to check.\n",
        sep = ""
      )
    }
  } else if (identical(x$verdict, "consistent but implausible")) {
    cells <- .fmt_cell(fwd$implausible_cells, D, x$vars)
    cat(sprintf(
      "    Valid, but a corrected correlation exceeds the plausibility cutoff %.2f: %s.\n",
      cut,
      paste(cells, collapse = "; ")
    ))
  }

  # thresholds + headroom (common-reliability model)
  cat(sprintf(
    paste0("    Valid only if reliability >= %.*f%s (it %s below that)"),
    digits,
    rho_hdl,
    box_txt,
    bind_txt(thr$inconsistent_binds)
  ))
  if (cut < 1) {
    cat(sprintf(
      "; valid AND plausible only if >= %.*f",
      digits,
      thr$rho_plausible
    ))
  }
  cat(".\n")
  if (x$mode == "common" && is.finite(x$headroom)) {
    if (x$headroom < 0) {
      cat(sprintf(
        "    The reported %.2f falls %.2f short of the inconsistency boundary.\n",
        x$reliability,
        -x$headroom
      ))
    } else {
      cat(sprintf(
        "    The reported %.2f clears the inconsistency boundary by %.2f.\n",
        x$reliability,
        x$headroom
      ))
    }
  }
  if (x$mode == "per_variable") {
    cat(
      "    (Thresholds shown are for the common-reliability model; ",
      "per-variable critical reliabilities are a separate step.)\n",
      sep = ""
    )
  }
  cat(sprintf(
    "    (lambda_min(observed) = %.*f; max|r| = %.*f.)\n",
    digits,
    thr$lambda_min,
    digits,
    thr$max_r
  ))
  invisible(x)
}
