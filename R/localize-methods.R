# -----------------------------------------------------------------------------
# S3 methods and accessors for corr_psd_fault.
# -----------------------------------------------------------------------------

.cells_str <- function(cells, vars = NULL) {
  if (is.null(cells) || nrow(cells) == 0L) {
    return("none")
  }
  paste(.cell_label(cells, vars), collapse = ", ")
}

#' @export
print.corr_psd_fault <- function(x, digits = 3, ...) {
  cat("<corr_psd_fault>\n")
  v <- x$verdict
  d <- x$delta

  if (identical(v, "none")) {
    cat("  localization: NONE -", x$notes[1], "\n")
    for (n in x$notes[-1]) {
      cat("  ", n, "\n", sep = "")
    }
    return(invisible(x))
  }

  nearest <- identical(x$rounding %||% "nearest", "nearest")
  cat(sprintf(
    "  Inconsistent given rounding (%sdelta %s %g).\n",
    if (nearest) "" else sprintf("rule: %s, ", x$rounding),
    if (isTRUE(x$mixed)) "up to" else "=",
    d
  ))

  sole <- Filter(function(c) isTRUE(c$sole), x$evidence$sole_culprit_cells)
  find_rec <- function(i, j) {
    for (c in sole) {
      if (c$i == i && c$j == j) return(c)
    }
    NULL
  }
  hl <- switch(
    v,
    cell = "If only one value is wrong, it is this cell",
    cell_tentative = "If only one value is wrong, it is probably this cell",
    triad = "If only one value is wrong, it is one of these three cells (a triangle)",
    cell_ambiguous = "If only one value is wrong, it is one of these cells",
    variable = "If only one variable is wrong, it is this one",
    joint = "No single cell explains it; these cells together could",
    diffuse = "Diffuse: no small explanation",
    v
  )
  cat("  Verdict:", toupper(v), "-", hl, "\n")

  # Verdict-specific detail.
  if (v %in% c("cell", "cell_tentative")) {
    rc <- x$implicated$cells[1, ]
    rec <- find_rec(rc[1], rc[2])
    if (!is.null(rec)) {
      cat(sprintf(
        paste0(
          "    cell %s: reported %.*g, but given the other cells ",
          "(within rounding) it must lie in [%.*g, %.*g];\n"
        ),
        .cell_label(cbind(rec$i, rec$j), x$vars),
        digits,
        rec$reported,
        digits,
        rec$lo,
        digits,
        rec$hi
      ))
      cat(sprintf(
        "    required edit %+.*g, %s the %g rounding tolerance.\n",
        digits,
        rec$required_edit,
        if (abs(rec$required_edit) > d) "far exceeding" else "within",
        d
      ))
    }
  } else if (v %in% c("triad", "cell_ambiguous", "joint")) {
    cat("    cells:", .cells_str(x$implicated$cells, x$vars), "\n")
  } else if (identical(v, "variable")) {
    cat(sprintf(
      "    variable %s (its removal restores consistency given rounding).\n",
      .var_label(x$implicated$variable, x$vars)
    ))
    if (!is.null(x$implicated$cells)) {
      cat(
        "    most likely cell(s) within its column:",
        .cells_str(x$implicated$cells, x$vars),
        "\n"
      )
    }
  } else if (identical(v, "diffuse")) {
    nt <- length(x$evidence$inconsistent_triples)
    cat(sprintf(
      "    %d inconsistent triple(s); leave-one-out restoring vars: {%s}.\n",
      nt,
      paste(.var_label(x$evidence$lofo_restoring$restoring, x$vars), collapse = ", ")
    ))
  }

  if (!v %in% c("none", "diffuse")) {
    cat(
      "  With more errors than that, the cells or variable named here can be\n",
      "  correct and the wrong ones elsewhere. Compare the whole table with its source.\n",
      sep = ""
    )
  }

  # Structural cause (benign explanations first).
  if (!is.null(x$structural)) {
    cat("  Structural:", .structural_note(x$structural), "\n")
  }

  # Severity (always).
  s <- x$severity
  cat(sprintf(
    "  Severity: largest single edit needed %.*g",
    digits,
    s$severity_max
  ))
  if (is.finite(s$severity_max)) {
    cat(sprintf(
      " (%s; delta %s %g)",
      if (s$severity_max > 10 * d) {
        "egregious, rounding cannot excuse it"
      } else if (s$severity_max <= 2 * d) {
        "borderline / precision-limited"
      } else {
        "beyond rounding"
      },
      if (isTRUE(x$mixed)) "up to" else "=",
      d
    ))
  }
  cat(sprintf(
    ";\n            total mass (Frobenius) %.*g; best achievable lambda_min %.*g.\n",
    digits,
    s$severity_frob,
    digits,
    s$best_lambda_min
  ))

  # Excusable-imprecision headline: verdict + severity in precision units.
  w <- s$excusable_delta
  if (is.finite(w) && w > d) {
    d_ok <- .excusable_decimals(w)
    cat(sprintf(
      "  Excusable only by mis-reporting beyond +-%.*g per entry",
      digits,
      w
    ))
    if (is.finite(d_ok) && d_ok >= 1) {
      cat(sprintf(
        " -- i.e. only if the values were really rounded to %d decimal place%s or fewer.\n",
        d_ok,
        if (d_ok == 1) "" else "s"
      ))
    } else if (is.finite(d_ok) && d_ok < 1) {
      cat(" -- no conventional rounding precision could excuse it.\n")
    } else {
      cat(".\n")
    }
  } else if (is.finite(w) && isTRUE(x$mixed) && nearest) {
    cat(sprintf(
      paste0(
        "  Consistent if every entry may be off by +-%.*g, also those printed to ",
        "more\n  decimals: check their number of decimals.\n"
      ),
      digits,
      w
    ))
  } else if (is.finite(w) && !nearest) {
    cat(
      "  Not inconsistent if the values were rounded to the nearest instead:\n",
      "  check which rounding rule the authors used.\n",
      sep = ""
    )
  }

  # Benign-generator caution (before any inference of a reporting error).
  cat(
    "  Caution: rule out legitimate generators of non-PSD reported matrices\n",
    "  first -- pairwise deletion (per-cell n), combined samples, meta-analytic\n",
    "  assembly, polychoric or partial correlations, corrections for unreliability\n",
    "  or range restriction, and zeros entered for non-significant values.\n",
    sep = ""
  )
  if (
    !is.null(x$structural) &&
      identical(x$structural$severity_class, "substantive")
  ) {
    cat(sprintf(
      "  (The required correction here is ~%sx the rounding step, which those\n  rarely produce.)\n",
      signif(x$structural$severity_ratio, 2)
    ))
  }

  # Notes (verdict corroboration + R^2 attribution).
  drop <- if (!is.null(x$structural)) {
    .structural_note(x$structural)
  } else {
    character(0)
  }
  extra <- setdiff(x$notes, drop)
  for (n in extra) {
    cat("  -", n, "\n")
  }
  if (!isTRUE(x$verify)) {
    cat("  (verify = FALSE: inconsistency sub-claims are search-based.)\n")
  }
  invisible(x)
}

#' Accessor for the raw fault-localization evidence
#'
#' @param x A `corr_psd_fault` object.
#' @return The `evidence` list: `sole_culprit_cells` (component A),
#'   `inconsistent_triples` (B), `lofo_restoring` (C), `sparse_support` (D), and
#'   `rsquared` (per-variable R^2 localizer).
#' @examples
#' R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
#' fault_evidence(localize_psd_fault(R, decimals = 2))
#' @export
fault_evidence <- function(x) {
  UseMethod("fault_evidence")
}

#' @export
fault_evidence.corr_psd_fault <- function(x) {
  x$evidence
}

#' @export
fault_evidence.default <- function(x) {
  stop("`fault_evidence()` expects a <corr_psd_fault> object.", call. = FALSE)
}
