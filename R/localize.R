# -----------------------------------------------------------------------------
# Fault-localization integration: deterministic ruleset -> verdict.
# -----------------------------------------------------------------------------

.cell_key <- function(i, j) paste(min(i, j), max(i, j), sep = "-")

.new_psd_fault <- function(
  verdict,
  implicated,
  convergence,
  evidence,
  severity,
  delta,
  p,
  verify,
  notes = character(0),
  base_check = NULL,
  structural = NULL,
  plausibility = NULL,
  rounding = "nearest"
) {
  structure(
    list(
      verdict = verdict,
      implicated = implicated, # list(cells = matrix|NULL, variable = int|NULL)
      convergence = convergence, # "all" / "partial" / NA
      evidence = evidence, # A-D + R^2 raw outputs
      severity = severity, # severity_max/frob/best_lambda_min/witness_margin
      structural = structural, # benign-vs-substantive cause diagnosis
      plausibility = plausibility, # per-variable R^2 gradient (consistent matrices)
      delta = delta, # half the rounding step
      rounding = rounding,
      p = p,
      verify = verify,
      notes = notes,
      base_check = base_check
    ),
    class = "corr_psd_fault"
  )
}

#' Localize the fault in an inconsistent-given-rounding correlation matrix
#'
#' When [check_corr_psd()] reports `inconsistent`, this runs a box-aware
#' fault-localization layer to support semi-automated inference about WHERE the
#' non-PSDness comes from and HOW SEVERE it is. Non-PSD is a global property, so
#' a unique culprit is generally under-identified; the tool reports an honest
#' localization class and never manufactures a unique culprit when the evidence
#' only supports a set.
#'
#' All feasibility computations respect the rounding BOX, never point values:
#' `X_ii = 1`; for cells not being interrogated, `X_ij` in
#' `[R_ij - delta, R_ij + delta]` intersected with `[-1, 1]`; `X` symmetric. For
#' truncated or always rounded down or up values the range runs to one side instead, as
#' in [check_corr_psd()].
#'
#' @section Evidence (all box-aware):
#' \describe{
#'   \item{A. per-cell interval / sole culprit}{for each cell, the interval it
#'     could take given the others within rounding; a nonempty interval marks a
#'     sole-culprit candidate with a `required_edit` beyond rounding.}
#'   \item{B. inconsistent triples}{triples whose 3x3 box-max determinant is
#'     provably negative (sound interval bound; no solver).}
#'   \item{C. leave-one-out}{variables whose removal restores feasibility.}
#'   \item{D. sparse correction / severity}{smallest set of cells whose joint
#'     correction restores feasibility, plus severity measures.}
#'   \item{R^2 localizer}{per-variable squared multiple correlation (van Tilburg
#'     & van Tilburg 2023): variables the regression-residual witness direction
#'     rigorously flags as over-determined (`R^2 > 1`), conditional on the
#'     complementary submatrix being PD. A variable-level voter, not an arbiter.}
#' }
#'
#' @section Structural cause and plausibility:
#' Every inconsistent result also carries a `structural` diagnosis that separates a
#' benign near-boundary rank-deficiency (composite+subscores, a full set of
#' category dummies) from a substantive over-the-boundary violation, using the
#' severity relative to the rounding step and the pattern of the near-dependency
#' direction (van Tilburg & van Tilburg 2023; Lorenzo-Seva & Ferrando 2021). For
#' a `consistent` matrix the result reports a `plausibility` gradient: the
#' per-variable reported-point `R^2` and its closest approach to the 100% ceiling.
#'
#' @section Localization verdicts:
#' Every class assumes the smallest number of errors that explains the table. If
#' there are more, the cells named can be correct. In simulated tables of 10
#' variables, the verdict `cell` was always right after one flipped sign. It named a
#' correct cell in 13 of 98 tables after two flipped signs, and in 20 of 27 after two
#' columns were swapped in part of the table. Compare the whole table with its
#' source, not only the cells named.
#'
#' `cell` (a single cell, methods converge), `cell_tentative` (single cell,
#' partial corroboration), `triad` (three cells of one inconsistent triangle; any
#' one edit resolves it -- not separable), `cell_ambiguous` (two or more cells,
#' not one triangle, could each resolve it alone; all are listed, smallest
#' required edit first), `variable` (one variable's removal
#' restores feasibility), `joint` (>= 2 cells needed, no single cell suffices),
#' `diffuse` (no small explanation), or `none` (matrix was consistent given
#' rounding).
#'
#' @section Rigor:
#' Inconsistency-type sub-claims are sound: inconsistent-triple flags use the
#' interval bound; "freeing a cell alone cannot restore PSD" and "removal still
#' inconsistent" are, when `verify = TRUE`, confirmed by the base package's
#' witness + Rump machinery, not a solver status. Feasibility-type claims exhibit
#' a Rump-verified witnessing matrix. With `verify = FALSE`, affected claims are
#' labelled search-based.
#'
#' @param x A `corr_psd_check` object, or a correlation table as for
#'   [check_corr_psd()].
#' @param decimals,delta Rounding precision, one of which is required when `x` is
#'   a matrix: one number, or a matrix with one per cell (as in
#'   [check_corr_psd()]). A `corr_psd_check` object already has it, so giving it
#'   again is an error.
#' @param rounding The rule that produced the reported values, as in
#'   [check_corr_psd()]. Used when `x` is a matrix; a `corr_psd_check` object
#'   already has it.
#' @param verify If `TRUE` (default), certify inconsistency sub-claims with the
#'   witness + Rump machinery rather than trusting the search.
#' @param sparse_k Maximum cardinality for the sparse-support / joint search.
#'
#' @return An S3 `corr_psd_fault` object, in which `delta` is half the rounding
#'   step (the largest one if the cells differ, and `mixed` is then `TRUE`) and
#'   `vars` holds the variable names, if the table has any; see the print method and
#'   [fault_evidence()].
#' @examples
#' R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
#' localize_psd_fault(R, decimals = 2)
#' @seealso [check_corr_psd()], [inconsistent_triples()]
#' @export
localize_psd_fault <- function(
  x,
  decimals = NULL,
  delta = NULL,
  verify = TRUE,
  sparse_k = 3L,
  rounding = c("nearest", "truncate", "floor", "ceiling")
) {
  # Resolve input to a base check and the rounding box all evidence is based on.
  if (inherits(x, "corr_psd_check")) {
    if (!is.null(decimals) || !is.null(delta) || !missing(rounding)) {
      stop(
        "`x` is the result of a check, which has its own precision and rounding ",
        "rule. Leave out `decimals`, `delta` and `rounding`, or give the table ",
        "itself.",
        call. = FALSE
      )
    }
    chk <- x
  } else {
    rounding <- match.arg(rounding)
    chk <- check_corr_psd(x, decimals, delta, rounding = rounding)
  }
  R <- attr(chk, "R")
  if (is.null(R)) {
    stop(
      "This `corr_psd_check` does not carry its matrix; pass the matrix ",
      "to localize_psd_fault() instead.",
      call. = FALSE
    )
  }
  vars <- attr(chk, "vars")
  box <- if (isTRUE(attr(chk, "uniform_box") %||% TRUE)) {
    .table_box(R, delta = chk$delta)
  } else {
    attr(chk, "table_box")
  }
  delta <- box$delta
  p <- nrow(R)
  # Box-based evidence treats NA cells as free in [-1, 1]. The point-based
  # heuristics (R^2 directions, structural pattern, Frobenius severity) need a
  # complete matrix: they use R_pt, with NA cells filled by an alternating-
  # projection completion that keeps the reported cells fixed.
  R_pt <- if (anyNA(R)) .complete_na(R) else R

  # Rule 7: not inconsistent -> localization not applicable, but still report the
  # plausibility gradient (per-variable R^2 distance to the 100% ceiling, V4).
  if (!identical(chk$verdict, "inconsistent")) {
    plaus <- .plausibility_gradient(R_pt, box)
    note <- sprintf(
      "Matrix is '%s' given rounding; localization not applicable.",
      chk$verdict
    )
    if (isTRUE(plaus$near_ceiling)) {
      tail <- if (plaus$max_r2 >= 1) {
        "exceeds 100% at the exact reported values, but consistent within rounding."
      } else {
        "consistent, but close to the 100% ceiling."
      }
      note <- c(
        note,
        sprintf(
          "Plausibility: variable %s has reported-point R^2 = %.1f%% -- %s",
          .var_label(plaus$max_var, vars),
          100 * plaus$max_r2,
          tail
        )
      )
    }
    none <- .new_psd_fault(
      verdict = "none",
      implicated = list(cells = NULL, variable = NULL),
      convergence = NA_character_,
      evidence = list(
        sole_culprit_cells = NULL,
        inconsistent_triples = NULL,
        lofo_restoring = NULL,
        sparse_support = NULL,
        rsquared = plaus$rsquared
      ),
      severity = list(
        severity_max = NA_real_,
        severity_frob = NA_real_,
        best_lambda_min = NA_real_,
        witness_margin = chk$margin,
        excusable_delta = NA_real_
      ),
      delta = delta,
      p = p,
      verify = verify,
      plausibility = plaus,
      rounding = box$rounding,
      notes = note,
      base_check = chk
    )
    none$vars <- vars
    return(none)
  }

  # ---- Evidence A-D -------------------------------------------------------
  triples <- .scan_inconsistent_triples(box) # B
  lofo <- .lofo_restoring(R, box) # C
  cell_int <- .cell_intervals(R, box, verify = verify) # A

  sole_records <- Filter(function(c) isTRUE(c$sole), cell_int)
  if (length(sole_records) > 0L) {
    sole_cells <- do.call(rbind, lapply(sole_records, function(c) c(c$i, c$j)))
    sole_edits <- vapply(sole_records, function(c) c$required_edit, numeric(1))
  } else {
    sole_cells <- matrix(integer(0), ncol = 2)
    sole_edits <- numeric(0)
  }

  sparse <- .sparse_support(
    R,
    box,
    sole_cells,
    sole_edits, # D1
    verify = verify,
    sparse_k = sparse_k
  )
  sev_max <- .severity_max(box, verify = verify)
  sev <- list(
    # severity
    severity_max = sev_max,
    severity_frob = .severity_frob(R_pt, box),
    best_lambda_min = .best_lambda_min(box),
    witness_margin = chk$margin,
    # smallest uniform reporting half-width that could excuse the matrix:
    # inconsistent for every precision finer than this (see ?excusable_delta)
    excusable_delta = if (identical(box$rounding, "nearest") && !box$mixed) {
      delta + sev_max
    } else {
      .severity_max(.table_box(R, delta = 0), verify = verify)
    }
  )

  rsq <- .rsquared_evidence(R_pt, box) # R^2 (V1+V2)
  S_r2 <- which(.rsquared_blamed(rsq)) # cleanly-blamed vars
  structural <- .structural_diagnosis(R_pt, delta, sev$severity_max) # causes (V5)
  structural$vars <- vars

  # ---- Precompute set primitives -----------------------------------------
  S_sole_keys <- if (nrow(sole_cells) > 0L) {
    apply(sole_cells, 1L, function(rw) .cell_key(rw[1], rw[2]))
  } else {
    character(0)
  }
  S_sparse_keys <- if (!is.null(sparse)) {
    apply(sparse$cells, 1L, function(rw) .cell_key(rw[1], rw[2]))
  } else {
    character(0)
  }

  triple_keysets <- lapply(triples, function(t) {
    apply(t$cells, 1L, function(rw) .cell_key(rw[1], rw[2]))
  })
  triples_union <- unique(unlist(triple_keysets))
  common_triple_cells <- if (length(triple_keysets) > 0L) {
    Reduce(intersect, triple_keysets)
  } else {
    character(0)
  }

  evidence <- list(
    sole_culprit_cells = sole_records,
    inconsistent_triples = triples,
    lofo_restoring = lofo,
    sparse_support = sparse,
    rsquared = rsq
  )

  key_to_cell <- function(key) as.integer(strsplit(key, "-", fixed = TRUE)[[1]])

  # ---- Deterministic ruleset (first match) --------------------------------
  # The verdict CLASS is decided by A-D (below); the R^2 localizer and structural
  # diagnosis are voters/annotations layered on afterwards, never arbiters.
  decide <- function() {
    # Rule 1 / 2: single sole culprit.
    if (length(S_sole_keys) == 1L) {
      c_key <- S_sole_keys[1]
      in_sparse <- c_key %in% S_sparse_keys
      in_triple <- c_key %in% triples_union
      cell_rc <- matrix(key_to_cell(c_key), nrow = 1)
      if (in_sparse && in_triple) {
        return(.new_psd_fault(
          "cell",
          implicated = list(cells = cell_rc, variable = NULL),
          convergence = "all",
          evidence = evidence,
          severity = sev,
          delta = delta,
          p = p,
          verify = verify,
          notes = "The only cell that could explain the table alone, corroborated by the sparse correction and an inconsistent triple.",
          base_check = chk
        ))
      }
      agreed <- c(
        if (in_sparse) "sparse correction" else NULL,
        if (in_triple) "inconsistent triple" else NULL
      )
      disagreed <- c(
        if (!in_sparse) "sparse correction" else NULL,
        if (!in_triple) "inconsistent triple" else NULL
      )
      return(.new_psd_fault(
        "cell_tentative",
        implicated = list(cells = cell_rc, variable = NULL),
        convergence = "partial",
        evidence = evidence,
        severity = sev,
        delta = delta,
        p = p,
        verify = verify,
        notes = c(
          sprintf(
            "The only cell that could explain the table alone; corroborated by: %s.",
            if (length(agreed)) paste(agreed, collapse = ", ") else "none"
          ),
          sprintf(
            "Not corroborated by: %s.",
            if (length(disagreed)) paste(disagreed, collapse = ", ") else "none"
          )
        ),
        base_check = chk
      ))
    }

    # Rule 3: triad -- S_sole is exactly the 3 cells of a single inconsistent triple.
    if (length(S_sole_keys) == 3L) {
      match_triple <- any(vapply(
        triple_keysets,
        function(ks) {
          setequal(ks, S_sole_keys)
        },
        logical(1)
      ))
      if (match_triple) {
        cells_rc <- do.call(rbind, lapply(S_sole_keys, key_to_cell))
        return(.new_psd_fault(
          "triad",
          implicated = list(cells = cells_rc, variable = NULL),
          convergence = "all",
          evidence = evidence,
          severity = sev,
          delta = delta,
          p = p,
          verify = verify,
          notes = "Not separable: any one of the three edits would resolve the violation.",
          base_check = chk
        ))
      }
    }

    # Rule 3b: several cells, not one triangle, could each explain it alone.
    # (Freeing cell (i,j) restoring consistency implies that removing i or
    # removing j does too, so this never pre-empts rule 4.)
    if (length(S_sole_keys) >= 2L) {
      ord <- order(abs(sole_edits))
      return(.new_psd_fault(
        "cell_ambiguous",
        implicated = list(cells = sole_cells[ord, , drop = FALSE], variable = NULL),
        convergence = "partial",
        evidence = evidence,
        severity = sev,
        delta = delta,
        p = p,
        verify = verify,
        notes = sprintf(
          paste(
            "Not separable: correcting any one of %d cells would resolve the",
            "violation (listed by size of the edit needed, smallest first)."
          ),
          length(S_sole_keys)
        ),
        base_check = chk
      ))
    }

    # Rule 4: variable -- exactly one variable's removal restores feasibility.
    if (length(lofo$restoring) == 1L) {
      k <- lofo$restoring[1]
      # cells concentrated in k's column, if any
      in_col <- function(keys) {
        Filter(function(key) k %in% key_to_cell(key), keys)
      }
      col_cells <- unique(c(in_col(S_sole_keys), in_col(S_sparse_keys)))
      likely <- if (length(col_cells) > 0L) {
        do.call(rbind, lapply(col_cells, key_to_cell))
      } else {
        NULL
      }
      r2_agrees <- k %in% S_r2
      notes <- sprintf(
        "Removing variable %s restores consistency given rounding.",
        .var_label(k, vars)
      )
      if (r2_agrees) {
        notes <- c(
          notes,
          sprintf(
            "Corroborated by the R^2 localizer (variable %s is over-determined).",
            .var_label(k, vars)
          )
        )
      }
      return(.new_psd_fault(
        "variable",
        implicated = list(cells = likely, variable = k),
        convergence = if (r2_agrees) {
          "all"
        } else if (!is.null(likely)) {
          "partial"
        } else {
          NA_character_
        },
        evidence = evidence,
        severity = sev,
        delta = delta,
        p = p,
        verify = verify,
        notes = notes,
        base_check = chk
      ))
    }

    # Rule 5: joint -- no single cell suffices but a small set does.
    if (
      length(S_sole_keys) == 0L &&
        !is.null(sparse) &&
        sparse$cardinality <= sparse_k &&
        sparse$cardinality >= 2L
    ) {
      return(.new_psd_fault(
        "joint",
        implicated = list(cells = sparse$cells, variable = NULL),
        convergence = "partial",
        evidence = evidence,
        severity = sev,
        delta = delta,
        p = p,
        verify = verify,
        notes = "Requires simultaneous correction of >= 2 cells; no single cell suffices.",
        base_check = chk
      ))
    }

    # Rule 6: diffuse.
    .new_psd_fault(
      "diffuse",
      implicated = list(cells = NULL, variable = NULL),
      convergence = NA_character_,
      evidence = evidence,
      severity = sev,
      delta = delta,
      p = p,
      verify = verify,
      notes = "No small explanation found: ranked evidence only (see fault_evidence()).",
      base_check = chk
    )
  }

  res <- decide()
  res$rounding <- box$rounding
  res$mixed <- box$mixed

  # Layer the causes diagnosis (V5) and the R^2 attribution (V1+V2, V6) onto the
  # verdict as annotations. These never change the verdict CLASS.
  res$structural <- structural
  r2_note <- if (length(S_r2) > 0L) {
    sprintf(
      paste0(
        "R^2 localizer: variable(s) {%s} are over-determined by the ",
        "others (R^2 > 100%%) -- conditional on the other cells being correct."
      ),
      paste(.var_label(S_r2, vars), collapse = ", ")
    )
  } else {
    NULL
  }
  res$vars <- vars
  res$notes <- c(res$notes, .structural_note(structural), r2_note)
  res
}
