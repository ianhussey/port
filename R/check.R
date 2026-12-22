# -----------------------------------------------------------------------------
# Main entry point: check_corr_psd().
# -----------------------------------------------------------------------------

# S3 constructor for the result object.
.new_corr_psd_check <- function(
  verdict,
  tier,
  delta,
  p,
  witness = NULL,
  margin = NA_real_,
  b_upper = NA_real_,
  certified_matrix = NULL,
  detail = NULL,
  note = NULL,
  certified = NA,
  rounding = "nearest",
  boundary = FALSE,
  bracket = c(NA_real_, NA_real_),
  t_hat = NA_real_,
  witness_matrix = NULL
) {
  structure(
    list(
      verdict = verdict, # "inconsistent" / "consistent" / "undecided"
      tier = tier, # "precheck" / "witness" / "pocs" / "sdp"
      certified = certified, # TRUE: verdict carries a certificate
      witness = witness, # certificate vector v (or NULL)
      margin = margin, # B = v'Rv + delta*(||v||_1^2 - ||v||_2^2)
      b_upper = b_upper, # margin + rigorous FP slack
      delta = delta, # (max) half-width of the box
      p = p,
      rounding = rounding, # rounding rule the box was built for
      certified_matrix = certified_matrix, # in-box PSD witness matrix (or NULL)
      detail = detail, # tier-specific detail (e.g. precheck entry)
      note = note,
      boundary = boundary, # TRUE: consistent only via a (near-)singular matrix
      bracket = bracket, # rigorous [lower, upper] bounds on t* (when computed)
      t_hat = t_hat, # SDP estimate of t* (NA unless the SDP tier ran)
      witness_matrix = witness_matrix # matrix certificate W (Z = W W'), or NULL
    ),
    class = "corr_psd_check"
  )
}

# Summary of the reported off-diagonal correlations: min / max / mean / SD over
# the unique upper-triangle entries, with NA (freed) cells excluded. The SD is
# the sample SD and is NA when fewer than two correlations are present.
.offdiag_stats <- function(R) {
  v <- R[upper.tri(R)]
  v <- v[!is.na(v)]
  n <- length(v)
  list(
    r_min = if (n >= 1L) min(v) else NA_real_,
    r_max = if (n >= 1L) max(v) else NA_real_,
    r_mean = if (n >= 1L) mean(v) else NA_real_,
    r_sd = if (n >= 2L) sqrt(sum((v - mean(v))^2) / (n - 1L)) else NA_real_
  )
}

#' Decide whether a rounded correlation matrix can be positive semidefinite
#'
#' Given a reported correlation matrix `R` whose off-diagonal entries are
#' rounded to `decimals` decimal places, decide whether *any* positive
#' semidefinite (PSD) matrix is consistent with the induced rounding box. The
#' box is `X_ii = 1` exactly and, for `i != j`,
#' `X_ij` in `[R_ij - delta, R_ij + delta]` intersected with `[-1, 1]`, where
#' `delta = 0.5 * 10^(-decimals)` unless a `delta` is supplied directly.
#'
#' The method is a verified witness-vector bound. For any test direction `v`,
#' the most PSD-favourable in-box matrix along `v` attains
#' `max_{X in box} v'Xv = v'Rv + delta*(||v||_1^2 - ||v||_2^2)`. If this maximum
#' is negative, no in-box matrix is PSD and `v` certifies inconsistency. The
#' evaluation of this quantity is bounded by a rigorous a-priori floating-point
#' error model (Higham 2002, Ch. 3), so the inconsistency verdict does not
#' depend on any solver tolerance.
#'
#' @section Verdicts, tiers and certification:
#' \describe{
#'   \item{`inconsistent`}{No PSD matrix exists in the rounding box. Reached at
#'     tier `precheck` (a reported entry is out of range even at its nearest box
#'     edge), `witness` (a test vector `v` gives a rigorously-negative upper
#'     bound `B_upper < 0`) or `pocs` (alternating projections find a vector or
#'     matrix witness with such a bound). Always certified.}
#'   \item{`consistent`}{`certified = TRUE` when an explicit in-box matrix was
#'     verified PSD (Rump 2006) -- a rigorous existence certificate.
#'     `certified = FALSE` marks a *presumed* consistent: the witness margin is
#'     comfortably positive but no in-box PSD matrix was exhibited, so the
#'     verdict means only "not shown inconsistent".}
#'   \item{`undecided`}{The witness margin sits in the precision-limited
#'     ambiguous zone `[0, tau]` and alternating projections could certify
#'     neither an in-box PSD matrix nor an inconsistency.}
#' }
#'
#' @section Rigor guarantee (and what it does not prove):
#' If `verdict == "inconsistent"`, then no PSD matrix exists in the rounding box,
#' subject to the stated floating-point error model (IEEE double precision,
#' round-to-nearest, unit roundoff `u = .Machine$double.eps / 2`, with Higham
#' `gamma_n` backward/forward error bounds applied conservatively). The verdict
#' does not rely on solver tolerances. Equivalently: the reported values cannot
#' be the **complete-data, single-sample Pearson** correlation matrix of any
#' dataset, up to the stated rounding. The inference from there to a reporting
#' error requires ruling out legitimate generators of non-PSD reported matrices
#' -- pairwise deletion (per-cell n), polychoric/tetrachoric estimation,
#' meta-analytically assembled cells, or upstream disattenuation; large
#' severities (see [localize_psd_fault()]) are hard to explain by any of these.
#' The complementary guarantee also holds: because the bound is a sound
#' over-estimate, a rounding box that contains any PSD matrix can never be
#' reported `inconsistent`.
#'
#' @param R The reported correlation table: a square matrix or data frame with ones
#'   on the diagonal. One triangle is enough, and an empty diagonal means 1. The
#'   values can also be text, as printed (`".50"`, `"-.12**"`, a dash for an empty
#'   cell), with the variable names as row names or in a first column. Text keeps
#'   trailing zeros, so `decimals` can then be left out. Small asymmetries are symmetrized with a warning;
#'   large ones error. `p >= 2` is required. Off-diagonal `NA` entries
#'   (symmetric) are allowed and are freed to `[-1, 1]`: verdicts then hold for
#'   *every* possible value of the missing cells (an `inconsistent` is the
#'   stronger claim "inconsistent whatever the unreported values were").
#' @param decimals Decimal places the off-diagonals were rounded to: a single
#'   integer, or a `p x p` symmetric matrix for mixed-precision tables. Required
#'   unless `delta` is given or `R` is text, where it is counted in each cell. There is no default, because R drops trailing zeros
#'   (.50 becomes 0.5), so only the article can tell. Declaring too many decimals makes the box too narrow and can flag a valid table, so a
#'   warning is given if every reported value fits fewer decimals.
#' @param delta Optional absolute half-width(s) of the rounding box: a scalar or
#'   a `p x p` symmetric matrix. Overrides `decimals`; requires
#'   `rounding = "nearest"`.
#' @param tau Non-negative width of the precision-limited ambiguous zone. When
#'   neither the cheap tiers nor alternating projections certify a verdict, the
#'   result is `undecided` if the witness upper bound lies in `[0, tau]`, and a
#'   presumed (uncertified) `consistent` if it is larger. Defaults to `10 *` the (maximum) box half-width.
#' @param rounding The rule that produced the reported values: `"nearest"`
#'   (default; symmetric box of half-width `0.5 * 10^(-decimals)`),
#'   `"truncate"` (toward zero), `"floor"`, or `"ceiling"` (asymmetric boxes of
#'   width `10^(-decimals)`). Using the rule that actually generated the values
#'   is a soundness requirement: a mismatched symmetric box can exclude the true
#'   value and mislabel a valid matrix.
#' @param sdp When to call the semidefinite-programming fallback, which
#'   finds the largest smallest eigenvalue `t*` that any matrix in the box can
#'   have. `"fallback"` (default) runs it only when the quicker tiers leave the result `undecided` or consistent but uncertified;
#'   `"never"` skips it; `"always"` also attaches the solver's estimate `t_hat`
#'   to results the quicker tiers already decided (takes a few seconds for tables
#'   of 40 or more variables).
#'   The solver only proposes: a vector or matrix witness it suggests is
#'   accepted as `inconsistent` only if port's own floating-point-safe bound
#'   certifies it, and a PSD matrix it suggests is accepted as `consistent`
#'   only after clipping to the box and Rump verification.
#' @param boundary_tol Non-negative tolerance for the `boundary` flag. When the
#'   SDP tier can rigorously show that the attainable minimum eigenvalue `t*`
#'   lies in `[-boundary_tol, boundary_tol]` but neither side can be
#'   certified, the matrix is reported `consistent` with `boundary = TRUE`
#'   (generous to the authors) and a note explaining that consistency relies
#'   on a singular or near-singular fit. Default `1e-8`.
#'
#' @return An object of class `corr_psd_check` (a list) with elements
#'   `verdict`, `tier`, `certified`, `witness`, `margin`, `b_upper`, `delta`
#'   (maximum half-width), `p`, `rounding`, `certified_matrix`, `detail`,
#'   `note`, `boundary` (`TRUE` for the boundary case above), `bracket`
#'   (rigorous lower and upper bounds on `t*` from the SDP tier, else `NA`),
#'   `t_hat` (solver estimate of `t*`, else `NA`), `witness_matrix` (factor `W`
#'   of a certified matrix witness `Z = WW'`, else `NULL`), and a summary of the reported off-diagonal correlations `r_min`,
#'   `r_max`, `r_mean`, `r_sd` (over the unique off-diagonal entries, excluding
#'   the unit diagonal and any `NA` cells; `r_sd` is the sample SD, `NA` when
#'   fewer than two correlations are present). See [certificate()] and the print
#'   method.
#'
#' @examples
#' # Strongly inconsistent 3x3: r12 = r13 = 0.9, r23 = -0.9.
#' R <- matrix(c(1, 0.9, 0.9,
#'               0.9, 1, -0.9,
#'               0.9, -0.9, 1), 3, 3)
#' check_corr_psd(R, decimals = 2)
#'
#' # A genuine correlation matrix rounded to 2dp is never inconsistent.
#' G <- round(cor(matrix(rnorm(200), ncol = 4)), 2)
#' check_corr_psd(G, decimals = 2)
#'
#' @seealso [certificate()], [check_witness()], [check_corr_psd_batch()]
#' @export
check_corr_psd <- function(
  R,
  decimals = NULL,
  delta = NULL,
  tau = NULL,
  rounding = c("nearest", "truncate", "floor", "ceiling"),
  sdp = c("fallback", "never", "always"),
  boundary_tol = 1e-8
) {
  rounding <- match.arg(rounding)
  sdp <- match.arg(sdp)
  if (
    !is.numeric(boundary_tol) ||
      length(boundary_tol) != 1L ||
      !is.finite(boundary_tol) ||
      boundary_tol < 0
  ) {
    stop("`boundary_tol` must be a single non-negative finite number.", call. = FALSE)
  }
  tab <- .read_table(R)
  R <- unname(.validate_corr_maybe_na(tab$R))
  has_na <- anyNA(R)
  decimals <- .table_decimals(tab, decimals, delta)
  p <- nrow(R)

  # --- precision arguments ---------------------------------------------------
  .validate_precision(decimals, delta, rounding, p)
  .report_input(tab$R, if (is.null(delta)) decimals, text = tab$text)
  chk_tau <- function(tau) {
    if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau < 0) {
      stop("`tau` must be a single non-negative finite number.", call. = FALSE)
    }
    tau
  }

  uniform <- .is_uniform_box(has_na, decimals, delta, rounding)

  if (!uniform) {
    bx <- .reported_box(R, decimals, delta, rounding)
    if (!is.null(tau)) {
      chk_tau(tau)
    }
    res <- .check_general_box(R, bx, rounding, tau, sdp, boundary_tol)
    res[c("r_min", "r_max", "r_mean", "r_sd")] <- .offdiag_stats(R)
    attr(res, "R") <- R
    attr(res, "uniform_box") <- FALSE
    attr(res, "table_box") <- .table_box(R, decimals, delta, rounding)
    return(.name_check(res, tab$vars))
  }

  if (is.null(delta)) {
    delta <- 0.5 * 10^(-decimals)
  }
  if (is.null(tau)) {
    tau <- 10 * delta
  }
  tau <- chk_tau(tau)

  # The tiered logic lives in build(); we attach R to the result at a single
  # exit point so downstream tools (e.g. localize_psd_fault()) can recover it.
  build <- function() {
    # Tier 1: precheck (out-of-range reported entry).
    pc <- .precheck_range(R, delta)
    if (!is.null(pc)) {
      return(.new_corr_psd_check(
        verdict = "inconsistent",
        tier = "precheck",
        delta = delta,
        p = p,
        certified = TRUE,
        detail = pc,
        note = sprintf(
          "Reported entry R[%d,%d] = %s is out of range: |%s| - delta = %.4g > 1.",
          pc$i,
          pc$j,
          format(pc$value),
          format(pc$value),
          abs(pc$value) - delta
        )
      ))
    }

    # Tier 2: witness-vector bound (primary inconsistency path).
    w <- .witness_search(R, delta)
    if (!is.null(w) && w$B_upper < 0) {
      return(.new_corr_psd_check(
        verdict = "inconsistent",
        tier = "witness",
        delta = delta,
        p = p,
        certified = TRUE,
        witness = w$v,
        margin = w$M_hat,
        b_upper = w$B_upper
      ))
    }

    b_upper <- if (is.null(w)) NA_real_ else w$B_upper
    margin <- if (is.null(w)) NA_real_ else w$M_hat

    # Consistency: try to exhibit and verify an in-box PSD matrix.
    cons <- .construct_consistent(R, delta)
    if (!is.null(cons)) {
      return(.new_corr_psd_check(
        verdict = "consistent",
        tier = "witness",
        delta = delta,
        p = p,
        certified = TRUE,
        margin = margin,
        b_upper = b_upper,
        certified_matrix = cons$X,
        note = cons$how
      ))
    }

    # Inconsistency certificate from the gap between the box and the PSD cone:
    # a short search first (enough for clear cases), then, if no in-box PSD
    # matrix is found either, a long one.
    bb <- .box_bounds(R, delta)
    from_gap <- function(pw) {
      .new_corr_psd_check(
        verdict = "inconsistent",
        tier = "pocs",
        delta = delta,
        p = p,
        certified = TRUE,
        witness = pw$witness,
        witness_matrix = pw$witness_matrix,
        margin = pw$margin,
        b_upper = pw$b_upper,
        note = .projection_note(pw)
      )
    }
    pw <- .projection_witness(bb$lo, bb$hi, bb$off, max_iter = 100L)
    if (!is.null(pw)) {
      return(from_gap(pw))
    }

    # Escalate to the self-contained POCS consistency search.
    pocs <- .pocs_consistent(R, delta)
    if (!is.null(pocs)) {
      return(.new_corr_psd_check(
        verdict = "consistent",
        tier = "pocs",
        delta = delta,
        p = p,
        certified = TRUE,
        margin = margin,
        b_upper = b_upper,
        certified_matrix = pocs$X,
        note = pocs$how
      ))
    }

    pw <- .projection_witness(bb$lo, bb$hi, bb$off)
    if (!is.null(pw)) {
      return(from_gap(pw))
    }

    # Nothing certified. If the witness margin is comfortably positive we report
    # a PRESUMED "consistent" (not shown inconsistent); otherwise "undecided".
    if (!is.na(b_upper) && b_upper > tau) {
      return(.new_corr_psd_check(
        verdict = "consistent",
        tier = "witness",
        delta = delta,
        p = p,
        certified = FALSE,
        margin = margin,
        b_upper = b_upper,
        note = paste(
          "presumed: not shown inconsistent (witness margin above tau);",
          "no in-box PSD matrix was certified"
        )
      ))
    }

    .new_corr_psd_check(
      verdict = "undecided",
      tier = "pocs",
      delta = delta,
      p = p,
      certified = FALSE,
      margin = margin,
      b_upper = b_upper,
      note = paste(
        "witness margin within the precision-limited zone [0, tau]",
        "and no in-box PSD matrix could be constructed or found by",
        "alternating projections"
      )
    )
  }

  res <- build()
  bb <- .box_bounds(R, delta)
  res <- .apply_sdp(res, bb$lo, bb$hi, bb$off, sdp, boundary_tol)
  res[c("r_min", "r_max", "r_mean", "r_sd")] <- .offdiag_stats(R)
  attr(res, "R") <- R
  attr(res, "uniform_box") <- TRUE
  .name_check(res, tab$vars)
}

# Keep the variable names with the result, and add them to the note about an
# impossible cell.
.name_check <- function(res, vars) {
  if (is.null(vars)) {
    return(res)
  }
  attr(res, "vars") <- vars
  if (identical(res$tier, "precheck")) {
    cell <- cbind(res$detail$i, res$detail$j)
    res$note <- c(res$note, sprintf("Cell: %s.", .cell_label(cell, vars)))
  }
  res
}

# .check_box() followed by the SDP fallback, with the defaults of
# check_corr_psd().
.check_general_box <- function(
  R,
  bx,
  rounding,
  tau = NULL,
  sdp = "fallback",
  boundary_tol = 1e-8
) {
  res <- .check_box(R, bx, tau %||% (10 * bx$half_max), rounding)
  .apply_sdp(res, bx$lo, bx$hi, bx$off, sdp, boundary_tol)
}

# General (heterogeneous) box path: asymmetric rounding rules, per-cell
# precision, and NA cells freed to [-1, 1]. Mirrors the uniform tiers on the
# generalized box machinery; all certificates are as rigorous as the uniform
# path (witness bound + Rump-verified POCS point).
.check_box <- function(R, bx, tau, rounding) {
  p <- nrow(R)
  n_na <- sum(bx$na_mask & upper.tri(R))
  na_note <- if (n_na > 0L) {
    sprintf(
      paste0(
        "%d missing cell(s) freed to [-1, 1]; the verdict holds for ",
        "every possible value of the missing entries."
      ),
      n_na
    )
  } else {
    NULL
  }

  # Tier 1: precheck -- a reported interval entirely outside [-1, 1].
  if (any(bx$empty)) {
    k <- which(bx$empty & upper.tri(R), arr.ind = TRUE)[1L, ]
    i <- as.integer(k[1])
    j <- as.integer(k[2])
    return(.new_corr_psd_check(
      verdict = "inconsistent",
      tier = "precheck",
      delta = bx$half_max,
      p = p,
      certified = TRUE,
      rounding = rounding,
      detail = list(i = i, j = j, value = R[i, j]),
      note = c(
        sprintf(
          "Reported entry R[%d,%d] = %s cannot arise from any value in [-1, 1] under the '%s' rule.",
          i,
          j,
          format(R[i, j]),
          rounding
        ),
        na_note
      )
    ))
  }

  # Tier 2: box witness (primary inconsistency path).
  imp <- .box_inconsistent(bx$lo, bx$hi, bx$off)
  if (isTRUE(imp$inconsistent)) {
    return(.new_corr_psd_check(
      verdict = "inconsistent",
      tier = "witness",
      delta = bx$half_max,
      p = p,
      certified = TRUE,
      rounding = rounding,
      witness = imp$witness,
      margin = imp$margin,
      b_upper = imp$b_upper,
      note = na_note
    ))
  }

  # Inconsistency from the gap between the box and the PSD cone: a short search,
  # repeated at length below if no in-box PSD matrix is found.
  from_gap <- function(pw) {
    .new_corr_psd_check(
      verdict = "inconsistent",
      tier = "pocs",
      delta = bx$half_max,
      p = p,
      certified = TRUE,
      rounding = rounding,
      witness = pw$witness,
      witness_matrix = pw$witness_matrix,
      margin = pw$margin,
      b_upper = pw$b_upper,
      note = c(.projection_note(pw), na_note)
    )
  }
  pw <- .projection_witness(bx$lo, bx$hi, bx$off, max_iter = 100L)
  if (!is.null(pw)) {
    return(from_gap(pw))
  }

  # Consistency: POCS search + Rump verification on the heterogeneous box.
  hit <- .pocs_feasible(bx$lo, bx$hi, bx$off)
  if (!is.null(hit)) {
    return(.new_corr_psd_check(
      verdict = "consistent",
      tier = "pocs",
      delta = bx$half_max,
      p = p,
      certified = TRUE,
      rounding = rounding,
      margin = imp$margin,
      b_upper = imp$b_upper,
      certified_matrix = hit$X,
      note = c(
        .pocs_note(hit),
        na_note
      )
    ))
  }

  pw <- .projection_witness(bx$lo, bx$hi, bx$off)
  if (!is.null(pw)) {
    return(from_gap(pw))
  }

  if (!is.na(imp$b_upper) && imp$b_upper > tau) {
    return(.new_corr_psd_check(
      verdict = "consistent",
      tier = "witness",
      delta = bx$half_max,
      p = p,
      certified = FALSE,
      rounding = rounding,
      margin = imp$margin,
      b_upper = imp$b_upper,
      note = c(
        paste(
          "presumed: not shown inconsistent (witness margin above tau);",
          "no in-box PSD matrix was certified"
        ),
        na_note
      )
    ))
  }

  .new_corr_psd_check(
    verdict = "undecided",
    tier = "pocs",
    delta = bx$half_max,
    p = p,
    certified = FALSE,
    rounding = rounding,
    margin = imp$margin,
    b_upper = imp$b_upper,
    note = c(
      paste(
        "witness margin within the precision-limited zone [0, tau]",
        "and no in-box PSD matrix could be found by alternating",
        "projections"
      ),
      na_note
    )
  )
}

# SDP fallback tier (see sdp.R). Runs only when port's own tiers left the result
# undecided or uncertified (sdp = "fallback"), or on every result to attach the
# solver's estimate t_hat (sdp = "always"). The solver never decides a verdict:
# it proposes a witness or an in-box matrix, which port certifies itself.
.apply_sdp <- function(res, lo, hi, off, sdp, boundary_tol) {
  unresolved <- identical(res$verdict, "undecided") ||
    (identical(res$verdict, "consistent") && !isTRUE(res$certified))
  if (identical(sdp, "never") || !(unresolved || identical(sdp, "always"))) {
    return(res)
  }
  # port's own best witness as a bound on t* (normalised by ||v||^2)
  own_upper <- if (!is.null(res$witness) && !is.na(res$b_upper)) {
    res$b_upper / sum(res$witness^2)
  } else {
    NA_real_
  }
  st <- .sdp_tier(lo, hi, off, boundary_tol, best_b_upper = own_upper)
  if (is.null(st)) {
    if (unresolved) {
      res$note <- c(res$note, "the SDP fallback was tried but the solver failed")
    }
    return(res)
  }
  res$t_hat <- st$t_hat
  if (!unresolved) {
    return(res) # sdp = "always" on an already-decided result: estimate only
  }
  if (identical(st$status, "inconsistent")) {
    res$verdict <- "inconsistent"
    res$tier <- "sdp"
    res$certified <- TRUE
    res$witness <- st$witness
    res$witness_matrix <- st$witness_matrix
    res$b_upper <- st$b_upper
    res$margin <- st$margin
    res$bracket <- st$bracket
    res$certified_matrix <- NULL
    res$note <- st$how
  } else if (identical(st$status, "consistent")) {
    res$verdict <- "consistent"
    res$tier <- "sdp"
    res$certified <- TRUE
    res$certified_matrix <- st$X
    res$bracket <- st$bracket
    res$note <- st$how
  } else if (identical(st$status, "boundary")) {
    res$verdict <- "consistent"
    res$tier <- "sdp"
    res$certified <- FALSE
    res$boundary <- TRUE
    res$bracket <- st$bracket
    res$note <- c(
      st$how,
      paste(
        "Common causes: a composite or total reported with its components,",
        "sum scores, a full set of dummy variables, or ipsative scores;",
        "see localize_psd_fault() for the structural diagnosis."
      )
    )
  } else {
    res$bracket <- st$bracket
    res$note <- c(res$note, st$how)
  }
  res
}

# Evidence note for a consistency certificate from .pocs_feasible().
.pocs_note <- function(hit) {
  if (is.null(hit$merged)) {
    return(
      "alternating projections found an in-box matrix, independently verified PSD"
    )
  }
  sprintf(
    paste(
      "variables correlated exactly +-1 were merged (%d remain); alternating",
      "projections found a matrix on them, independently verified PSD, which",
      "expands exactly to an in-box PSD matrix"
    ),
    hit$merged
  )
}

# Whether the rounding box is the uniform one (nearest rounding, one precision
# for every cell, no missing cells), which check_corr_psd() and check_witness()
# treat with the uniform bound rather than the general box.
.is_uniform_box <- function(has_na, decimals, delta, rounding) {
  !has_na &&
    identical(rounding, "nearest") &&
    !is.matrix(decimals) &&
    !is.matrix(delta)
}

#' Check a witness vector against a reported correlation table
#'
#' Evaluates the bound behind an `inconsistent` verdict for one given vector of
#' weights, without any search. Use it to check the witness that
#' [check_corr_psd()] reports (see [certificate()]), a witness from another
#' source, or one constructed by hand.
#'
#' For weights `v`, the bound is the largest value that `v'Xv` can take over
#' all matrices `X` whose entries lie within the rounding ranges of the
#' reported table, plus a rigorous allowance for floating-point error. `v'Xv`
#' is the variance of the weighted sum of the standardized variables, so a
#' negative bound proves that no dataset can have produced the table. A
#' non-negative bound proves nothing: another vector may still give a negative
#' one.
#'
#' The rounding ranges are those of [check_corr_psd()], and so is the bound: for
#' the witness reported by [check_corr_psd()], `b_upper` is the same number.
#' Reported entries outside `[-1, 1]` even at the nearest end of their range are
#' not examined here; [check_corr_psd()] reports them at tier `precheck`.
#'
#' @inheritParams check_corr_psd
#' @param witness A numeric vector of length `p` with finite entries, not all
#'   zero, whose largest absolute entry lies between `1e-100` and `1e100`.
#' @return A one-row tibble with columns `verdict` (`"inconsistent"` if the witness
#'   proves it, otherwise `"undecided"`, since one witness cannot show that a table
#'   is consistent), `b_upper` (the rigorous upper bound;
#'   negative proves inconsistency) and `margin` (the same maximum without the
#'   floating-point allowance).
#' @examples
#' R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
#'
#' # The witness found by check_corr_psd():
#' result <- check_corr_psd(R, decimals = 2)
#' check_witness(R, certificate(result)$witness, decimals = 2)
#'
#' # A witness by hand: variable 1 minus variables 2 and 3.
#' check_witness(R, c(1, -1, -1), decimals = 2)
#'
#' @seealso [check_corr_psd()], [certificate()]
#' @export
check_witness <- function(
  R,
  witness,
  decimals = NULL,
  delta = NULL,
  rounding = c("nearest", "truncate", "floor", "ceiling")
) {
  rounding <- match.arg(rounding)
  tab <- .read_table(R)
  R <- unname(.validate_corr_maybe_na(tab$R))
  has_na <- anyNA(R)
  decimals <- .table_decimals(tab, decimals, delta)
  p <- nrow(R)
  .validate_precision(decimals, delta, rounding, p)
  .report_input(tab$R, if (is.null(delta)) decimals, text = tab$text)
  if (
    !is.numeric(witness) ||
      length(witness) != p ||
      !all(is.finite(witness)) ||
      all(witness == 0)
  ) {
    stop(
      sprintf(
        "`witness` must be a numeric vector of length %d, finite and not all zero.",
        p
      ),
      call. = FALSE
    )
  }
  witness <- as.numeric(witness)
  # The bound scales with ||witness||^2, so the verdict does not depend on the
  # scale; this range keeps every intermediate clear of overflow and makes
  # underflow error negligible next to the bound's slack (>= u * max v_i^2).
  scale <- max(abs(witness))
  if (scale < 1e-100 || scale > 1e100) {
    stop(
      "The largest absolute entry of `witness` must lie between 1e-100 and ",
      "1e100. Rescaling the witness does not change the verdict.",
      call. = FALSE
    )
  }

  bound <- if (.is_uniform_box(has_na, decimals, delta, rounding)) {
    if (is.null(delta)) {
      delta <- 0.5 * 10^(-decimals)
    }
    .witness_bound(R, witness, delta)
  } else {
    box <- .reported_box(R, decimals, delta, rounding)
    .witness_box_bound(box$lo, box$hi, box$off, witness)
  }
  tibble::tibble(
    verdict = if (bound$B_upper < 0) "inconsistent" else "undecided",
    b_upper = bound$B_upper,
    margin = bound$M_hat
  )
}
