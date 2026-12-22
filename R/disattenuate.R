# -----------------------------------------------------------------------------
# Reliability disattenuation, box-aware and rounding-aware.
#
# Spearman's correction for attenuation inflates each observed correlation by the
# geometric mean of the two variables' reliabilities:
#     D_ij = R_ij / sqrt(rho_i * rho_j),   D_ii = 1.
# Because reliabilities are in (0, 1], this only ever moves the matrix AWAY from
# the PSD cone, so a valid observed matrix can become an inconsistent *construct*
# matrix under the reliabilities the authors themselves report. This module asks
# whether that disattenuated matrix is inconsistent / consistent but implausible / consistent,
# accounting for the rounding of both the correlations and the reliabilities.
#
# Key facts used (single common reliability rho, exact values):
#   * D = I + (1/rho) * (R - I), so the disattenuated matrix loses positive
#     semidefiniteness exactly below rho*_psd = 1 - lambda_min(R);
#   * some |D_ij| exceeds 1 below rho*_range = max|R_ij|;
#   * some |D_ij| exceeds a plausibility cutoff c below max|R_ij| / c.
# The forward verdict at reported reliabilities is the rigorous, box-aware one
# (it reuses the package's witness / Rump box machinery via .box_feasible());
# the reported rho* thresholds are the point closed forms, for the narrative.
# -----------------------------------------------------------------------------

#' Disattenuate a correlation matrix for measurement (un)reliability
#'
#' Apply Spearman's correction for attenuation:
#' `D_ij = R_ij / sqrt(rho_i * rho_j)` with the diagonal held at 1.
#'
#' @param R A correlation table, as for [check_corr_psd()], or with the
#'   reliabilities on the diagonal if `reliability = "diagonal"`. Missing (`NA`)
#'   cells stay missing.
#' @param reliability A single reliability applied to all variables, a
#'   length-`p` vector of per-variable reliabilities, or `"diagonal"` to take them
#'   from the diagonal of `R` (see [check_disattenuated_psd()]). Each must be in
#'   `(0, 1]`.
#' @return The disattenuated matrix (unit diagonal). Off-diagonals may exceed 1
#'   in magnitude, which is itself diagnostic (see [check_disattenuated_psd()]).
#' @examples
#' R <- matrix(c(1, 0.6, 0.5, 0.6, 1, 0.55, 0.5, 0.55, 1), 3, 3)
#' disattenuate(R, 0.7)
#' @seealso [check_disattenuated_psd()]
#' @export
disattenuate <- function(R, reliability) {
  tab <- .read_table(R)
  if (identical(reliability, "diagonal")) {
    from <- .diagonal_reliability(tab$R)
    tab$R <- from$R
    reliability <- from$reliability
  }
  R <- unname(.validate_corr_maybe_na(tab$R))
  .report_input(tab$R, tab$decimals, reliability, tab$text)
  D <- .disattenuate(R, reliability)
  dimnames(D) <- dimnames(tab$R)
  D
}

.disattenuate <- function(R, reliability) {
  p <- nrow(R)
  rel <- .check_reliability(reliability, p)
  s <- 1 / sqrt(rel)
  D <- outer(s, s) * R
  diag(D) <- 1
  D
}

# Reliabilities printed on the diagonal of the table. Returns `R` with ones there,
# the reliabilities, and the variables without one (`uncorrected`).
#
# A 1 and an empty cell both mean that a variable is not corrected, as is usual for
# age or gender. If its reliability was only left out, 1 is still the safe choice:
# the matrix with the reliabilities on its diagonal is easier to make PSD the larger
# they are, so this cannot make a valid table inconsistent.
.diagonal_reliability <- function(R) {
  from <- .split_diagonal(R)
  rel <- from$reliability
  if (any(rel <= 0 | rel > 1)) {
    stop("On the diagonal: ", .reliability_range_message(rel), call. = FALSE)
  }
  if (all(rel == 1)) {
    stop(
      "The diagonal of `R` holds no reliabilities, only ones or empty cells.",
      call. = FALSE
    )
  }
  from
}

.split_diagonal <- function(R) {
  if (!is.matrix(R) || !is.numeric(R) || nrow(R) != ncol(R)) {
    stop("`R` must be a square numeric matrix.", call. = FALSE)
  }
  rel <- unname(diag(R))
  rel[is.na(rel)] <- 1
  diag(R) <- 1
  list(R = R, reliability = rel, uncorrected = which(rel == 1))
}

.check_reliability <- function(reliability, p) {
  if (!is.numeric(reliability) || anyNA(reliability)) {
    stop("`reliability` must be numeric and non-missing.", call. = FALSE)
  }
  if (!(length(reliability) %in% c(1L, p))) {
    stop(
      sprintf("`reliability` must have length 1 or p = %d.", p),
      call. = FALSE
    )
  }
  if (any(reliability <= 0) || any(reliability > 1)) {
    stop(.reliability_range_message(reliability), call. = FALSE)
  }
  if (length(reliability) == 1L) rep(reliability, p) else reliability
}

# The box of corrected correlations to test. X = (corrected matrix) is PSD iff the
# observed matrix with the reliabilities on its diagonal is PSD (the two are
# congruent through diag(sqrt(rho))). A larger diagonal can only help, so over
# the rounding box of the reliabilities the most favourable choice is always the
# upper end of every one of them, whatever the correlations are. Scaling by
# those upper ends gives a unit-diagonal box that contains a PSD matrix exactly
# when some admissible correlations and reliabilities give a valid corrected
# matrix. The same choice gives the smallest |D_ij| of every cell, and |D| <= 1
# is implied by positive semidefiniteness.
#
# Returns the box clipped to [-1, 1], the smallest attainable magnitude per cell
# (for the range / plausibility flags), and the point centre. Bounds are widened
# by a few rounding errors, so that a cell at exactly 1 is not called impossible.
#
# `box` is the .reported_box() of the correlations, `rel_top` the upper end of each
# reliability.
.disattenuated_box <- function(R, reliability, box, rel_top) {
  s <- 1 / sqrt(rel_top)
  ss <- outer(s, s)
  off <- upper.tri(R) | lower.tri(R)
  pad <- 8 * .unit_roundoff() * pmax(abs(box$lo_raw), abs(box$hi_raw)) * ss
  lo <- box$lo_raw * ss - pad
  hi <- box$hi_raw * ss + pad
  # unreported cells: free in [-1, 1] after correction too
  miss <- is.na(R)
  lo[miss] <- -1
  hi[miss] <- 1
  min_abs <- pmax(lo, -hi, 0)
  diag(min_abs) <- 0
  min_abs[miss] <- 0
  lo <- pmin(pmax(lo, -1), 1)
  hi <- pmin(pmax(hi, -1), 1)
  diag(lo) <- 1
  diag(hi) <- 1
  list(
    lo = lo,
    hi = hi,
    off = off,
    min_abs = min_abs,
    center = .disattenuate(R, reliability)
  )
}

# Forward verdict on a disattenuated box: inconsistent / consistent but implausible / consistent /
# undecided, plus the offending cells.
.disatten_forward <- function(iv, cutoff) {
  off <- iv$off
  ut <- which(upper.tri(iv$min_abs), arr.ind = TRUE)
  ma <- iv$min_abs[upper.tri(iv$min_abs)]
  # cells certainly out of range (|D| > 1) or certainly consistent but implausible (|D| > cutoff)
  imp_rows <- ut[ma > 1, , drop = FALSE]
  impl_rows <- ut[ma > cutoff & ma <= 1, , drop = FALSE]

  range_inconsistent <- nrow(imp_rows) > 0L
  fe <- .box_status(iv$lo, iv$hi, off)
  psd_inconsistent <- identical(fe$status, "infeasible")
  inconsistent <- range_inconsistent || psd_inconsistent

  any_implausible <- any(ma > cutoff) # includes >1 cells, but those imply inconsistent
  verdict <- if (inconsistent) {
    "inconsistent"
  } else if (any_implausible) {
    "consistent but implausible"
  } else if (identical(fe$status, "feasible")) {
    "consistent"
  } else {
    "undecided"
  }

  list(
    verdict = verdict,
    psd_status = fe$status,
    range_inconsistent = range_inconsistent,
    psd_inconsistent = psd_inconsistent,
    inconsistent_cells = imp_rows,
    implausible_cells = impl_rows
  )
}

.new_disattenuation_check <- function(...) {
  structure(list(...), class = "corr_disattenuation_check")
}

# Common-rho point thresholds (the interpretable narrative numbers, computed at
# the exact reported values; the box-sound counterpart is .rho_inconsistent_box).
.rho_thresholds <- function(R, cutoff) {
  # NA cells: the point thresholds use a PSD-seeking completion of them.
  R_pt <- if (anyNA(R)) .complete_na(R) else R
  lam_min <- min(eigen(R_pt, symmetric = TRUE, only.values = TRUE)$values)
  max_r <- max(abs(R[upper.tri(R)]), na.rm = TRUE)
  rho_inconsistent <- max(1 - lam_min, max_r) # below -> inconsistent
  rho_plausible <- if (cutoff < 1) {
    max(1 - lam_min, max_r / cutoff)
  } else {
    rho_inconsistent
  }
  list(
    lambda_min = lam_min,
    max_r = max_r,
    rho_inconsistent = rho_inconsistent,
    rho_plausible = rho_plausible,
    # which constraint sets each boundary
    inconsistent_binds = if ((1 - lam_min) >= max_r) "PSD" else "range",
    plausible_binds = if (cutoff < 1 && (max_r / cutoff) > (1 - lam_min)) {
      "range"
    } else {
      "PSD"
    }
  )
}

# Box-sound critical reliability: the largest common rho at which the
# disattenuated BOX (correlations rounded to delta_R; reliabilities treated as
# exact, since rho is the variable being solved for) is still certifiably
# inconsistent. The claim "the disattenuation is inconsistent for any common
# reliability <= rho*_box" is therefore sound even allowing for rounding of the
# reported correlations -- unlike the point closed form, which ignores it.
#
# The corrected matrix is PSD iff the observed one with rho on its diagonal is,
# that is iff lambda_min(X) >= 1 - rho. So the box holds a valid corrected matrix
# iff t* >= 1 - rho, with t* the largest smallest eigenvalue in the box of
# observed correlations, and rho*_box = 1 - t*. A rigorous upper bound on t*
# gives a sound rho*_box. (|D_ij| <= 1 is implied by positive semidefiniteness.)
#
# Returns 0 when no reliability >= floor_rho is certifiably inconsistent
# ("vacuous"), and NA when the observed box is itself inconsistent at rho = 1.
.rho_inconsistent_box <- function(
  b,
  observed_inconsistent,
  floor_rho = 0.01,
  tol = 1e-4
) {
  if (isTRUE(observed_inconsistent)) {
    return(NA_real_)
  }
  fit <- .quick_margin(b$lo, b$hi, b$off, sign_only = FALSE, tol = tol,
    max_iter = 3000L)
  upper <- fit$t_upper
  if (upper - fit$t >= tol) {
    upper <- min(upper, .ipm_margin(b$lo, b$hi, b$off, sign_only = FALSE,
      tol = tol)$t_upper)
  }
  rho <- min(1 - upper, 1)
  if (rho < floor_rho) 0 else rho
}

#' Check whether a disattenuated correlation matrix can be valid
#'
#' Given a reported (rounded) correlation matrix and measurement reliabilities,
#' decide whether the reliability-disattenuated construct matrix is
#' `inconsistent` (no PSD matrix fits, or a corrected correlation exceeds 1),
#' `consistent but implausible` (valid, but a corrected correlation exceeds `max_plausible_r`),
#' `consistent`, or `undecided`. With a sample size `n`, an invalid matrix that
#' sampling error can explain is `within sampling error`. The inconsistency side is rigorous and box-aware
#' (it reuses the package's witness / Rump machinery); rounding of both the
#' correlations and the reliabilities is taken into account.
#'
#' With `reliability = NULL` the function instead reports the *critical
#' reliability* thresholds (the reliability below which disattenuation is
#' inconsistent / consistent but implausible) -- useful when reliabilities were not reported.
#'
#' @section Sampling error:
#' Corrected correlations vary more between samples than observed ones. They can
#' go past 1, or stop fitting together, although nothing is wrong with the data or
#' the reporting. This happens when constructs are close to redundant and samples
#' are small: with five scales of four items, a true construct correlation of .9
#' and n = 200, 40% of valid simulated tables were `inconsistent`.
#'
#' Give the sample size `n` to allow for this. If the corrected matrix is invalid,
#' the function then simulates 1,999 samples of that size from the nearest valid
#' population and counts how often the corrected matrix is at least as far from
#' valid as the reported one. If that share, the p-value, is above
#' `sampling_level`, the verdict is `within sampling error` instead of
#' `inconsistent`. In simulations, at most about 2% of valid tables were still
#' `inconsistent` at the default level of .01, also when all constructs were
#' identical.
#'
#' The simulation assumes normal data, reliabilities that are coefficient alpha
#' from the same sample, and items that measure their construct equally well. Alpha
#' underestimates reliability when item loadings differ a lot, so the correction
#' is then too strong in every sample, whatever its size. With loadings from .3 to
#' .9, redundant constructs and n = 1,000, half of valid tables were still
#' `inconsistent`. An observed matrix that is itself inconsistent stays so:
#' correlations from one complete sample are always PSD.
#'
#' Allowing for sampling error also hides some real errors. In simulated tables of six
#' scales (n from 100 to 500) with one flipped sign, 41 were invalid only after the
#' correction. With `n`, 16 of these 41 were `within sampling error`.
#'
#' Without `n`, `inconsistent` says only that the corrected matrix cannot be used
#' as it stands (for example in a meta-analytic model). It is then not by itself
#' evidence of a reporting error.
#'
#' @section Scales that share items:
#' The correction assumes that the measurement errors of the scales are independent.
#' Scales with items in common share their errors, and the corrected correlations are
#' then too high. A total score and its subscales are one example, a broad scale and a
#' narrow one that use some of the same items another. In samples from real
#' questionnaire data with such scales, all 120 corrected matrices were `inconsistent`,
#' also with `n`. Test only scales without shared items. A warning appears if one
#' variable is almost fully predicted by the others, but that misses many such tables.
#'
#' @section Reliabilities on the diagonal:
#' Many tables print the reliabilities on the diagonal. Leave them there and use
#' `reliability = "diagonal"`. Variables with a 1 or an empty cell (`NA`) on the
#' diagonal, such as age, are not corrected. If such a reliability was only left
#' out, this can hide a problem but not create one.
#'
#' Check what the diagonal holds before you use it. Some tables print the square
#' root of the average variance extracted (AVE) there, which is not a reliability
#' and gives a wrong correction. The numbers look alike, so port cannot tell them
#' apart. The note under the table usually says which it is.
#'
#' @param R A reported correlation table, as for [check_corr_psd()], or with the
#'   reliabilities on the diagonal if `reliability = "diagonal"`.
#'   Missing (`NA`) cells are free in `[-1, 1]`, as in [check_corr_psd()]; the
#'   point (closed-form) thresholds then use a completion of them.
#' @param reliability A single common reliability, a length-`p` vector of
#'   per-variable reliabilities, `"diagonal"` to take them from the diagonal of `R`
#'   (see that section), or `NULL` to report only the critical thresholds.
#'   Per-variable thresholds are a later addition; with a vector, the forward
#'   verdict is returned but the `rho*` thresholds refer to the common-reliability
#'   model.
#' @param decimals Decimals the correlations were rounded to (sets the box on
#'   R): one number, or a matrix with one per cell. Required unless `R` is text.
#' @param reliability_decimals Decimals the reliabilities were rounded to (sets
#'   the box on the reliabilities): one number, or one per variable. Required if
#'   `reliability` is given, unless the reliabilities are text on the diagonal. Use `Inf` to treat reliabilities as exact.
#' @param max_plausible_r Plausibility cutoff on corrected correlations. A
#'   corrected `|D_ij|` above this (but at most 1) is flagged `consistent but implausible`.
#'   Default `1` disables the plausibility level (only the mathematical bound of
#'   1 flags `inconsistent`); set e.g. `0.9` to activate it.
#' @param plausible_floor Optional lowest reliability the measures could
#'   plausibly attain, used only for the narrative when `reliability = NULL`
#'   (a reachability note, never a filter; no default).
#' @param n Sample size, to allow for sampling error (see that section). `NULL`
#'   (default) allows for rounding only. If the correlations have different sample
#'   sizes, use the smallest.
#' @param items Number of items per scale: one number, or one per variable. More
#'   items make alpha more precise. `NULL` (default) assumes two, which allows for
#'   the most sampling error.
#' @param sampling_level Smallest p-value at which sampling error still counts as
#'   an explanation (default .01).
#' @param rounding The rule that produced the reported correlations and
#'   reliabilities, as in [check_corr_psd()].
#'
#' @return An S3 `corr_disattenuation_check` object; see the print method. With `n`
#'   and an invalid corrected matrix, `sampling` holds the p-value and the settings
#'   of the sampling-error check.
#' @references
#' Feldt, L. S. (1965). The approximate sampling distribution of Kuder-Richardson
#'   reliability coefficient twenty. *Psychometrika, 30*(3), 357-370.
#' @examples
#' R <- matrix(c(1, 0.60, 0.55, 0.60, 1, 0.50, 0.55, 0.50, 1), 3, 3)
#' # reported reliabilities:
#' check_disattenuated_psd(R, reliability = 0.6, decimals = 2,
#'                         reliability_decimals = 2, max_plausible_r = 0.9)
#' # corrected correlations that are too high, but not for a sample of 80:
#' R80 <- matrix(c(1, 0.72, 0.72, 1), 2, 2)
#' check_disattenuated_psd(R80, reliability = 0.7, decimals = 2,
#'                         reliability_decimals = 2, n = 80, items = 4)
#' # reliabilities on the diagonal, and a single-item variable without one:
#' R_alpha <- matrix(c(.81, .60, .20, .60, .74, .15, .20, .15, NA), 3, 3)
#' check_disattenuated_psd(R_alpha, reliability = "diagonal", decimals = 2,
#'                         reliability_decimals = 2)
#' # reliabilities not reported -> critical thresholds:
#' check_disattenuated_psd(R, reliability = NULL, decimals = 2, max_plausible_r = 0.9)
#' @seealso [disattenuate()], [check_corr_psd()]
#' @export
check_disattenuated_psd <- function(
  R,
  reliability = NULL,
  decimals = NULL,
  reliability_decimals = NULL,
  max_plausible_r = 1,
  plausible_floor = NULL,
  n = NULL,
  items = NULL,
  sampling_level = 0.01,
  rounding = c("nearest", "truncate", "floor", "ceiling")
) {
  rounding <- match.arg(rounding)
  tab <- .read_table(R)
  decimals <- .table_decimals(tab, decimals)
  uncorrected <- NULL
  if (identical(reliability, "diagonal")) {
    from <- .diagonal_reliability(tab$R)
    tab$R <- from$R
    reliability_decimals <- reliability_decimals %||% tab$diagonal_decimals
    reliability <- from$reliability
    uncorrected <- from$uncorrected
  }
  R <- unname(.validate_corr_maybe_na(tab$R))
  p <- nrow(R)
  .validate_reliability_precision(decimals, reliability, reliability_decimals, p)
  .validate_precision(decimals, NULL, rounding, p)
  if (!is.null(n)) {
    .validate_sampling_args(n, items, sampling_level, p)
  } else if (!is.null(items)) {
    stop("`items` is only used together with the sample size `n`.", call. = FALSE)
  }
  if (
    !is.numeric(max_plausible_r) ||
      length(max_plausible_r) != 1L ||
      max_plausible_r <= 0 ||
      max_plausible_r > 1
  ) {
    stop("`max_plausible_r` must be a single number in (0, 1].", call. = FALSE)
  }
  .report_input(tab$R, decimals, reliability, tab$text)
  if (!is.null(reliability)) {
    .warn_total(R, tab$vars)
  }
  box <- .reported_box(R, decimals, NULL, rounding)
  cutoff <- max_plausible_r

  observed <- .muffle_input_warnings(check_corr_psd(
    R, decimals = decimals, rounding = rounding
  ))$verdict
  thr <- .rho_thresholds(R, cutoff)
  thr$rho_inconsistent_box <- .rho_inconsistent_box(
    box,
    observed_inconsistent = identical(observed, "inconsistent")
  )

  common <- list(
    observed_verdict = observed,
    thresholds = thr,
    max_plausible_r = cutoff,
    decimals = decimals,
    reliability_decimals = reliability_decimals,
    rounding = rounding,
    plausible_floor = plausible_floor,
    p = p,
    R = R,
    vars = tab$vars
  )

  if (is.null(reliability)) {
    return(do.call(
      .new_disattenuation_check,
      c(
        list(
          mode = "critical",
          reliability = NULL,
          verdict = NA_character_,
          disattenuated = NULL,
          forward = NULL,
          sampling = NULL,
          headroom = NA_real_
        ),
        common
      )
    ))
  }

  rel <- .check_reliability(reliability, p)
  # Upper end of each reliability. `Inf` decimals have a step of 0: known exactly.
  step <- 10^(-reliability_decimals)
  rel_top <- pmin(rel + switch(rounding, nearest = step / 2, ceiling = 0, step), 1)
  iv <- .disattenuated_box(R, rel, box, rel_top)
  fwd <- .disatten_forward(iv, cutoff)
  sampling <- NULL
  if (
    !is.null(n) &&
      identical(fwd$verdict, "inconsistent") &&
      !identical(observed, "inconsistent")
  ) {
    sampling <- .sampling_check(
      box, rel_top, n, items %||% 2, sampling_level
    )
    if (sampling$explains) {
      fwd$verdict <- "within sampling error"
    }
  }
  reported_rho <- if (length(reliability) == 1L) reliability else NA_real_
  # headroom is measured against the box-sound boundary (falls back to the point
  # closed form only when the box bisection is unavailable)
  rho_anchor <- if (
    is.finite(thr$rho_inconsistent_box %||% NA_real_) &&
      (thr$rho_inconsistent_box %||% 0) > 0
  ) {
    thr$rho_inconsistent_box
  } else {
    thr$rho_inconsistent
  }
  headroom <- if (!is.na(reported_rho)) reported_rho - rho_anchor else NA_real_
  max_disattenuated <- max(abs(iv$center[upper.tri(iv$center)]), na.rm = TRUE)

  do.call(
    .new_disattenuation_check,
    c(
      list(
        mode = if (length(reliability) == 1L) "common" else "per_variable",
        reliability = reliability,
        verdict = fwd$verdict,
        disattenuated = iv$center,
        forward = fwd,
        sampling = sampling,
        headroom = headroom,
        max_disattenuated = max_disattenuated,
        reported_rho = reported_rho,
        uncorrected = uncorrected
      ),
      common
    )
  )
}
