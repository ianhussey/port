# -----------------------------------------------------------------------------
# Closed-form per-cell implied intervals (V3) and single-missing-cell imputation
# (V8), from van Tilburg & van Tilburg (2023).
#
# Freeing one entry X_ij and requiring the matrix PSD, with the OTHER cells held
# at their reported points and the complementary submatrix M_{-{i,j}} PSD, gives a
# closed-form interval. Taking the Schur complement onto the (i,j) block,
#   X_ij must satisfy  (X_ij - g)^2 <= (1 - alpha)(1 - beta),
# where, with A = M_{-{i,j}}^{-1} and c_i, c_j the two variables' correlations to
# the rest,  alpha = c_i' A c_i,  beta = c_j' A c_j,  g = c_i' A c_j. Hence
#   X_ij in [g - sqrt((1-alpha)(1-beta)), g + sqrt((1-alpha)(1-beta))] intersect [-1, 1].
# This is a fast, point-conditioned (partial-correlation) reading. It is NOT the
# same as the box-aware interval (component A), which lets the other cells roam
# their rounding boxes; that stays the rigorous localization path. Here the
# closed form supplements it and drives missing-cell imputation.
# -----------------------------------------------------------------------------

# Point-conditioned implied interval for cell (i,j); others at their reported
# values. Returns c(lo, hi), or NA endpoints when the complement is not usable
# (M_{-{i,j}} not PSD, or i/j already over-determined by the rest alone).
.implied_interval_points <- function(R, i, j) {
  p <- nrow(R)
  others <- setdiff(seq_len(p), c(i, j))
  if (length(others) == 0L) {
    return(c(lo = -1, hi = 1))
  } # p = 2
  M <- R[others, others, drop = FALSE]
  if (anyNA(M)) {
    return(c(lo = NA_real_, hi = NA_real_))
  } # another cell missing
  ci <- R[others, i]
  cj <- R[others, j]
  if (anyNA(ci) || anyNA(cj)) {
    return(c(lo = NA_real_, hi = NA_real_))
  }
  # The formula needs the complement M to be PSD: if it is not, no value of
  # X_ij gives a PSD matrix. (An indefinite M can still be inverted, and would
  # give a meaningless interval.) A singular PSD complement is handled with the
  # pseudo-inverse, provided c_i and c_j have no component in its null space.
  eg <- eigen(M, symmetric = TRUE)
  tol <- 1e-10 * max(eg$values, 1)
  if (min(eg$values) < -tol) {
    return(c(lo = NA_real_, hi = NA_real_))
  } # empty
  pos <- eg$values > tol
  zi <- as.numeric(crossprod(eg$vectors, ci))
  zj <- as.numeric(crossprod(eg$vectors, cj))
  if (any(abs(c(zi[!pos], zj[!pos])) > 1e-7)) {
    return(c(lo = NA_real_, hi = NA_real_))
  } # empty
  alpha <- sum(zi[pos]^2 / eg$values[pos])
  beta <- sum(zj[pos]^2 / eg$values[pos])
  g <- sum(zi[pos] * zj[pos] / eg$values[pos])
  if (1 - alpha < 0 || 1 - beta < 0) {
    return(c(lo = NA_real_, hi = NA_real_))
  } # empty
  rad <- sqrt((1 - alpha) * (1 - beta))
  c(lo = max(-1, g - rad), hi = min(1, g + rad))
}

# Validate with NA cells allowed only when there are any.
.validate_corr_maybe_na <- function(R) {
  if ((is.matrix(R) || is.data.frame(R)) && anyNA(R)) .validate_corr_na(R) else .validate_corr(R)
}

# Relaxed validation: like .validate_corr but permits NA off-diagonals.
.validate_corr_na <- function(R) {
  if (is.data.frame(R)) {
    R <- as.matrix(R)
  }
  if (!is.matrix(R) || !is.numeric(R)) {
    stop("`R` must be a numeric matrix.", call. = FALSE)
  }
  if (nrow(R) != ncol(R)) {
    stop("`R` must be square.", call. = FALSE)
  }
  if (nrow(R) < 2L) {
    stop("`R` must have at least 2 variables.", call. = FALSE)
  }
  if (any(is.nan(R)) || any(is.infinite(R))) {
    stop(
      "`R` contains NaN or infinite entries; use NA for unreported cells.",
      call. = FALSE
    )
  }
  d <- diag(R)
  if (anyNA(d) || any(abs(d - 1) > 1e-8)) {
    stop("Diagonal entries must equal 1 (and be non-missing).", .diagonal_hint(d),
      call. = FALSE)
  }
  # NA must be mirrored across the diagonal
  na_ok <- all(is.na(R) == is.na(t(R)))
  if (!na_ok) {
    stop("Missing (NA) entries must be symmetric.", call. = FALSE)
  }
  # Same symmetry rules as .validate_corr(): error on a large asymmetry,
  # symmetrize a small one (the box and the witness bound assume symmetry).
  asym <- max(abs(R - t(R)), na.rm = TRUE)
  if (is.finite(asym) && asym > 1e-4) {
    stop(
      sprintf(
        "`R` is not symmetric (max |R - t(R)| = %.3g > %.3g). %s",
        asym,
        1e-4,
        .triangles_message(R)
      ),
      call. = FALSE
    )
  }
  if (is.finite(asym) && asym > 1e-8) {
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
  diag(R) <- 1
  R
}

#' Implied interval for a correlation cell (and single-cell imputation)
#'
#' Compute the interval a correlation cell could occupy for the matrix to be a
#' valid (PSD) correlation matrix, given the other cells. Two uses:
#' interrogating a *reported* cell (how far outside its rounding box it would
#' have to move), and imputing a genuinely *missing* (`NA`) cell (the interval it
#' must have occupied -- van Tilburg & van Tilburg 2023, Use 3).
#'
#' @param R A correlation table, as numbers or text, as for [check_corr_psd()]. Up to one
#'   off-diagonal entry per interrogated cell may be `NA` (missing); all other
#'   off-diagonals must be finite.
#' @param cells Optional 2-column matrix (or length-2 vector) of `(i, j)` cells
#'   to interrogate, by position or by variable name. Defaults to the `NA` off-diagonal cell(s) if any.
#' @param decimals,delta Rounding precision, one number or a matrix with one per
#'   cell (as in [check_corr_psd()]), one of which is required
#'   unless `R` is text. Used for the `required_edit` of reported cells and for the
#'   box path.
#' @param hold `"box"` (default) lets the other cells take any value that rounds
#'   to the reported one. `"points"` holds them at their reported values: a fast
#'   closed form and the cleanest partial-correlation reading, but the reported
#'   values are treated as exact. A valid table is often not PSD as printed (for
#'   example when it contains a composite and its parts), and `"points"` then
#'   returns `"empty"` or a needless correction. Use it only for exact values.
#' @param verify Passed to the box oracle when `hold = "box"`.
#' @param rounding The rule that produced the reported values, as in
#'   [check_corr_psd()].
#'
#' @return A [tibble][tibble::tibble] with columns `i`, `j`, `reported`, `lo`,
#'   `hi`, `box_lo` and `box_hi` (the values that round to the reported one),
#'   `required_edit` (signed distance from that range to `[lo, hi]`; these three
#'   are `NA` for missing cells), `hold`, and `status`: `"feasible"`; `"empty"` when
#'   no value of the cell makes the matrix PSD given the other cells (for example
#'   because they are inconsistent among themselves); or `"undecided"` when the
#'   search settled neither (only with `hold = "box"`, within
#'   numerical resolution of the boundary; rare). `var_i` and `var_j` are the
#'   variable names, `NA` for a table without names.
#' @examples
#' R <- matrix(c(1, 0.5, 0.5, 0.82,
#'               0.5, 1, 0.5, 0.82,
#'               0.5, 0.5, 1, 0.82,
#'               0.82, 0.82, 0.82, 1), 4, 4)
#' R[1, 4] <- R[4, 1] <- NA           # pretend this correlation was unreported
#' implied_interval(R, decimals = 2)
#' @seealso [localize_psd_fault()]
#' @export
implied_interval <- function(
  R,
  cells = NULL,
  decimals = NULL,
  delta = NULL,
  hold = c("box", "points"),
  verify = TRUE,
  rounding = c("nearest", "truncate", "floor", "ceiling")
) {
  hold <- match.arg(hold)
  rounding <- match.arg(rounding)
  tab <- .read_table(R)
  R <- unname(.validate_corr_na(tab$R))
  decimals <- .table_decimals(tab, decimals, delta)
  p <- nrow(R)
  .validate_precision(decimals, delta, rounding, p)
  .report_input(tab$R, if (is.null(delta)) decimals, text = tab$text)
  cells <- .match_cells(cells, tab$R)
  box <- .table_box(R, decimals, delta, rounding)

  if (is.null(cells)) {
    na_idx <- which(is.na(R) & upper.tri(R), arr.ind = TRUE)
    if (nrow(na_idx) == 0L) {
      stop(
        "No missing (NA) cells found; supply `cells` to interrogate ",
        "reported entries.",
        call. = FALSE
      )
    }
    cells <- na_idx
  }
  if (is.null(dim(cells))) {
    cells <- matrix(cells, nrow = 1)
  }
  if (ncol(cells) != 2L || anyNA(cells) || any(cells < 1L | cells > p)) {
    stop(
      sprintf(
        "`cells` must be a length-2 vector or a 2-column matrix of (i, j) pairs with indices in 1..%d.",
        p
      ),
      call. = FALSE
    )
  }
  storage.mode(cells) <- "integer"

  rows <- vector("list", nrow(cells))
  for (r in seq_len(nrow(cells))) {
    i <- cells[r, 1]
    j <- cells[r, 2]
    if (i == j) {
      stop("Cells must be off-diagonal.", call. = FALSE)
    }
    # every other off-diagonal must be finite for this interrogation
    Rtest <- R
    Rtest[i, j] <- Rtest[j, i] <- 0
    if (anyNA(Rtest)) {
      stop(
        sprintf(
          "Interrogating cell %s requires all other cells to be ",
          .cell_label(cbind(i, j), tab$vars)
        ),
        "non-missing.",
        call. = FALSE
      )
    }
    reported <- R[i, j]
    undecided <- FALSE
    if (identical(hold, "points")) {
      iv <- .implied_interval_points(R, i, j)
    } else {
      fb <- .cell_free_box(box, i, j)
      fo <- .box_status(fb$lo, fb$hi, fb$off, verify = verify)
      if (identical(fo$status, "feasible")) {
        lo_ij <- .cell_endpoint(box, i, j, -1, fo$X, verify)
        hi_ij <- .cell_endpoint(box, i, j, 1, fo$X, verify)
        iv <- c(lo = lo_ij, hi = hi_ij)
      } else {
        iv <- c(lo = NA_real_, hi = NA_real_)
        undecided <- !identical(fo$status, "infeasible")
      }
    }
    status <- if (undecided) {
      "undecided"
    } else if (any(is.na(iv))) {
      "empty"
    } else {
      "feasible"
    }
    if (is.na(reported)) {
      edit <- NA_real_ # imputation
    } else {
      edit <- if (status == "feasible") {
        .signed_gap(box$lo_raw[i, j], box$hi_raw[i, j], iv["lo"], iv["hi"])
      } else {
        NA_real_
      }
    }
    rows[[r]] <- data.frame(
      i = i,
      j = j,
      reported = reported,
      lo = unname(iv["lo"]),
      hi = unname(iv["hi"]),
      box_lo = if (is.na(reported)) NA_real_ else box$lo_raw[i, j],
      box_hi = if (is.na(reported)) NA_real_ else box$hi_raw[i, j],
      required_edit = unname(edit),
      hold = hold,
      status = status,
      var_i = .var_names(i, tab$vars),
      var_j = .var_names(j, tab$vars),
      stringsAsFactors = FALSE
    )
  }
  tibble::as_tibble(do.call(rbind, rows))
}
