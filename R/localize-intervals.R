# -----------------------------------------------------------------------------
# Component A: per-cell implied interval + single-cell sufficiency (box-aware).
#
# For each off-diagonal (i,j): FREE that cell to [-1, 1], hold all OTHER
# off-diagonals to their rounding boxes, diag = 1, and compute the interval of
# X_ij for which some in-box setting of the others makes X PSD:
#     [lo_ij, hi_ij] = { x : exists in-box others with X_ij = x and X PSD }.
# The box+PSD feasible set is convex, so its projection onto axis (i,j) is this
# interval; we locate its endpoints by bisection on the feasibility oracle.
#   * Empty   -> freeing (i,j) alone cannot restore PSD; (i,j) is not a sole culprit.
#   * Nonempty-> (i,j) is a sole-culprit candidate. required_edit is the signed
#     distance from the cell's rounding box to [lo_ij, hi_ij].
#
# Rigor: "empty" is certified by the sound box witness; "nonempty" exhibits a
# Rump-verified matrix. Endpoints are converged from the certified-feasible side,
# so [lo_ij, hi_ij] is a (slightly conservative) subset of the true interval and
# required_edit is never understated.
#
# Note: for an inconsistent-given-rounding matrix, no cell's rounding box can
# overlap its own feasible interval (an overlap would exhibit a fully in-box PSD
# matrix), so every sole-culprit cell has a strictly non-zero required_edit.
# -----------------------------------------------------------------------------

.cell_free_box <- function(bnd, i, j) {
  lo <- bnd$lo
  hi <- bnd$hi
  lo[i, j] <- lo[j, i] <- -1
  hi[i, j] <- hi[j, i] <- 1
  list(lo = lo, hi = hi, off = bnd$off)
}

.cell_pin_box <- function(bnd, i, j, x) {
  lo <- bnd$lo
  hi <- bnd$hi
  lo[i, j] <- lo[j, i] <- x
  hi[i, j] <- hi[j, i] <- x
  list(lo = lo, hi = hi, off = bnd$off)
}

# Feasibility test for the many boxes the localizer looks at: the interior-point
# solver of interior-point.R settles nearly all of them, and .box_feasible() the
# rest. In larger tables a short .quick_margin() comes first: it settles the clear
# cases at a fraction of the cost, but wastes time where the solver is fast. All
# certify their answers in the same way.
.box_status <- function(lo, hi, off, verify = TRUE) {
  # Pinned at +-1: no positive definite matrix fits, so leave these to
  # .box_feasible(), which merges the variables first.
  if (nrow(.pinned_cells(lo, hi)) == 0L) {
    if (nrow(lo) > .quick_from_p) {
      fo <- .quick_margin(lo, hi, off, max_iter = 50L)
      if (!identical(fo$status, "undecided")) {
        return(fo)
      }
    }
    fo <- .ipm_margin(lo, hi, off)
    if (!identical(fo$status, "undecided")) {
      return(fo)
    }
  }
  .box_feasible(lo, hi, off, verify = verify)
}

.quick_from_p <- 25L

.feasible_status_at <- function(bnd, i, j, x, verify) {
  b <- .cell_pin_box(bnd, i, j, x)
  .box_status(b$lo, b$hi, b$off, verify = verify)$status
}

# Boundary of the feasible interval of cell (i, j) on the side of `end` (-1 or
# 1), given a feasible matrix `X_feas` in the box with cell (i, j) freed. Solved
# directly by .ipm_endpoint(); by bisection if that fails, for example when
# only singular matrices fit. Returns a certified-feasible value (undecided counts
# as infeasible, so the interval stays a subset of the true one).
.cell_endpoint <- function(bnd, i, j, end, X_feas, verify, tol = 1e-6) {
  free <- .cell_free_box(bnd, i, j)
  x_feas <- .ipm_endpoint(free$lo, free$hi, free$off, i, j, end, X_feas, tol)
  # The solver stays strictly inside [-1, 1]; the end itself may be possible too.
  if (is.null(x_feas) || abs(x_feas - end) < 2 * tol) {
    if (identical(.feasible_status_at(bnd, i, j, end, verify), "feasible")) {
      return(end)
    }
  }
  if (!is.null(x_feas)) {
    return(x_feas)
  }
  x_feas <- X_feas[i, j]
  x_infeas <- end
  for (it in seq_len(40L)) {
    if (abs(x_feas - x_infeas) < tol) {
      break
    }
    x <- (x_infeas + x_feas) / 2
    if (identical(.feasible_status_at(bnd, i, j, x, verify), "feasible")) {
      x_feas <- x
    } else {
      x_infeas <- x
    }
  }
  x_feas
}

# Signed distance from box [box_lo, box_hi] to interval [lo, hi] (0 if overlap;
# positive if the interval lies above the box, negative if below).
.signed_gap <- function(box_lo, box_hi, lo, hi) {
  if (lo > box_hi) {
    return(lo - box_hi)
  }
  if (hi < box_lo) {
    return(hi - box_lo)
  }
  0
}

# Compute per-cell intervals for every off-diagonal. Returns a list of per-cell
# records; sole-culprit cells have empty = FALSE and an interval + required_edit.
.cell_intervals <- function(R, box, verify = TRUE) {
  cells <- which(upper.tri(R) & !is.na(R), arr.ind = TRUE) # NA cells are already free
  out <- vector("list", nrow(cells))
  pool <- list() # witnesses of the cells refuted so far
  for (r in seq_len(nrow(cells))) {
    i <- cells[r, 1]
    j <- cells[r, 2]
    fb <- .cell_free_box(box, i, j)
    # A witness that refuted another freed cell often refutes this one too.
    known <- FALSE
    for (W in pool) {
      if (.matrix_witness_bound(fb$lo, fb$hi, fb$off, W)$B_upper < 0) {
        known <- TRUE
        break
      }
    }
    if (known) {
      out[[r]] <- list(i = i, j = j, empty = TRUE, sole = FALSE, certified = TRUE)
      next
    }
    fo <- .box_status(fb$lo, fb$hi, fb$off, verify = verify)
    if (identical(fo$status, "infeasible")) {
      pool[[length(pool) + 1L]] <- as.matrix(fo$witness %||% fo$witness_matrix)
    }

    if (identical(fo$status, "infeasible")) {
      out[[r]] <- list(
        i = i,
        j = j,
        empty = TRUE,
        sole = FALSE,
        certified = fo$certified
      )
      next
    }
    if (identical(fo$status, "undecided")) {
      out[[r]] <- list(i = i, j = j, empty = NA, sole = NA, undecided = TRUE)
      next
    }

    # Feasible: the interval is nonempty. Locate its endpoints.
    lo_ij <- .cell_endpoint(box, i, j, -1, fo$X, verify)
    hi_ij <- .cell_endpoint(box, i, j, 1, fo$X, verify)

    edit <- .signed_gap(box$lo_raw[i, j], box$hi_raw[i, j], lo_ij, hi_ij)
    implied <- min(max(R[i, j], lo_ij), hi_ij)
    out[[r]] <- list(
      i = i,
      j = j,
      empty = FALSE,
      sole = TRUE,
      lo = lo_ij,
      hi = hi_ij,
      required_edit = edit,
      implied = implied,
      reported = R[i, j],
      witness_matrix = fo$X,
      certified = fo$certified
    )
  }
  out
}
