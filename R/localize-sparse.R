# -----------------------------------------------------------------------------
# Component D: sparse minimal-cardinality correction + severity (all POCS-based).
#
# The spec's D1/D2/D3 are convex programs over box-excess; we realize their
# INTENT with the feasibility oracle instead of an SDP solver:
#   * sparse_support (D1, "minimal-cardinality correction"): the smallest set of
#     cells whose freeing beyond their boxes restores feasibility: a search over
#     cell sets of growing size, screened by the witnesses of the sets already
#     refuted. Its cardinality-1 pass is exactly component A's sole-culprit test,
#     so A and D1 stay consistent. Every feasibility fact in it is rigorously
#     certified (Rump-verified restoring matrix).
#   * severity_max (D2, min-max box-excess): the smallest UNIFORM box-widening
#     eps that makes the box feasible -- located exactly by bisection. This is
#     "the largest single edit required, minimized over corrections".
#   * severity_frob (D3, total mass): an achievable total beyond-rounding
#     movement, from the nearest PSD correlation matrix; an upper bound on the
#     true minimum, reported as such.
# -----------------------------------------------------------------------------

# Nearest-correlation-matrix by alternating PSD / unit-diagonal projection
# (Higham-style, simple variant). Used only to report an achievable Frobenius
# severity; not on any rigorous path.
# Completion of NA cells for the point-based heuristics: alternate between the
# PSD cone and the set with the reported cells fixed (NA cells in [-1, 1]).
.complete_na <- function(R, max_iter = 500L, tol = 1e-10) {
  miss <- is.na(R)
  X <- R
  X[miss] <- 0
  for (k in seq_len(max_iter)) {
    Y <- .proj_psd_margin(X, 0)
    Y[!miss] <- R[!miss]
    Y[miss] <- pmin(pmax(Y[miss], -1), 1)
    Y <- (Y + t(Y)) / 2
    diag(Y) <- 1
    if (max(abs(Y - X)) < tol) {
      X <- Y
      break
    }
    X <- Y
  }
  X
}

.nearcorr <- function(R, max_iter = 500L, tol = 1e-10) {
  X <- R
  off <- upper.tri(R) | lower.tri(R)
  for (k in seq_len(max_iter)) {
    Y <- .proj_psd_margin(X, 0)
    Y[off] <- pmin(pmax(Y[off], -1), 1)
    diag(Y) <- 1
    if (max(abs(Y - X)) < tol) {
      X <- Y
      break
    }
    X <- Y
  }
  X
}

# excess_ij(X) = distance of X_ij from the rounding interval [R_ij +/- delta]
# (0 for NA cells, which are free).
.excess_offdiag <- function(X, R, delta) {
  p <- nrow(R)
  idx <- which(upper.tri(R), arr.ind = TRUE)
  ex <- numeric(nrow(idx))
  for (r in seq_len(nrow(idx))) {
    i <- idx[r, 1]
    j <- idx[r, 2]
    ex[r] <- if (is.na(R[i, j])) 0 else
      max(0, X[i, j] - (R[i, j] + delta), (R[i, j] - delta) - X[i, j])
  }
  list(idx = idx, excess = ex)
}

# severity_frob (D3): achievable total beyond-rounding mass (Frobenius).
.severity_frob <- function(R, delta, R_pt = R) {
  Xnc <- .nearcorr(R_pt)
  ex <- .excess_offdiag(Xnc, R, delta)$excess
  sqrt(sum(ex^2))
}

# severity_max (D2): smallest uniform box-widening eps giving feasibility.
# A widening counts as infeasible only when inconsistency is certified, so the
# result never exceeds the truth because a search failed: a box that
# check_corr_psd() does not call inconsistent gets eps = 0. Missing (NA) cells
# are free in [-1, 1] at every eps.
.severity_max <- function(R, delta, verify = TRUE, tol = 1e-6, max_it = 40L) {
  p <- nrow(R)
  off <- upper.tri(R) | lower.tri(R)
  miss <- off & is.na(R)
  feas <- function(eps) {
    lo <- matrix(0, p, p)
    hi <- matrix(0, p, p)
    lo[off] <- pmax(R[off] - delta - eps, -1)
    hi[off] <- pmin(R[off] + delta + eps, 1)
    lo[miss] <- -1
    hi[miss] <- 1
    !identical(.box_feasible(lo, hi, off, verify = verify)$status, "infeasible")
  }
  if (feas(0)) {
    return(0)
  }
  lo_e <- 0
  hi_e <- 2 # eps = 2 makes every box [-1,1]
  for (it in seq_len(max_it)) {
    if (hi_e - lo_e < tol) {
      break
    }
    m <- (lo_e + hi_e) / 2
    if (feas(m)) hi_e <- m else lo_e <- m
  }
  hi_e
}

# best achievable lambda_min over the box (search-based, POCS): the largest
# margin mu for which the box intersects { X : X - mu I is PSD }. Reported as a
# secondary, less-intuitive severity.
.best_lambda_min <- function(R, delta, tol = 1e-6, max_it = 40L) {
  p <- nrow(R)
  bnd <- .box_bounds(R, delta)
  lo <- bnd$lo
  hi <- bnd$hi
  off <- bnd$off
  feas_margin <- function(mu) {
    start <- matrix(0, p, p)
    start[off] <- (lo[off] + hi[off]) / 2
    diag(start) <- 1
    X <- .proj_box(start, lo, hi, off)
    for (k in seq_len(1000L)) {
      Xn <- .proj_box(.proj_psd_margin(X, mu), lo, hi, off)
      if (max(abs(Xn - X)) < 1e-12) {
        X <- Xn
        break
      }
      X <- Xn
    }
    max(abs(.proj_psd_margin(X, mu) - X)) < 1e-7
  }
  lo_m <- -1
  hi_m <- 0 # feasible for very negative mu
  for (it in seq_len(max_it)) {
    if (hi_m - lo_m < tol) {
      break
    }
    m <- (lo_m + hi_m) / 2
    if (feas_margin(m)) lo_m <- m else hi_m <- m
  }
  lo_m
}

# The box with the given cells freed to [-1, 1].
.free_set_box <- function(bnd, cells) {
  lo <- bnd$lo
  hi <- bnd$hi
  for (r in seq_len(nrow(cells))) {
    i <- cells[r, 1]
    j <- cells[r, 2]
    lo[i, j] <- lo[j, i] <- -1
    hi[i, j] <- hi[j, i] <- 1
  }
  list(lo = lo, hi = hi, off = bnd$off)
}

# Per-cell gains of a witness. If Z = W W' refutes the box (max <Z, X> = B < 0),
# freeing cell c to [-1, 1] raises that maximum by gain_c >= 0. A set S can
# therefore restore feasibility only if sum_{c in S} gain_c >= -B. Each
# refutation thus rules out many candidate sets at once.
.witness_gains <- function(bnd, allcells, witness) {
  W <- as.matrix(witness)
  Z <- W %*% t(W)
  best <- pmax(bnd$lo * Z, bnd$hi * Z)
  gain <- 2 * (abs(Z) - best)[allcells]
  need <- -(sum(diag(Z)) + sum(best[bnd$off]))
  list(gain = pmax(gain, 0), need = need)
}

# Sparse minimal-cardinality support. `sole_cells` is a matrix of the cells whose
# singleton freeing already restores (from component A). Returns list(cells,
# magnitudes, cardinality, minimal) or NULL if no set of size <= sparse_k was
# found to restore. `minimal` is TRUE when every smaller set of two
# or more cells was refuted.
#
# Candidate sets of size 2, 3, ... are enumerated and screened against a growing
# pool of witnesses (.witness_gains()); only sets that no witness rules out go to
# the feasibility oracle, and each refuted one adds its own witness. For small
# tables every restoring set is scored and the one with the least movement is
# returned; for larger ones the search stops after `max_restoring` restoring sets
# or `max_calls` oracle calls per size.
.sparse_support <- function(
  R,
  delta,
  sole_cells,
  sole_edits,
  verify = TRUE,
  sparse_k = 3L,
  max_cells_exhaustive = 15L,
  max_restoring = 5L,
  max_calls = 200L,
  max_sets = 2e5
) {
  bnd <- .box_bounds(R, delta)
  allcells <- which(upper.tri(R) & !is.na(R), arr.ind = TRUE) # NA cells are already free
  m <- nrow(allcells)

  movement <- function(cells, X) {
    x <- X[cells]
    r <- R[cells]
    pmax(0, x - (r + delta), (r - delta) - x)
  }

  # Cardinality 1: use the sole culprits found in A (avoid recomputation).
  if (nrow(sole_cells) > 0L) {
    best_r <- which.min(abs(sole_edits))
    return(list(
      cells = sole_cells[best_r, , drop = FALSE],
      magnitudes = abs(sole_edits[best_r]),
      cardinality = 1L,
      minimal = TRUE
    ))
  }
  if (sparse_k < 2L) {
    return(NULL)
  }

  if (m <= max_cells_exhaustive) {
    max_restoring <- Inf
    max_calls <- Inf
  }
  first <- .box_inconsistent(bnd$lo, bnd$hi, bnd$off)
  pool <- list(.witness_gains(bnd, allcells, first$witness))
  minimal <- TRUE

  for (kk in 2:sparse_k) {
    if (kk > m) {
      break
    }
    # Cells to combine: all, or those with the largest gain if there would be
    # too many sets.
    use <- seq_len(m)
    if (choose(m, kk) > max_sets) {
      n_use <- m
      while (choose(n_use, kk) > max_sets) n_use <- n_use - 1L
      total <- Reduce(`+`, lapply(pool, function(w) w$gain / max(w$need, 1e-12)))
      use <- sort(order(total, decreasing = TRUE)[seq_len(n_use)])
      minimal <- FALSE
    }
    sets <- matrix(use[utils::combn(length(use), kk)], nrow = kk)
    set_gain <- function(w, sets) colSums(matrix(w$gain[sets], nrow = kk))
    # A small relative tolerance keeps borderline sets in the running.
    viable <- function(w, sets) set_gain(w, sets) >= w$need * (1 - 1e-6)
    for (w in pool) {
      sets <- sets[, viable(w, sets), drop = FALSE]
    }
    # Most promising first: gain relative to what the first witness needs.
    sets <- sets[, order(set_gain(pool[[1L]], sets), decreasing = TRUE), drop = FALSE]

    best <- NULL
    n_restoring <- 0L
    n_calls <- 0L
    while (ncol(sets) > 0L) {
      if (n_calls >= max_calls) {
        minimal <- FALSE
        break
      }
      cells <- allcells[sets[, 1L], , drop = FALSE]
      sets <- sets[, -1L, drop = FALSE]
      b <- .free_set_box(bnd, cells)
      fo <- .box_feasible(b$lo, b$hi, b$off, verify = verify)
      n_calls <- n_calls + 1L
      if (identical(fo$status, "feasible")) {
        mv <- movement(cells, fo$X)
        if (is.null(best) || sum(mv) < sum(best$magnitudes)) {
          best <- list(cells = cells, magnitudes = mv, cardinality = as.integer(kk))
        }
        n_restoring <- n_restoring + 1L
        if (n_restoring >= max_restoring) break
      } else if (identical(fo$status, "infeasible")) {
        wit <- fo$witness
        if (is.null(wit)) wit <- fo$witness_matrix
        w <- .witness_gains(bnd, allcells, wit)
        pool[[length(pool) + 1L]] <- w
        sets <- sets[, viable(w, sets), drop = FALSE]
      } else {
        minimal <- FALSE
      }
    }
    if (!is.null(best)) {
      best$minimal <- minimal
      return(best)
    }
  }
  NULL
}
