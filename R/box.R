# -----------------------------------------------------------------------------
# Generalized rounding-box infrastructure for fault localization.
#
# The base package works with a uniform box (centre R, half-width delta). The
# localization layer needs *heterogeneous* boxes: some cells freed to [-1, 1],
# some pinned to a value, others held to their rounding interval. Everything
# below accepts explicit per-cell bounds `lo`, `hi` (p x p matrices, diagonal
# ignored) plus the off-diagonal mask `off`.
#
# Two kinds of claim, two kinds of evidence (mirroring the base package):
#   * feasibility ("an in-box PSD matrix exists") is an EXISTENCE claim, proven
#     by exhibiting a Rump-verified matrix (found by POCS);
#   * infeasibility ("no in-box matrix is PSD") is proven by a sound witness
#     vector (.witness_box_bound()) or matrix (.matrix_witness_bound()), never by
#     a solver status.
# POCS is only ever a search; the certificates are witness + Rump.
# -----------------------------------------------------------------------------

# Build the reported-value box for the general front door: per-cell decimals or
# delta (scalar or p x p matrix), a rounding rule, and NA cells freed to [-1,1].
# Interval per reported value r at width w = 10^(-d):
#   nearest : [r - w/2, r + w/2]        (error of round-half at most w/2)
#   floor   : [r, r + w]
#   ceiling : [r - w, r]
#   truncate: toward zero -- r >= 0 gives [r, r + w]; r < 0 gives [r - w, r];
#             r == 0 gives [-w, w] (either sign truncates to zero).
# Open interval ends are closed (a sound superset). Returns raw (unclipped) and
# clipped bounds, the NA mask, per-cell emptiness (raw interval entirely outside
# [-1, 1]), and the maximum half-width (used for tau and reporting).
.reported_box <- function(R, decimals, delta, rounding) {
  p <- nrow(R)
  off <- upper.tri(R) | lower.tri(R)
  na_mask <- is.na(R) & off

  if (!is.null(delta)) {
    dmat <- if (is.matrix(delta)) delta else matrix(delta, p, p)
    lo_raw <- R - dmat
    hi_raw <- R + dmat
  } else {
    dec <- if (is.matrix(decimals)) decimals else matrix(decimals, p, p)
    w <- 10^(-dec)
    if (identical(rounding, "nearest")) {
      lo_raw <- R - w / 2
      hi_raw <- R + w / 2
    } else if (identical(rounding, "floor")) {
      lo_raw <- R
      hi_raw <- R + w
    } else if (identical(rounding, "ceiling")) {
      lo_raw <- R - w
      hi_raw <- R
    } else {
      # truncate (toward zero)
      lo_raw <- ifelse(R > 0, R, R - w)
      hi_raw <- ifelse(R < 0, R, R + w)
    }
  }
  lo_raw[na_mask] <- -1
  hi_raw[na_mask] <- 1

  empty <- off & !na_mask & (lo_raw > 1 | hi_raw < -1)
  lo <- pmax(lo_raw, -1)
  hi <- pmin(hi_raw, 1)
  diag(lo) <- 1
  diag(hi) <- 1
  # reporting half-width: over the REPORTED cells (freed NA cells excluded)
  reported <- off & !na_mask
  half_max <- if (any(reported)) max((hi_raw - lo_raw)[reported]) / 2 else 1

  list(
    lo = lo,
    hi = hi,
    lo_raw = lo_raw,
    hi_raw = hi_raw,
    off = off,
    na_mask = na_mask,
    empty = empty,
    half_max = half_max
  )
}

# The box of a table as the localizer, inconsistent_triples() and
# implied_interval() use it: .reported_box() plus the rounding rule and `delta`,
# half the rounding step. If the cells differ in precision, `mixed` is TRUE and
# `delta` is the largest step among the reported cells, a summary only. For nearest
# rounding and one precision `delta` is the half-width of every interval. Under the other rules it is not an offset
# from the reported value (a truncated .50 means [.50, .51]): use the bounds.
.table_box <- function(R, decimals = NULL, delta = NULL, rounding = "nearest") {
  half_step <- .half_step(decimals, delta, rounding, nrow(R))
  if (is.matrix(half_step)) {
    steps <- half_step[upper.tri(R) & !is.na(R)]
    half_step <- if (length(steps)) max(steps) else 0
    mixed <- length(unique(steps)) > 1L
  } else {
    mixed <- FALSE
  }
  # Without names, so that values taken from the box carry none either.
  box <- .reported_box(unname(R), decimals, delta, rounding)
  box$rounding <- rounding
  box$delta <- half_step
  box$mixed <- mixed
  box
}

# The same box without variable k.
.drop_variable <- function(box, k) {
  for (nm in c("lo", "hi", "lo_raw", "hi_raw", "off", "na_mask", "empty")) {
    box[[nm]] <- box[[nm]][-k, -k, drop = FALSE]
  }
  box
}

# Off-diagonal bounds of the rounding box around R. `delta` is one number or a
# matrix with one per cell.
.box_bounds <- function(R, delta) {
  p <- nrow(R)
  off <- upper.tri(R) | lower.tri(R)
  lo <- matrix(0, p, p)
  hi <- matrix(0, p, p)
  lo[off] <- pmax((R - delta)[off], -1)
  hi[off] <- pmin((R + delta)[off], 1)
  # Missing (NA) cells are unreported: free in [-1, 1].
  miss <- off & is.na(R)
  lo[miss] <- -1
  hi[miss] <- 1
  list(lo = lo, hi = hi, off = off)
}

# Is X inside the (heterogeneous) box? Unit diagonal, off-diagonals in [lo, hi].
.in_box_generic <- function(X, lo, hi, off, tol = 0) {
  if (any(abs(diag(X) - 1) > tol)) {
    return(FALSE)
  }
  x <- X[off]
  all(x >= lo[off] - tol & x <= hi[off] + tol)
}

# Cells whose interval is the single value +1 or -1 ("pinned"), as rows of a
# (row, col) matrix over the upper triangle. An interval within `tol` of such a
# point counts: its computed ends can be a few ulps off, e.g. [-1, -1 + 1e-16]
# for -1.001 under floor rounding. The default, 4u, is the error of a computed
# box edge (see R/verify.R). A decimal end other than +-1 with at most 15
# decimal places is at least 1e-15 - 4u > 4u from +-1, so for such input a cell
# counts as pinned only if it really is. A larger tolerance would let the merge
# force X_ij = +-1 in a cell whose box excludes it.
.pinned_cells <- function(lo, hi, tol = .pin_tol()) {
  which(
    upper.tri(lo) & abs(hi - lo) <= tol & abs(abs(lo) - 1) <= tol,
    arr.ind = TRUE
  )
}

.pin_tol <- function() 4 * .unit_roundoff()

# Merge variables whose correlation is pinned at s = +-1. If X is PSD with
# X_ii = X_jj = 1 and X_ij = s, then (e_i - s e_j)' X (e_i - s e_j) = 0, so
# X e_i = s X e_j: in every PSD matrix in the box, variable j is variable i up
# to sign. Each class of such variables becomes one variable whose box row is
# the intersection of its members' sign-adjusted rows. With P the p x g matrix
# that has P[i, class(i)] = sign(i), the in-box PSD matrices are exactly the
# matrices P Y P' with Y PSD in the merged box: any such Y gives one, and every
# in-box PSD X is of that form. Returns NULL if no cell is pinned,
# list(P = NULL) if the pinned cells contradict each other or the merged
# intervals are empty (then no in-box PSD matrix exists; the witness search,
# not this function, is left to prove it), and otherwise list(lo, hi, off, P).
.pinned_merge <- function(lo, hi, off, tol = .pin_tol()) {
  pin <- .pinned_cells(lo, hi, tol)
  if (nrow(pin) == 0L) {
    return(NULL)
  }
  p <- nrow(lo)
  parent <- seq_len(p)
  sgn <- rep(1, p) # sign of each variable relative to its parent
  find <- function(i) {
    s <- 1
    while (parent[i] != i) {
      s <- s * sgn[i]
      i <- parent[i]
    }
    c(i, s)
  }
  for (r in seq_len(nrow(pin))) {
    a <- find(pin[r, 1])
    b <- find(pin[r, 2])
    s <- sign(lo[pin[r, 1], pin[r, 2]])
    if (a[1] != b[1]) {
      parent[b[1]] <- a[1]
      sgn[b[1]] <- a[2] * b[2] * s
    }
  }
  cls <- t(vapply(seq_len(p), find, numeric(2)))
  reps <- sort(unique(cls[, 1]))
  g <- length(reps)
  P <- matrix(0, p, g)
  P[cbind(seq_len(p), match(cls[, 1], reps))] <- cls[, 2]

  L <- matrix(-1, g, g)
  H <- matrix(1, g, g)
  for (i in seq_len(p - 1L)) {
    for (j in (i + 1L):p) {
      a <- match(cls[i, 1], reps)
      b <- match(cls[j, 1], reps)
      s <- cls[i, 2] * cls[j, 2]
      if (a == b) {
        # X_ij is forced to s; the cell's interval must allow it.
        if (s < lo[i, j] - tol || s > hi[i, j] + tol) {
          return(list(P = NULL))
        }
        next
      }
      iv <- sort(s * c(lo[i, j], hi[i, j]))
      L[a, b] <- L[b, a] <- max(L[a, b], iv[1])
      H[a, b] <- H[b, a] <- min(H[a, b], iv[2])
    }
  }
  diag(L) <- 1
  diag(H) <- 1
  if (any(L > H)) {
    return(list(P = NULL))
  }
  list(lo = L, hi = H, off = upper.tri(L) | lower.tri(L), P = P)
}

# POCS search for an in-box PSD matrix in a heterogeneous box. Returns a
# Rump-verified in-box matrix (list with X, mu) or NULL. NULL means "not found",
# NOT "infeasible"; infeasibility must be established by .box_inconsistent().
#
# A box with a cell pinned at +-1 holds no positive definite matrix, which the
# Rump test needs, so such boxes are first reduced by .pinned_merge(). The
# search then runs on the merged box (recursively, as merging can pin further
# cells) and the result is expanded as X = P Y P'. That product is exact: each
# entry of X is +-1 times one entry of Y. Y is Rump-verified PSD, so X is
# exactly PSD, though singular; the result then also carries `merged`, the
# number of merged variables.
.pocs_feasible <- function(
  lo,
  hi,
  off,
  mus = c(1e-2, 1e-3, 1e-4, 1e-6),
  max_iter = 1000L,
  tol = 1e-13
) {
  m <- .pinned_merge(lo, hi, off)
  if (!is.null(m)) {
    if (is.null(m$P)) {
      return(NULL)
    }
    g <- ncol(m$P)
    hit <- if (g == 1L) {
      list(X = matrix(1, 1, 1), mu = NA_real_)
    } else {
      .pocs_feasible(m$lo, m$hi, m$off, mus, max_iter, tol)
    }
    if (is.null(hit)) {
      return(NULL)
    }
    X <- m$P %*% hit$X %*% t(m$P)
    # Defensive: X is in the box by construction, up to the pinned cells'
    # tolerance (a few ulps of computed edge error).
    if (!.in_box_generic(X, lo, hi, off, tol = .pin_tol())) {
      return(NULL)
    }
    return(list(X = X, mu = hit$mu, merged = hit$merged %||% g))
  }

  p <- nrow(lo)
  start <- matrix(0, p, p)
  start[off] <- (lo[off] + hi[off]) / 2
  diag(start) <- 1
  for (mu in mus) {
    X <- .proj_box(start, lo, hi, off)
    for (k in seq_len(max_iter)) {
      Xn <- .proj_box(.proj_psd_margin(X, mu), lo, hi, off)
      change <- max(abs(Xn - X))
      X <- Xn
      if (change < tol) break
    }
    if (.in_box_generic(X, lo, hi, off) && .verify_psd(X)) {
      return(list(X = X, mu = mu))
    }
  }
  NULL
}

# Sound upper bound on max_{X in box} v'Xv for a heterogeneous box (diag = 1).
# For each off-diagonal pair the box-optimal entry is hi_st when v_s v_t >= 0
# and lo_st otherwise. If B_upper < 0 then no in-box matrix is PSD along v.
# A rigorous a-priori forward-error slack is added (Higham gamma bounds), so the
# verdict is floating-point-safe (same model as the base witness bound).
.witness_box_bound <- function(lo, hi, off, v) {
  p <- length(v)
  u <- .unit_roundoff()
  vv <- outer(v, v) # v_s v_t
  best <- ifelse(vv >= 0, hi, lo) # box-optimal entry per pair
  best[!off] <- 0
  diag_term <- sum(v * v) # sum_i v_i^2 (diagonal = 1)
  cross <- sum(vv[off] * best[off]) # sum over ALL ordered off pairs = 2 * sum_{s<t}
  M_hat <- diag_term + cross
  # Magnitude scaffold for the error bound.
  P <- sum(v * v) + sum(abs(vv[off]) * abs(best[off]))
  E <- (.gamma(2L * p * p + 2L) + u) * P
  E <- E * 1.000001
  list(v = v, M_hat = M_hat, E = E, B_upper = M_hat + E)
}

# Fixed-point polish for the heterogeneous box (see .polish_witness in
# witness.R): X(v) picks the box-optimal entry per pair, the next direction is
# its bottom eigenvector. Sound by construction (every iterate is evaluated
# through the rigorous box bound).
.polish_witness_box <- function(lo, hi, off, v, max_iter = 8L) {
  best <- .witness_box_bound(lo, hi, off, v)
  p <- nrow(lo)
  for (k in seq_len(max_iter)) {
    vv <- outer(v, v)
    X <- ifelse(vv >= 0, hi, lo)
    X[!off] <- 0
    diag(X) <- 1
    v_new <- eigen(X, symmetric = TRUE)$vectors[, p]
    wb <- .witness_box_bound(lo, hi, off, v_new)
    if (wb$B_upper < best$B_upper - 1e-15) {
      best <- wb
      v <- v_new
    } else {
      break
    }
  }
  best
}

# Decide whether a heterogeneous box is inconsistent (no in-box PSD matrix), using
# a search over sound witness directions. Returns list(inconsistent, witness,
# b_upper, margin). Directions: bottom eigenvectors of the box midpoint, all
# coordinate pairs, (small p) 3x3 submatrix eigenvectors, and the p regression-
# residual directions of the midpoint -- the same family that powers the base
# checker, all evaluated with the rigorous box bound, then polished.
.box_inconsistent <- function(lo, hi, off, triples_max_p = 12L) {
  p <- nrow(lo)
  mid <- matrix(0, p, p)
  mid[off] <- (lo[off] + hi[off]) / 2
  diag(mid) <- 1

  cands <- list()
  eg <- eigen(mid, symmetric = TRUE)
  for (j in seq_len(min(p, 4L))) {
    cands[[length(cands) + 1L]] <- eg$vectors[, p - j + 1L]
  }
  for (i in seq_len(p - 1L)) {
    for (j in (i + 1L):p) {
      s <- if (mid[i, j] >= 0) 1 else -1
      vv <- numeric(p)
      vv[i] <- 1 / sqrt(2)
      vv[j] <- -s / sqrt(2)
      cands[[length(cands) + 1L]] <- vv
    }
  }
  if (p >= 3L && p <= triples_max_p) {
    combs <- utils::combn(p, 3L)
    for (c in seq_len(ncol(combs))) {
      S <- combs[, c]
      es <- eigen(mid[S, S, drop = FALSE], symmetric = TRUE)
      vv <- numeric(p)
      vv[S] <- es$vectors[, 3L]
      cands[[length(cands) + 1L]] <- vv
    }
  }
  for (i in seq_len(p)) {
    d <- .rsquared_direction(mid, i)
    if (!is.null(d)) cands[[length(cands) + 1L]] <- d$v
  }

  best <- NULL
  for (v in cands) {
    if (all(v == 0)) {
      next
    }
    wb <- .witness_box_bound(lo, hi, off, v)
    if (is.null(best) || wb$B_upper < best$B_upper) best <- wb
  }
  if (!is.null(best)) {
    pol <- .polish_witness_box(lo, hi, off, best$v)
    if (pol$B_upper < best$B_upper) best <- pol
  }
  list(
    inconsistent = !is.null(best) && best$B_upper < 0,
    witness = if (is.null(best)) NULL else best$v,
    b_upper = if (is.null(best)) NA_real_ else best$B_upper,
    margin = if (is.null(best)) NA_real_ else best$M_hat
  )
}

# Feasibility oracle used by the bisection localizers. Combines the two sound
# certificates: try to EXHIBIT a verified in-box PSD matrix (POCS), else try to
# REFUTE via the box witness. Returns:
#   status "feasible" (with $X), "infeasible" (with $witness), or "undecided".
# When verify = FALSE, a POCS point that fails Rump is still reported feasible
# (labelled solver/search-based) so callers can run cheaply.
.box_feasible <- function(lo, hi, off, verify = TRUE, sdp = .sdp_enabled()) {
  # Witness first: a sound refutation is cheap (O(p^2) directions) and lets the
  # bisection localizers reject infeasible pins without a full POCS search.
  imp <- .box_inconsistent(lo, hi, off)
  if (isTRUE(imp$inconsistent)) {
    return(list(
      status = "infeasible",
      witness = imp$witness,
      b_upper = imp$b_upper,
      certified = TRUE
    ))
  }
  # Then the gap certificate (see pocs.R): a short search before looking for an
  # in-box PSD matrix, a long one after.
  from_gap <- function(pw) {
    list(
      status = "infeasible",
      witness = pw$witness,
      witness_matrix = pw$witness_matrix,
      b_upper = pw$b_upper,
      certified = TRUE
    )
  }
  pw <- .projection_witness(lo, hi, off, max_iter = 100L)
  if (!is.null(pw)) {
    return(from_gap(pw))
  }
  hit <- .pocs_feasible(lo, hi, off)
  if (!is.null(hit)) {
    return(list(status = "feasible", X = hit$X, certified = TRUE))
  }
  pw <- .projection_witness(lo, hi, off)
  if (!is.null(pw)) {
    return(from_gap(pw))
  }
  # SDP fallback (see sdp.R): the solver proposes, port certifies.
  if (isTRUE(sdp)) {
    st <- .sdp_tier(lo, hi, off)
    if (!is.null(st)) {
      if (identical(st$status, "inconsistent")) {
        return(list(
          status = "infeasible",
          witness = st$witness,
          witness_matrix = st$witness_matrix,
          b_upper = st$b_upper,
          certified = TRUE
        ))
      }
      if (identical(st$status, "consistent")) {
        return(list(status = "feasible", X = st$X, certified = TRUE))
      }
      if (identical(st$status, "boundary")) {
        # Only singular fits: feasible, generously, but not certified.
        return(list(
          status = "feasible",
          X = st$X,
          certified = FALSE,
          boundary = TRUE
        ))
      }
    }
  }
  if (!verify) {
    # Last-resort unverified search: a single low-margin POCS pass.
    p <- nrow(lo)
    start <- matrix(0, p, p)
    start[off] <- (lo[off] + hi[off]) / 2
    diag(start) <- 1
    X <- start
    for (k in seq_len(2000L)) {
      Xn <- .proj_box(.proj_psd_margin(X, 0), lo, hi, off)
      if (max(abs(Xn - X)) < 1e-13) {
        X <- Xn
        break
      }
      X <- Xn
    }
    gap <- max(abs(.proj_psd_margin(X, 0) - X))
    if (gap < 1e-7) return(list(status = "feasible", X = X, certified = FALSE))
  }
  list(status = "undecided", X = NULL)
}
