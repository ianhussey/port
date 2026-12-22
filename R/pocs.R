# -----------------------------------------------------------------------------
# Self-contained consistency search by projections onto convex sets (POCS).
#
# Escalation tier used when neither the witness search nor the cheap
# constructions in construct.R settled the verdict. It is fully
# self-contained: no external solver or optional dependency.
#
# The feasible set is the intersection of two closed convex sets:
#   * the box  B = { X symmetric : X_ii = 1, X_ij in [lo_ij, hi_ij] };
#   * the tightened PSD cone C_mu = { X : X - mu*I is PSD } for a margin mu >= 0.
# Alternating projections X <- P_B(P_{C_mu}(X)) converge to a point in B intersect C_mu
# whenever that intersection is nonempty (von Neumann / Cheney-Goldstein for two
# closed convex sets). A strictly-positive margin mu makes the recovered point
# strictly positive definite, so the one-sided Cholesky test of verify.R can
# certify it. The witness path remains the source of truth: POCS is used only to
# *find* a candidate, which is then independently Rump-verified. A failure to
# find a verifiable point is inconclusive (undecided), never an inconsistency
# certificate.
#
# The same iteration also finds inconsistency certificates (.projection_witness()).
# If the box B and the PSD cone C do not intersect, alternating projections
# converge to the closest pair of points X in B and Y in C, and the gap Y - X
# separates the two sets (Cheney-Goldstein). Y - X is the negative part of X,
# Z = sum_{lambda_k < 0} |lambda_k| v_k v_k', which is PSD by construction, so
# W = V sqrt(|lambda|) is a matrix witness. As ever, the search only proposes:
# every candidate is certified by the rigorous bound of witness-matrix.R.
# -----------------------------------------------------------------------------

# Euclidean projection onto the box (unit diagonal; off-diagonals clipped).
.proj_box <- function(X, lo, hi, off) {
  # indexed assignment: much faster than pmin()/pmax() in these tight loops
  k <- which(X > hi & off)
  X[k] <- hi[k]
  k <- which(X < lo & off)
  X[k] <- lo[k]
  X[!off] <- 1
  X
}

# Euclidean projection onto { Y : Y - mu*I is PSD } (eigenvalue thresholding).
.proj_psd_margin <- function(X, mu) {
  X <- (X + t(X)) / 2
  eg <- eigen(X, symmetric = TRUE)
  Y <- eg$vectors %*% (pmax(eg$values, mu) * t(eg$vectors))
  (Y + t(Y)) / 2
}

# Try to certify consistency via POCS. Returns a list(X, mu, how) with a
# verified in-box PSD matrix, or NULL. `mus` is a decreasing sequence of PD
# margins: a larger feasible margin yields a comfortably-verifiable point, and
# smaller margins are tried when the box only just reaches the PSD cone.
.pocs_consistent <- function(
  R,
  delta,
  mus = c(1e-2, 1e-3, 1e-4, 1e-6),
  max_iter = 1000L,
  tol = 1e-12
) {
  p <- nrow(R)
  off <- upper.tri(R) | lower.tri(R)
  lo <- matrix(0, p, p)
  hi <- matrix(0, p, p)
  lo[off] <- pmax(R[off] - delta, -1)
  hi[off] <- pmin(R[off] + delta, 1)

  for (mu in mus) {
    X <- .proj_box(R, lo, hi, off)
    for (k in seq_len(max_iter)) {
      Xn <- .proj_box(.proj_psd_margin(X, mu), lo, hi, off)
      change <- max(abs(Xn - X))
      X <- Xn
      if (change < tol) break
    }
    # verify.R's one-sided Cholesky test is the rigorous gate: only an in-box
    # matrix it certifies PSD is accepted as a consistency certificate.
    if (.in_box(X, R, delta) && .verify_psd(X)) {
      return(list(
        X = X,
        mu = mu,
        how = sprintf(
          paste(
            "alternating projections found an in-box matrix",
            "(PD margin mu = %g), independently verified PSD"
          ),
          mu
        )
      ))
    }
  }
  NULL
}

# Search for an inconsistency certificate by alternating projections. Returns
# NULL if none was found within `max_iter` iterations, or if the iteration
# reached the PSD cone; else list(witness, witness_matrix, b_upper, margin),
# with exactly one of `witness` (a vector, when one suffices) and
# `witness_matrix` non-NULL.
.projection_witness <- function(lo, hi, off, max_iter = 3000L, every = 10L) {
  p <- nrow(lo)
  X <- matrix(0, p, p)
  X[off] <- (lo[off] + hi[off]) / 2
  diag(X) <- 1
  best <- NULL
  for (k in seq_len(max_iter)) {
    eg <- eigen(X, symmetric = TRUE)
    lam <- -eg$values[eg$values < 0]
    if (length(lam) == 0L || lam[length(lam)] < 1e-12) {
      break
    }
    V <- eg$vectors[, eg$values < 0, drop = FALSE]
    if (k %% every == 1L) {
      # scaled to trace(W W') = 1
      W <- V %*% diag(sqrt(lam / sum(lam)), length(lam))
      mb <- .matrix_witness_bound(lo, hi, off, W)
      if (mb$B_upper < 0) {
        if (is.null(best)) {
          max_iter <- min(max_iter, 2L * k) # as long again, to strengthen it
        }
        if (is.null(best) || mb$B_upper < best$B_upper) {
          best <- mb
        }
      }
    }
    if (k >= max_iter) {
      break
    }
    Y <- X + V %*% (lam * t(V))
    X <- .proj_box((Y + t(Y)) / 2, lo, hi, off)
  }
  if (is.null(best)) {
    return(NULL)
  }
  # Prefer a single vector: simpler to report and to check by hand.
  v <- svd(best$W, nu = 1L, nv = 0L)$u[, 1L]
  vb <- .polish_witness_box(lo, hi, off, v)
  if (vb$B_upper < 0) {
    return(list(
      witness = vb$v,
      witness_matrix = NULL,
      b_upper = vb$B_upper,
      margin = vb$M_hat
    ))
  }
  list(
    witness = NULL,
    witness_matrix = best$W,
    b_upper = best$B_upper,
    margin = best$M_hat
  )
}

# How an inconsistency found by .projection_witness() is described.
.projection_note <- function(pw) {
  if (is.null(pw$witness_matrix)) {
    return("witness vector from alternating projections, verified by the rigorous bound")
  }
  sprintf(
    paste(
      "rank-%d witness matrix from alternating projections,",
      "verified by the rigorous matrix bound"
    ),
    ncol(pw$witness_matrix)
  )
}
