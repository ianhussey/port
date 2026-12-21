# -----------------------------------------------------------------------------
# Verified MATRIX witness bound (generalises the witness vector).
#
# For any real p x r matrix W, Z = W W' is positive semidefinite, so
# <Z, X> = trace(Z X) >= 0 for every PSD X. Hence if
#
#     max_{X in box} <Z, X> < 0,
#
# no matrix in the box is PSD and W certifies inconsistency. With the diagonal
# fixed at 1 and off-diagonals in [lo, hi],
#
#     max_{X in box} <Z, X> = sum_i Z_ii + sum_{s != t} max(lo_st Z_st, hi_st Z_st).
#
# The vector bound of witness.R / box.R is the special case W = v (r = 1). A
# matrix witness is needed when the optimal dual certificate of the
# weak-PSD semidefinite program has rank > 1, in which case no single vector
# may suffice.
#
# Floating-point rigour. W is a stored matrix, so the EXACT product Z = W W'
# (real arithmetic) is PSD; only its computed entries are inexact. With
# Zhat = fl(W W'), each entry satisfies |Z_st - Zhat_st| <= gamma_{r+2} (|W||W|')_st
# (Higham 2002, Ch. 3: an r-term dot product). Each off-diagonal term
# g(z) = max(lo z, hi z) is convex in z, so its maximum over the interval
# [Zhat - e, Zhat + e] is attained at an endpoint; the diagonal uses Zhat + e.
# The sum of the p^2 per-entry upper bounds is then evaluated in floating point
# and a summation slack gamma_{p^2+2} * sum|terms| added, plus the same
# 1.000001 inflation as the vector bound. The result B_upper rigorously
# exceeds the exact real maximum, so B_upper < 0 is a sound inconsistency
# certificate.
# -----------------------------------------------------------------------------

.matrix_witness_bound <- function(lo, hi, off, W) {
  W <- as.matrix(W)
  p <- nrow(W)
  r <- ncol(W)
  u <- .unit_roundoff()

  Zhat <- W %*% t(W)
  aW <- abs(W)
  e <- .gamma(r + 2L) * (aW %*% t(aW))
  # cover the rounding incurred while forming e itself
  e <- e * 1.000001 + u * abs(Zhat)

  z_lo <- Zhat - e
  z_hi <- Zhat + e
  # per-entry upper bound of g(z) = max(lo z, hi z) over [z_lo, z_hi]
  term <- pmax(lo * z_lo, hi * z_lo, lo * z_hi, hi * z_hi)
  term[!off] <- 0
  diag(term) <- diag(z_hi) # X_ii = 1

  M_hat <- sum(term)
  E <- (.gamma(p * p + 2L) + u) * sum(abs(term))
  E <- E * 1.000001
  list(
    W = W,
    M_hat = M_hat,
    E = E,
    B_upper = M_hat + E
  )
}
