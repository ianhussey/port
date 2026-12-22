# -----------------------------------------------------------------------------
# Quick bracket on the largest smallest eigenvalue in a box.
#
#     t* = max t  s.t.  X - t I is PSD,  X_ii = 1,  lo_ij <= X_ij <= hi_ij.
#
# The interior-point solver (interior-point.R) finds t* to any precision, but a
# step costs a factorization of the size of the number of cells, which is slow
# from about 40 variables on. The alternating direction method of multipliers
# (Boyd et al. 2011) needs one eigendecomposition of size p per step. It reaches
# four or five digits quickly, which is enough for clear cases and for critical
# reliabilities.
#
# With S = X - t I PSD and multiplier Z, a step takes the best (X, t) for given S
# and Z, projects onto the PSD cone, and updates Z. The part removed by the
# projection is Z itself (scaled), so Z is PSD and serves as a matrix witness.
#
# As everywhere in port, the search only proposes: `t` is the smallest eigenvalue
# of a matrix in the box, "feasible" needs the Rump test, and `t_upper` is the
# rigorous bound of witness-matrix.R. The result has the form of .ipm_margin().
# -----------------------------------------------------------------------------
.quick_margin <- function(lo, hi, off, sign_only = TRUE, tol = 1e-4,
                          max_iter = 200L, every = 10L) {
  p <- nrow(lo)
  X <- (lo + hi) / 2
  diag(X) <- 1
  t <- min(eigen(X, symmetric = TRUE, only.values = TRUE)$values)
  out <- list(status = "undecided", t = t, t_upper = Inf, X_best = X)
  width <- mean((hi - lo)[off])
  if (width == 0) {
    return(out)
  }
  accept <- function(X, t) {
    if (t >= out$t) {
      out$t <<- t
      out$X_best <<- X
      if (t > 0 && .in_box_generic(X, lo, hi, off) && .verify_psd(X)) {
        out$status <<- "feasible"
        out$X <<- X
        out$certified <<- TRUE
      }
    }
  }
  accept(X, t)
  if (sign_only && identical(out$status, "feasible")) {
    return(out)
  }

  rho <- 1 / (p * width) # penalty; its size affects only the speed
  S <- X
  diag(S) <- 1 - t
  U <- matrix(0, p, p) # -Z / rho
  for (k in seq_len(max_iter)) {
    A <- S - U
    t <- 1 - mean(diag(A)) + 1 / (rho * p)
    X <- .proj_box(A, lo, hi, off)
    Xt <- X
    diag(Xt) <- 1 - t
    V <- Xt + U
    V <- (V + t(V)) / 2
    eg <- eigen(V, symmetric = TRUE)
    neg <- eg$values < 0
    Q <- eg$vectors[, neg, drop = FALSE]
    z <- -eg$values[neg]
    S_new <- V + Q %*% (z * t(Q))
    primal <- sqrt(sum((Xt - S_new)^2))
    dual <- rho * sqrt(sum((S_new - S)^2))
    S <- S_new
    U <- V - S
    if (k %% every != 0L) {
      next
    }

    X <- (X + t(X)) / 2
    accept(X, min(eigen(X, symmetric = TRUE, only.values = TRUE)$values))
    if (any(neg)) {
      # scaled to trace(W W') = 1, so that the bound on <W W', X> bounds t*
      W <- Q %*% diag(sqrt(z / sum(z)), length(z))
      B <- .matrix_witness_bound(lo, hi, off, W)$B_upper
      if (B < out$t_upper) {
        out$t_upper <- B
        if (B < 0) {
          out$status <- "infeasible"
          out$witness_matrix <- W
          out$b_upper <- B
          out$certified <- TRUE
        }
      }
    }
    if ((sign_only && !identical(out$status, "undecided")) ||
      out$t_upper - out$t < tol) {
      break
    }
    # Keep the two residuals of similar size (Boyd et al. 2011, section 3.4.1)
    if (primal > 10 * dual) {
      rho <- 2 * rho
      U <- U / 2
    } else if (dual > 10 * primal) {
      rho <- rho / 2
      U <- 2 * U
    }
  }
  out
}
