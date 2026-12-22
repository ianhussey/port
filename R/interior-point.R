# -----------------------------------------------------------------------------
# A small interior-point solver, for the fault localizer and the SDP fallback
# (sdp.R).
#
# The localizer asks many near-boundary questions about one table, and there
# alternating projections need thousands of steps. Two convex problems cover
# them. With X symmetric, X_ii = 1 and lo <= X_ij <= hi:
#   * largest margin:  maximize t      subject to X - t I PSD  (.ipm_margin())
#   * one cell's end:  minimize +-X_ij subject to X PSD        (.ipm_endpoint())
# Both are semidefinite programs with the cells (and t) as variables. They are
# solved by the primal-dual predictor-corrector method that CSDP also uses
# (Helmberg, Rendl, Vanderbei & Wolkowicz 1996), started from a point strictly
# inside the box. A step costs a few factorizations of size p and one of the
# number of cells; 10 to 20 steps suffice at any precision.
#
# As everywhere in port, the search only proposes. The iterate X is accepted as
# a feasible matrix only after the Rump test. The dual iterate Z is positive
# definite by construction, so Z = W W' is a matrix witness, accepted as a
# refutation only if the rigorous bound of witness-matrix.R is negative.
# -----------------------------------------------------------------------------

# The cells that can vary; pinned cells are constants in `X`.
.ipm_setup <- function(lo, hi) {
  cells <- which(upper.tri(lo) & hi - lo > 1e-12, arr.ind = TRUE)
  p <- nrow(lo)
  X <- (lo + hi) / 2
  diag(X) <- 1
  a <- cells[, 1L]
  b <- cells[, 2L]
  list(
    p = p, X = X, a = a, b = b, m = length(a),
    ab = a + (b - 1L) * p, ba = b + (a - 1L) * p,
    lo = lo[cells], hi = hi[cells]
  )
}

.ipm_matrix <- function(st, x) {
  X <- st$X
  X[st$ab] <- X[st$ba] <- x
  X
}

# W with W W' = Z / trace(Z), or NULL
.ipm_witness <- function(Z) {
  tryCatch(t(chol(Z / sum(diag(Z)))), error = function(e) NULL)
}

# Largest step a <= 1 that keeps A + a D positive definite (U = chol(A)), and the
# vector s + a ds positive, with a little room to spare.
.ipm_step <- function(U, D, s, ds, keep = 0.95) {
  L <- backsolve(U, t(backsolve(U, D, transpose = TRUE)), transpose = TRUE)
  low <- min(eigen((L + t(L)) / 2, symmetric = TRUE, only.values = TRUE)$values)
  min(1, if (low < 0) -keep / low, keep * (-s / ds)[ds < 0])
}

# Minimize cost' x - with_t * t subject to X(x) - t I PSD and lo <= x <= hi, from
# the strictly feasible (x, t). After every step, `check(x, t, Z)` decides
# whether to stop.
.ipm_solve <- function(st, x, t, cost, with_t, check, max_iter = 60L) {
  p <- st$p
  k <- seq_len(st$m)
  n_con <- p + 2 * st$m
  cost <- c(cost, if (with_t) -1)
  slack_matrix <- function(x, t) {
    F <- .ipm_matrix(st, x)
    diag(F) <- 1 - t
    F
  }
  safe_chol <- function(A) tryCatch(chol(A), error = function(e) NULL)
  F <- slack_matrix(x, t)
  U <- safe_chol(F)
  if (is.null(U)) {
    return(invisible(NULL))
  }
  # Slacks and multipliers of the bounds, lower ones first
  s <- c(x - st$lo, st$hi - x)
  S <- chol2inv(U)
  mu <- 1 / sum(diag(S))
  Z <- mu * S
  z <- mu / s

  for (it in seq_len(max_iter)) {
    UZ <- safe_chol(Z)
    if (is.null(UZ)) {
      break
    }
    # Schur complement: M_kl = trace(E_k Z E_l S), E_k the k-th coefficient matrix
    a <- st$a
    b <- st$b
    M <- Z[b, a, drop = FALSE] * S[a, b, drop = FALSE] +
      Z[b, b, drop = FALSE] * S[a, a, drop = FALSE] +
      Z[a, a, drop = FALSE] * S[b, b, drop = FALSE] +
      Z[a, b, drop = FALSE] * S[b, a, drop = FALSE]
    lower <- k
    upper <- st$m + k
    M[cbind(k, k)] <- M[cbind(k, k)] + z[lower] / s[lower] + z[upper] / s[upper]
    if (with_t) {
      ZS <- Z %*% S
      h <- -(ZS[st$ab] + ZS[st$ba])
      M <- rbind(cbind(M, h), c(h, sum(diag(ZS))))
    }
    M <- (M + t(M)) / 2
    d <- 1 / sqrt(diag(M)) # the slacks can differ by many orders of magnitude
    UM <- safe_chol(M * outer(d, d))
    if (is.null(UM)) {
      break
    }

    # Direction for complementarity target `mu_to`, with second-order terms
    # `C2` and `c2` from the predictor.
    direction <- function(mu_to, C2 = 0, c2 = 0) {
      T0 <- mu_to * S - C2
      t0 <- mu_to / s - c2
      rhs <- (T0[st$ab] + T0[st$ba]) + t0[lower] - t0[upper]
      if (with_t) {
        rhs <- c(rhs, -sum(diag(T0)))
      }
      rhs <- rhs - cost
      dy <- d * backsolve(UM, backsolve(UM, d * rhs, transpose = TRUE))
      dx <- dy[k]
      dt <- if (with_t) dy[st$m + 1L] else 0
      dF <- matrix(0, p, p)
      dF[st$ab] <- dF[st$ba] <- dx
      diag(dF) <- -dt
      SFZ <- S %*% dF %*% Z
      ds <- c(dx, -dx)
      list(
        dx = dx, dt = dt, dF = dF, ds = ds,
        dZ = T0 - Z - (SFZ + t(SFZ)) / 2,
        dz = t0 - z - z * ds / s
      )
    }
    mu <- (sum(F * Z) + sum(s * z)) / n_con
    dir <- direction(0)
    if (!all(is.finite(dir$dZ)) || !all(is.finite(dir$dz))) {
      break
    }
    ap <- .ipm_step(U, dir$dF, s, dir$ds, keep = 1)
    ad <- .ipm_step(UZ, dir$dZ, z, dir$dz, keep = 1)
    mu_aff <- (sum((F + ap * dir$dF) * (Z + ad * dir$dZ)) +
      sum((s + ap * dir$ds) * (z + ad * dir$dz))) / n_con
    sigma <- min(max(mu_aff / mu, 0), 1)^3
    C2 <- S %*% dir$dF %*% dir$dZ
    dir <- direction(sigma * mu, (C2 + t(C2)) / 2, dir$ds * dir$dz / s)
    if (!all(is.finite(dir$dZ)) || !all(is.finite(dir$dz))) {
      break
    }
    ap <- .ipm_step(U, dir$dF, s, dir$ds)
    ad <- .ipm_step(UZ, dir$dZ, z, dir$dz)

    xn <- x + ap * dir$dx
    tn <- t + ap * dir$dt
    Fn <- slack_matrix(xn, tn)
    Un <- safe_chol(Fn)
    sn <- c(xn - st$lo, st$hi - xn)
    if (is.null(Un) || any(sn <= 0)) {
      break # at the limit of floating-point precision
    }
    x <- xn
    t <- tn
    F <- Fn
    U <- Un
    s <- sn
    S <- chol2inv(U)
    Z <- Z + ad * dir$dZ
    Z <- (Z + t(Z)) / 2
    z <- z + ad * dir$dz
    if (isTRUE(check(x, t, Z)) || max(ap, ad) < 1e-6) {
      break
    }
  }
  invisible(NULL)
}

# Largest t for which the box holds a matrix with X - t I PSD. With
# `sign_only`, stops as soon as the sign of t is proven either way. Returns
#   status  "feasible" (with a Rump-verified X), "infeasible" (with a certified
#           witness_matrix and b_upper), or "undecided";
#   t       the margin reached (by the in-box matrix X_best), and t_upper, an
#           upper bound on the largest one.
.ipm_margin <- function(lo, hi, off, sign_only = TRUE, tol = 1e-9) {
  st <- .ipm_setup(lo, hi)
  t <- min(eigen(st$X, symmetric = TRUE, only.values = TRUE)$values) - 0.1
  out <- list(status = "undecided", t = t, t_upper = Inf)
  if (st$m == 0L) { # nothing can vary
    out$t <- t + 0.1
    out$X_best <- st$X
    return(out)
  }
  check <- function(x, t, Z) {
    X <- .ipm_matrix(st, x)
    out$t <<- t
    out$X_best <<- X
    if (t > 0) {
      if (.in_box_generic(X, lo, hi, off) && .verify_psd(X)) {
        out$status <<- "feasible"
        out$X <<- X
        out$certified <<- TRUE
      }
    }
    W <- .ipm_witness(Z)
    if (!is.null(W)) {
      # trace(W W') = 1, so the bound on <W W', X> also bounds t
      B <- .matrix_witness_bound(lo, hi, off, W)$B_upper
      if (B < out$t_upper) {
        out$t_upper <<- B
        if (B < 0) {
          out$status <<- "infeasible"
          out$witness_matrix <<- W
          out$b_upper <<- B
          out$certified <<- TRUE
        }
      }
    }
    (sign_only && !identical(out$status, "undecided")) || out$t_upper - t < tol
  }
  .ipm_solve(st, st$X[st$ab], t, numeric(st$m), TRUE, check)
  out
}

# The smallest (end = -1) or largest (end = 1) value of cell (i, j) over the PSD
# matrices in the box, to within `tol`, starting from a PD matrix `X0` in the
# box. Returns the value of the cell in a Rump-verified in-box matrix, so it is
# never outside the true interval, or NULL if the solver did not get there.
.ipm_endpoint <- function(lo, hi, off, i, j, end, X0, tol) {
  st <- .ipm_setup(lo, hi)
  # strictly inside, also for cells of X0 that lie on an edge of the box
  gap <- 1e-6 * (st$hi - st$lo)
  x <- pmin(pmax(X0[st$ab], st$lo + gap), st$hi - gap)
  cost <- numeric(st$m)
  cost[st$a == min(i, j) & st$b == max(i, j)] <- -end
  bnd <- list(lo = lo, hi = hi, off = off)
  value <- NULL
  check <- function(x, t, Z) {
    X <- .ipm_matrix(st, x)
    W <- .ipm_witness(Z)
    if (is.null(W)) {
      return(FALSE)
    }
    # no value beyond this one is possible, by the dual solution
    limit <- .dual_limit(bnd, i, j, end, W)
    done <- (limit - X[i, j]) * end < tol
    if (done && .in_box_generic(X, lo, hi, off) && .verify_psd(X)) {
      value <<- X[i, j]
    }
    done
  }
  .ipm_solve(st, x, 0, cost, FALSE, check)
  value
}

# The most extreme value towards `end` that a witness W leaves possible for cell
# (i, j): for Z = W W' the maximum of <Z, X> over the box, as a function of the
# cell's value x, is C + 2 Z_ij x, and x is refuted where that is negative.
.dual_limit <- function(bnd, i, j, end, W) {
  Z <- tcrossprod(W)
  if (Z[i, j] * end >= 0) {
    return(end * Inf)
  }
  best <- pmax(bnd$lo * Z, bnd$hi * Z)
  best[!bnd$off] <- 0
  -(sum(diag(Z)) + sum(best) - 2 * best[i, j]) / (2 * Z[i, j])
}
