# -----------------------------------------------------------------------------
# Optional semidefinite-programming (SDP) fallback tier.
#
# Deciding whether a rounding box contains a PSD matrix (weak positive
# semidefiniteness of an interval matrix; Hladik 2018) is a convex problem:
#
#     t* = max t  s.t.  X - t I is PSD,  X_ii = 1,  lo_ij <= X_ij <= hi_ij.
#
# The box is consistent iff t* >= 0. A numerical SDP solver finds the global
# optimum, i.e. both the best in-box matrix X* (primal) and the best
# inconsistency certificate Z (dual: PSD, trace 1). But a solver's verdict is
# read off a tolerance, so port NEVER uses it as a verdict. The solver only
# PROPOSES candidates, which port certifies with its own rigorous tools:
#
#   * the dual Z is tried as a witness: its top eigenvector through the vector
#     bound (.witness_box_bound + polishing), then the whole of Z = W W' through
#     the matrix bound (.matrix_witness_bound);
#   * the primal X*, clipped exactly into the box, is tried with Rump's
#     one-sided Cholesky test (.verify_psd).
#
# If neither certifies, the box sits on the boundary to within floating-point
# resolution; see .sdp_tier() for the conservative "boundary" rule.
#
# The tier needs the suggested package Rcsdp (CSDP; Borchers 1999). It runs only
# when port's own tiers leave a result undecided or uncertified.
# -----------------------------------------------------------------------------

# Whether internal feasibility oracles (excusable_delta(), localize_psd_fault(),
# implied_interval(hold = "box")) may call the SDP fallback: Rcsdp installed and
# not switched off with options(port.sdp = "never").
.sdp_enabled <- function() {
  !identical(getOption("port.sdp"), "never") && .sdp_available()
}

.sdp_available <- function() {
  requireNamespace("Rcsdp", quietly = TRUE)
}

# Rcsdp passes its settings to CSDP through a file "param.csdp" in the working
# directory and deletes it afterwards. Parallel workers sharing a directory
# would read and delete each other's file, so each process runs the solver in
# its own temporary directory, and the working directory is always restored.
.csdp_call <- function(C, A, b, K) {
  dir <- file.path(tempdir(), paste0("port_csdp_", Sys.getpid()))
  dir.create(dir, showWarnings = FALSE)
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE)
  utils::capture.output(
    sol <- Rcsdp::csdp(C, A, b, K, control = Rcsdp::csdp.control(printlevel = 0))
  )
  sol
}

# Solve the weak-PSD SDP for a box. Returns NULL on any solver failure, else
# list(t_hat, X (primal, best in-box matrix, unit diagonal), Z (dual, PSD with
# trace 1), status).
#
# Written in CSDP's dual form, minimise b'y s.t. sum_k y_k A_k - C is PSD, with
# y = (t, x_12, x_13, ...): one variable per free correlation plus t. The PSD
# slack has two blocks: the p x p matrix X - t I, and a vector of box slacks
# (x - lo, hi - x). The CSDP primal matrix of the first block is then the dual
# certificate Z.
.sdp_solve_box <- function(lo, hi, off) {
  if (!.sdp_available()) {
    return(NULL)
  }
  p <- nrow(lo)
  pairs <- which(upper.tri(lo), arr.ind = TRUE)
  m <- nrow(pairs)
  n_lp <- 2L * m
  stsm <- Rcsdp::simple_triplet_sym_matrix
  lp_vec <- function(idx, val) {
    x <- numeric(n_lp)
    x[idx] <- val
    x
  }
  A <- vector("list", 1L + m)
  A[[1L]] <- list(stsm(seq_len(p), seq_len(p), rep(-1, p), n = p), numeric(n_lp))
  for (k in seq_len(m)) {
    i <- pairs[k, 1L]
    j <- pairs[k, 2L]
    A[[1L + k]] <- list(
      stsm(max(i, j), min(i, j), 1, n = p),
      lp_vec(c(k, m + k), c(1, -1))
    )
  }
  C <- list(
    stsm(seq_len(p), seq_len(p), rep(-1, p), n = p),
    c(lo[pairs], -hi[pairs])
  )
  b <- c(-1, numeric(m))
  K <- list(type = c("s", "l"), size = c(p, n_lp))

  sol <- tryCatch(.csdp_call(C, A, b, K), error = function(e) NULL)
  if (is.null(sol) || !(sol$status %in% c(0L, 3L))) {
    return(NULL)
  }
  X <- diag(p)
  X[pairs] <- sol$y[-1L]
  X[pairs[, 2:1, drop = FALSE]] <- sol$y[-1L]
  Z <- as.matrix(sol$X[[1L]])
  Z <- (Z + t(Z)) / 2
  list(t_hat = sol$y[1L], X = X, Z = Z, status = sol$status)
}

# Clip a candidate exactly into the box (symmetric, unit diagonal).
.clip_to_box <- function(X, lo, hi, off) {
  X <- (X + t(X)) / 2
  X[off] <- pmin(pmax(X[off], lo[off]), hi[off])
  diag(X) <- 1
  X
}

# The SDP tier. Returns NULL if the SDP could not be solved, else a list with
# `status` one of "inconsistent", "consistent", "boundary", "unresolved", plus
# the certificate (`witness` vector or `witness_matrix`, or `X`), the rigorous
# `b_upper` / `margin` of the best witness tried, the `bracket` on t*, and the
# solver's estimate `t_hat`.
.sdp_tier <- function(lo, hi, off, boundary_tol = 1e-8, best_b_upper = NA_real_) {
  sdp <- .sdp_solve_box(lo, hi, off)
  if (is.null(sdp)) {
    return(NULL)
  }
  p <- nrow(lo)

  # --- 1. inconsistency: the dual as a witness -----------------------------
  ez <- eigen(sdp$Z, symmetric = TRUE)
  lam <- pmax(ez$values, 0)
  v1 <- ez$vectors[, 1L]
  wb <- .polish_witness_box(lo, hi, off, v1)
  if (wb$B_upper < 0) {
    return(list(
      status = "inconsistent",
      witness = wb$v,
      witness_matrix = NULL,
      b_upper = wb$B_upper,
      margin = wb$M_hat,
      t_hat = sdp$t_hat,
      bracket = c(NA_real_, wb$B_upper),
      how = "witness vector from the SDP dual, verified by the rigorous bound"
    ))
  }
  keep <- lam > 1e-12 * max(lam, .Machine$double.xmin)
  mb <- NULL
  if (sum(keep) >= 2L) {
    W <- ez$vectors[, keep, drop = FALSE] %*% diag(sqrt(lam[keep]), sum(keep))
    mb <- .matrix_witness_bound(lo, hi, off, W)
    if (mb$B_upper < 0) {
      return(list(
        status = "inconsistent",
        witness = NULL,
        witness_matrix = W,
        b_upper = mb$B_upper,
        margin = mb$M_hat,
        t_hat = sdp$t_hat,
        bracket = c(NA_real_, mb$B_upper),
        how = sprintf(
          "rank-%d witness matrix from the SDP dual, verified by the rigorous matrix bound",
          sum(keep)
        )
      ))
    }
  }
  # Best rigorous upper bound on t*: the witness bounds are bounds on
  # max <Z, X> for a trace-normalised Z, i.e. upper bounds on t*.
  upper <- min(
    c(
      best_b_upper,
      wb$B_upper / sum(wb$v^2),
      if (!is.null(mb)) mb$B_upper / sum(lam[keep])
    ),
    na.rm = TRUE
  )

  # --- 2. consistency: the primal, clipped into the box, Rump-verified -----
  X <- .clip_to_box(sdp$X, lo, hi, off)
  if (.verify_psd(X)) {
    return(list(
      status = "consistent",
      X = X,
      b_upper = upper,
      margin = NA_real_,
      t_hat = sdp$t_hat,
      bracket = c(0, upper),
      how = "best in-box matrix from the SDP, clipped into the box and verified PSD (Rump)"
    ))
  }

  # --- 3. boundary: rigorous bracket on t* within the band -----------------
  # Find the smallest eta (up to boundary_tol) with X + eta*I verified PSD,
  # which proves lambda_min(X) >= -eta, hence t* >= -eta.
  u <- .unit_roundoff()
  eta <- max(-sdp$t_hat, 0) + 4 * .gamma(p + 1L, u) * p
  lower <- NA_real_
  while (eta <= boundary_tol) {
    if (.verify_psd(X + diag(eta, p))) {
      lower <- -eta
      break
    }
    eta <- eta * 2
  }
  if (!is.na(lower) && upper <= boundary_tol) {
    return(list(
      status = "boundary",
      X = X,
      b_upper = upper,
      margin = NA_real_,
      t_hat = sdp$t_hat,
      bracket = c(lower, upper),
      how = sprintf(
        paste(
          "the best in-box smallest eigenvalue is within [%.3g, %.3g]:",
          "consistent only if the true matrix was singular or within",
          "numerical resolution of singular."
        ),
        lower,
        upper
      )
    ))
  }
  list(
    status = "unresolved",
    b_upper = upper,
    margin = NA_real_,
    t_hat = sdp$t_hat,
    bracket = c(lower, upper),
    how = "the SDP ran but neither certificate could be verified"
  )
}
