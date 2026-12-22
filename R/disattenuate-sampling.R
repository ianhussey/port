# -----------------------------------------------------------------------------
# Could sampling error alone have made a corrected matrix invalid?
#
# A corrected (disattenuated) matrix estimated from a sample need not be PSD,
# although the matrix of true construct correlations always is. This is a
# parametric bootstrap of the null hypothesis that the reported numbers are
# right and come from a sample of n cases from a valid population.
#
#   Statistic. The largest smallest eigenvalue b that the corrected matrix can
#   have within rounding. The rigorous upper bound of .ipm_margin() is used, so
#   rounding is always resolved in favour of the reported table.
#
#   Null population. The corrected matrix nearest to the reported one that is
#   valid, and as close to singular as the data allow: every eigenvalue that is
#   not larger than the violation -b is set to zero. An eigenvalue that small
#   cannot be told from zero, and the more eigenvalues are zero, the more
#   negative the smallest sample eigenvalue tends to be. Setting only the
#   negative ones to zero rejects too often when constructs are redundant.
#
#   Samples. With normal data and parallel items, the scale scores have a
#   Wishart covariance matrix, and coefficient alpha is 1 - e_i / s_i^2, where
#   s_i^2 is the scale's variance and e_i / E(e_i) is an independent
#   chi^2 / df with df = (n - 1)(items - 1) (Feldt 1965). So no items need to be
#   simulated. Correlations and alphas come from the same sample, as in a study.
#
# The p-value is the share of samples whose corrected matrix has a smallest
# eigenvalue of b or less.
# -----------------------------------------------------------------------------

.sampling_draws <- 1999L

# Smallest eigenvalue of corrected matrices in `draws` samples of size n.
# `P` is the population correlation matrix of the observed scores.
.corrected_eigen_draws <- function(P, rel, n, items, draws) {
  p <- nrow(P)
  U <- chol(P)
  df <- (n - 1) * (items - 1)
  up <- upper.tri(U)
  vapply(seq_len(draws), function(b) {
    # Wishart draw (Bartlett decomposition)
    A <- matrix(0, p, p)
    A[up] <- stats::rnorm(p * (p - 1) / 2)
    diag(A) <- sqrt(stats::rchisq(p, n - seq_len(p)))
    S <- crossprod(A %*% U) / (n - 1)
    e <- (1 - rel) * stats::rchisq(p, df) / df
    true_var <- diag(S) - e
    if (any(true_var <= 0)) {
      return(-Inf) # an estimated reliability of zero or less
    }
    # S_ij / sqrt(s_i^2 s_j^2) / sqrt(alpha_i alpha_j)
    D <- S / sqrt(outer(true_var, true_var))
    diag(D) <- 1
    min(eigen(D, symmetric = TRUE, only.values = TRUE)$values)
  }, numeric(1))
}

# Valid population near the corrected matrix D: see the header.
.null_construct_matrix <- function(D) {
  eg <- eigen(D, symmetric = TRUE)
  low <- min(eg$values)
  lam <- ifelse(eg$values <= abs(low), 0, eg$values)
  X <- eg$vectors %*% (lam * t(eg$vectors))
  s <- 1 / sqrt(diag(X))
  X <- X * outer(s, s)
  X <- (X + t(X)) / 2
  diag(X) <- 1
  X
}

.sampling_check <- function(R, rel, delta_R, delta_rel, n, items, level,
                            draws = .sampling_draws) {
  p <- nrow(R)
  rel_top <- pmin(rel + delta_rel, 1)
  s <- 1 / sqrt(rel_top)
  # Not clipped to [-1, 1]: how far a correlation passes 1 matters here.
  lo <- pmax(R - delta_R, -1) * outer(s, s)
  hi <- pmin(R + delta_R, 1) * outer(s, s)
  miss <- is.na(R)
  lo[miss] <- -1
  hi[miss] <- 1
  diag(lo) <- diag(hi) <- 1
  off <- upper.tri(R) | lower.tri(R)
  fit <- .ipm_margin(lo, hi, off, sign_only = FALSE, tol = 1e-6)
  b <- if (is.finite(fit$t_upper)) fit$t_upper else fit$t

  # Observed-score correlations of the null population: constructs * reliability
  P <- .null_construct_matrix(fit$X_best) * outer(sqrt(rel_top), sqrt(rel_top))
  diag(P) <- 1
  # A perfectly reliable scale on a singular construct matrix would make P
  # singular too.
  P <- (P + 1e-10 * diag(p)) / (1 + 1e-10)
  low <- .with_fixed_seed(
    20261222L,
    .corrected_eigen_draws(P, rel_top, n, items, draws)
  )
  p_value <- (1 + sum(low <= b)) / (draws + 1)
  list(
    n = n,
    items = items,
    level = level,
    lambda_min = b,
    p_value = p_value,
    explains = p_value > level
  )
}

.validate_sampling_args <- function(n, items, sampling_level, p) {
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n <= p) {
    stop(
      sprintf(
        "`n` must be NULL or a single sample size larger than the number of variables (%d).",
        p
      ),
      call. = FALSE
    )
  }
  if (!is.null(items) &&
    (!is.numeric(items) || !(length(items) %in% c(1L, p)) ||
      anyNA(items) || any(items < 2))) {
    stop(
      sprintf("`items` must be NULL, or 1 or p = %d numbers of at least 2.", p),
      call. = FALSE
    )
  }
  if (!is.numeric(sampling_level) || length(sampling_level) != 1L ||
    !is.finite(sampling_level) || sampling_level <= 0 || sampling_level >= 1) {
    stop("`sampling_level` must be a single number in (0, 1).", call. = FALSE)
  }
  invisible(TRUE)
}

# Evaluate `expr` with a fixed seed, leaving the caller's random number stream as
# it was.
.with_fixed_seed <- function(seed, expr) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (had_seed) old <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  kind <- RNGkind()
  on.exit({
    RNGkind(kind[1L], kind[2L], kind[3L])
    if (had_seed) {
      assign(".Random.seed", old, envir = globalenv())
    } else {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
    sample.kind = "Rejection")
  force(expr)
}
