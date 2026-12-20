# Generalised clustered-constructs generator and calibration helpers.
# Sourced by 00_dgp_justification.qmd.

# One correlation matrix from the clustered-constructs DGP.
#   m      : expected variables per construct (K = 1 + Binomial(p - 1, 1/m)) at p = 10
#   m_slope: m varies with p as m * (p / 10)^m_slope (0 = same m for every p)
#   mu,phi : mean and precision of the loading distribution, Beta(mu*phi, (1-mu)*phi)
#   pi_rev : probability that a variable is reverse-keyed
#   rho, w : construct correlations Phi = (1 - w) * J(rho) + w * onion(K, eta)
#   s_rho, s_mu : between-matrix SD (logit scale) of rho and mu; 0 = same for every matrix
#   n      : sample size for the Wishart draw (NULL = population matrix)
gen_dgp <- function(p, n = NULL, m = 6, mu = 1.5 / 2.7, phi = 2.7, pi_rev = 0.10,
                    rho = 0.35, w = 0.6, eta = 1, s_rho = 0, s_mu = 0, m_slope = 0) {
  if (s_rho > 0) rho <- plogis(qlogis(rho) + rnorm(1, 0, s_rho))
  if (s_mu  > 0) mu  <- plogis(qlogis(mu)  + rnorm(1, 0, s_mu))
  mu     <- min(max(mu, 0.02), 0.98)
  m_p    <- max(m * (p / 10)^m_slope, 1)
  K      <- 1 + rbinom(1, p - 1, 1 / m_p)
  cl     <- sample.int(K, p, replace = TRUE)
  lambda <- pmin(rbeta(p, mu * phi, (1 - mu) * phi), 0.99) * ifelse(runif(p) < pi_rev, -1, 1)
  Phi <- matrix(rho, K, K); diag(Phi) <- 1
  if (K > 1) Phi <- (1 - w) * Phi + w * gen_onion(K, eta = eta)
  L <- matrix(0, p, K); L[cbind(seq_len(p), cl)] <- lambda
  R <- L %*% Phi %*% t(L); diag(R) <- 1
  if (!is.null(n)) R <- cov2cor(rWishart(1, max(n, p + 2) - 1, R)[, , 1])
  R
}

p_bins <- function(p) cut(p, c(2, 5, 10, 15, Inf),
                          labels = c("p 3-5", "p 6-10", "p 11-15", "p 16+"))

q_r    <- c(.01, .05, .10, .25, .50, .75, .90, .95, .99)
q_mat  <- c(.10, .25, .50, .75, .90)

# Summary statistics of a set of matrices, by p bin.
summarise_matrices <- function(mats) {
  p   <- vapply(mats, ncol, integer(1))
  r   <- lapply(mats, offdiag)
  ev  <- lapply(mats, function(R) eigen(R, symmetric = TRUE, only.values = TRUE)$values)
  per <- data.frame(bin = p_bins(p), p = p,
                    mean_r = vapply(r, mean, 1), sd_r = vapply(r, sd, 1),
                    neg = vapply(r, function(x) mean(x < 0), 1),
                    kaiser = vapply(ev, function(e) sum(e > 1), 1) / p)
  pooled <- split(unlist(r), rep(per$bin, lengths(r)))
  list(
    r      = sapply(pooled, quantile, q_r),
    mean_r = sapply(split(per$mean_r, per$bin), quantile, q_mat),
    sd_r   = sapply(split(per$sd_r, per$bin), quantile, q_mat, na.rm = TRUE),
    neg    = sapply(split(per$neg, per$bin), mean),
    kaiser = sapply(split(per$kaiser, per$bin), mean)
  )
}

# Distance between simulated and real summaries: one number per block, then the sum.
# Every block is in correlation-like units (RMSE of quantiles, or absolute difference of proportions).
loss_parts <- function(sim, real) {
  rmse <- function(a, b) sqrt(mean((a - b)^2))
  c(r      = rmse(sim$r, real$r),
    mean_r = rmse(sim$mean_r, real$mean_r),
    sd_r   = rmse(sim$sd_r, real$sd_r),
    neg    = rmse(sim$neg, real$neg),
    kaiser = rmse(sim$kaiser, real$kaiser))
}

# Simulate one twin per row of `design` (columns p and N) under parameter list `pars`.
simulate_set <- function(pars, design, seed) {
  set.seed(seed)
  lapply(seq_len(nrow(design)), function(i)
    do.call(gen_dgp, c(list(p = design$p[i],
                            n = if (is.na(design$N[i])) NULL else design$N[i]), pars)))
}

# Per-matrix statistics, used for figures.
per_matrix_stats <- function(mats) {
  r <- lapply(mats, offdiag)
  data.frame(p         = vapply(mats, ncol, integer(1)),
             mean_r    = vapply(r, mean, 1),
             sd_r      = vapply(r, sd, 1),
             neg       = vapply(r, function(x) mean(x < 0), 1),
             min_eigen = vapply(mats, function(R) min(eigen(R, symmetric = TRUE, only.values = TRUE)$values), 1))
}

evaluate_set <- function(pars, design, real, seed) {
  loss_parts(summarise_matrices(simulate_set(pars, design, seed)), real)
}

# Summaries from precomputed per-matrix pieces, for resampling the real matrices.
#   parts: list with r (list of off-diagonal vectors) and per (data.frame from summary_parts())
summary_parts <- function(mats) {
  p  <- vapply(mats, ncol, integer(1))
  r  <- lapply(mats, offdiag)
  ev <- lapply(mats, function(R) eigen(R, symmetric = TRUE, only.values = TRUE)$values)
  list(r = r,
       per = data.frame(bin = p_bins(p), mean_r = vapply(r, mean, 1), sd_r = vapply(r, sd, 1),
                        neg = vapply(r, function(x) mean(x < 0), 1),
                        kaiser = vapply(ev, function(e) sum(e > 1), 1) / p))
}
summarise_parts <- function(parts, idx = seq_along(parts$r)) {
  per <- parts$per[idx, ]; r <- parts$r[idx]
  pooled <- split(unlist(r), rep(per$bin, lengths(r)))
  list(r      = sapply(pooled, quantile, q_r),
       mean_r = sapply(split(per$mean_r, per$bin), quantile, q_mat),
       sd_r   = sapply(split(per$sd_r, per$bin), quantile, q_mat, na.rm = TRUE),
       neg    = sapply(split(per$neg, per$bin), mean),
       kaiser = sapply(split(per$kaiser, per$bin), mean))
}
