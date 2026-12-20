# Shared generator functions.
# Sourced by 01_correlation_generators.qmd and 02_rounding_simulation.qmd.

offdiag <- function(R) R[upper.tri(R)]

gen_onion <- function(p, eta) {
  if (p == 1) return(matrix(1))
  clusterGeneration::genPositiveDefMat(dim = p, covMethod = "onion", eta = eta)$Sigma |>
    cov2cor()
}

# Clustered-constructs generator, hierarchical version (derived and calibrated in
# 00_dgp_justification.qmd on the port-consistent MetaBUS tables; the defaults are the
# final calibrated values, rounded).
#   m       : constructs K = 1 + Binomial(p - 1, 1/m); variables per construct grow with p towards m
#   mu, phi : loadings ~ Beta(mu_j * phi, (1 - mu_j) * phi), mu_j = table's own mean loading
#   pi_rev  : probability a variable is reverse-keyed
#   rho, w  : construct correlations Phi = (1 - w) * J(rho_j) + w * onion(K, eta = 1)
#   s_rho, s_mu : between-table SD (logit scale) of rho_j and mu_j; 0 gives the fixed version
#   n       : NULL = population matrix; "metabus" = n ~ log-normal(median 200, SD log .88);
#             a number = that n. n is floored at p + 10. Sampling error by a Wishart draw.
gen_clustered <- function(p, m = 5, mu = 0.55, phi = 2.6, pi_rev = 0.09,
                          rho = 0.56, w = 0.69, s_rho = 1.01, s_mu = 0.12, n = NULL) {
  rho_j  <- plogis(qlogis(rho) + rnorm(1, 0, s_rho))           # this table's construct-correlation level
  mu_j   <- min(max(plogis(qlogis(mu) + rnorm(1, 0, s_mu)), 0.02), 0.98)  # this table's mean loading
  K      <- 1 + rbinom(1, p - 1, 1 / m)                         # number of constructs
  cl     <- sample.int(K, p, replace = TRUE)                    # construct membership
  lambda <- pmin(rbeta(p, mu_j * phi, (1 - mu_j) * phi), 0.99) * ifelse(runif(p) < pi_rev, -1, 1)

  Phi <- matrix(rho_j, K, K); diag(Phi) <- 1
  if (K > 1) Phi <- (1 - w) * Phi + w * gen_onion(K, eta = 1)

  L <- matrix(0, p, K); L[cbind(seq_len(p), cl)] <- lambda
  R <- L %*% Phi %*% t(L); diag(R) <- 1

  if (identical(n, "metabus")) n <- round(exp(rnorm(1, log(200), 0.88)))
  if (!is.null(n)) {
    n <- max(n, p + 10)
    R <- cov2cor(rWishart(1, n - 1, R)[, , 1])
  }
  R
}
