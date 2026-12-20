# Stress-test variants of the clustered-constructs generator.
# Defined and compared with MetaBUS in 01_correlation_generators.qmd; used in 02_rounding_simulation.qmd.
# Both need gen_clustered() from functions/generators.R.

# Same as gen_clustered(), with a mean loading of .83 and precision 7.2 (loadings around
# Beta(6, 1.2) instead of Beta(1.37, 1.03)): tables of highly reliable, closely related measures.
gen_clustered_high_loadings <- function(p, n = "metabus") {
  gen_clustered(p, mu = 0.83, phi = 7.2, n = n)
}

# p - 1 variables from gen_clustered() with sampling error, plus one composite:
# the sum of 2 to 5 of them (a total score reported next to its subscales).
# The composite's sample correlations are computed exactly from the item covariance
# matrix, so the matrix is singular (smallest eigenvalue 0).
gen_clustered_composite <- function(p, n = "metabus") {
  q <- p - 1
  if (identical(n, "metabus")) n <- round(exp(rnorm(1, log(200), 0.88)))
  n <- max(n, q + 10)
  S <- rWishart(1, n - 1, gen_clustered(q))[, , 1]
  k <- if (q <= 2) 2 else sample(2:min(5, q), 1)
  wt <- numeric(q); wt[sample.int(q, k)] <- 1
  S_full <- rbind(cbind(S, S %*% wt), c(t(wt) %*% S, t(wt) %*% S %*% wt))
  cov2cor(S_full)
}
