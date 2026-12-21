is_corr <- function(R, tol = 1e-10) {
  is.matrix(R) && nrow(R) == ncol(R) && isSymmetric(R, tol = tol) &&
    all(abs(diag(R) - 1) < tol) && all(abs(R) <= 1 + tol)
}
min_eig <- function(R) min(eigen(R, symmetric = TRUE, only.values = TRUE)$values)

test_that("gen_onion returns correlation matrices and matches clusterGeneration", {
  expect_identical(gen_onion(1), matrix(1))
  for (p in c(2, 3, 8)) {
    R <- gen_onion(p, eta = 1)
    expect_true(is_corr(R))
    expect_gt(min_eig(R), 0)
  }
  skip_if_not_installed("clusterGeneration")
  for (p in c(2, 3, 9)) for (eta in c(0.5, 1, 4)) {
    set.seed(p + eta)
    a <- stats::cov2cor(clusterGeneration::genPositiveDefMat(
      dim = p, covMethod = "onion", eta = eta)$Sigma)
    ra <- runif(1)
    set.seed(p + eta)
    b <- gen_onion(p, eta = eta)
    rb <- runif(1)
    expect_identical(b, a)
    expect_identical(rb, ra)   # same random number stream afterwards
  }
})

test_that("gen_clustered returns valid population and sampled matrices", {
  set.seed(1)
  for (p in c(1, 2, 5, 25)) {
    R <- gen_clustered(p)
    expect_true(is_corr(R))
    expect_equal(dim(R), c(p, p))
    if (p > 1) expect_gt(min_eig(R), 0)
    S <- gen_clustered(p, n = "metabus")
    expect_true(is_corr(S))
    if (p > 1) expect_gt(min_eig(S), 0)
  }
})

test_that("details = TRUE returns the same draw with everything behind it", {
  set.seed(2); x <- gen_clustered(12, n = 150); r1 <- runif(1)
  set.seed(2); d <- gen_clustered(12, n = 150, details = TRUE); r2 <- runif(1)
  expect_identical(d$R, x)
  expect_identical(r2, r1)
  expect_named(d, c("R", "R_pop", "n", "seed", "rng_state", "K", "cluster",
                    "loadings", "L", "Phi", "rho_j", "mu_j", "params", "generator"))
  expect_s3_class(d, "corr_draw")
  expect_output(print(d), "gen_clustered")
  expect_equal(d$n, 150)
  expect_null(d$seed)
  expect_equal(dim(d$L), c(12, d$K))
  expect_equal(dim(d$Phi), c(d$K, d$K))
  expect_true(all(d$cluster %in% seq_len(d$K)))
  expect_identical(d$L[cbind(1:12, d$cluster)], d$loadings)
  R_pop <- d$L %*% d$Phi %*% t(d$L); diag(R_pop) <- 1
  expect_equal(d$R_pop, R_pop)
  expect_true(d$rho_j > 0 && d$rho_j < 1)
  expect_true(d$mu_j >= 0.02 && d$mu_j <= 0.98)

  pop <- gen_clustered(6, details = TRUE)
  expect_null(pop$n)
  expect_identical(pop$R, pop$R_pop)
})

test_that("seed and rng_state reproduce a draw", {
  a <- gen_clustered(15, n = "metabus", seed = 9)
  d <- gen_clustered(15, n = "metabus", seed = 9, details = TRUE)
  expect_identical(d$R, a)
  expect_identical(d$seed, 9)

  set.seed(3)
  d2 <- gen_clustered(10, n = "metabus", details = TRUE)
  assign(".Random.seed", d2$rng_state, envir = globalenv())
  expect_identical(gen_clustered(10, n = "metabus"), d2$R)
})

test_that("stress variants behave as documented", {
  set.seed(4)
  H <- gen_clustered_high_loadings(10, details = TRUE)
  expect_equal(H$params$mu, 0.83)
  expect_equal(H$params$phi, 7.2)
  expect_true(is_corr(H$R))

  set.seed(5); x <- gen_clustered_composite(10); r1 <- runif(1)
  set.seed(5); C <- gen_clustered_composite(10, details = TRUE); r2 <- runif(1)
  expect_identical(C$R, x)
  expect_identical(r2, r1)
  expect_true(is_corr(C$R, tol = 1e-8))
  expect_lt(abs(min_eig(C$R)), 1e-8)        # singular by construction
  expect_true(length(C$composite_of) >= 2 && length(C$composite_of) <= 5)
  expect_equal(C$items$K, ncol(C$items$Phi))
  expect_true(is_corr(gen_clustered_composite(3)))
})

test_that("generators reject bad input", {
  expect_error(gen_clustered(0), "`p`")
  expect_error(gen_clustered(2.5), "`p`")
  expect_error(gen_clustered(5, n = "lots"), "`n`")
  expect_error(gen_onion(3, eta = 0), "`eta`")
  expect_error(gen_clustered_composite(2), "`p`")
  expect_error(gen_clustered_composite(5, n = NULL), "`n`")
})

test_that("gen_clustered(mean_r = ) hits the population mean exactly", {
  set.seed(11)
  for (p in c(2, 3, 8, 20)) for (t in c(0.05, 0.15, 0.3)) {
    d <- suppressWarnings(gen_clustered(p, mean_r = t, details = TRUE))
    expect_true(is_corr(d$R_pop))
    expect_gt(min_eig(d$R_pop), 0)
    expect_equal(mean(d$R_pop[upper.tri(d$R_pop)]), t, tolerance = 1e-8)
    expect_equal(d$mean_r_pop, t, tolerance = 1e-8)
    expect_identical(d$params$mean_r, t)
    expect_gte(d$candidates, 20)
    # structure is internally consistent
    L <- d$L
    R2 <- L %*% d$Phi %*% t(L); diag(R2) <- 1
    expect_equal(R2, d$R_pop)
  }
})

test_that("gen_clustered(mean_r = ) is reproducible and adds sampling error", {
  a <- gen_clustered(10, mean_r = 0.2, n = 150, seed = 5, details = TRUE)
  b <- gen_clustered(10, mean_r = 0.2, n = 150, seed = 5, details = TRUE)
  expect_identical(a$R, b$R)
  expect_identical(a$n, 150)
  expect_false(isTRUE(all.equal(a$R, a$R_pop)))
  assign(".Random.seed", a$rng_state, envir = globalenv())
  expect_identical(gen_clustered(10, mean_r = 0.2, n = 150), a$R)
  # default draws are unchanged by the new arguments
  set.seed(3); x <- gen_clustered(7, n = 80)
  set.seed(3); y <- gen_clustered(7, n = 80, mean_r = NULL)
  expect_identical(x, y)
})

test_that("gen_clustered(mean_r = ) matches rejection sampling", {
  skip_on_cran()
  # Brute force: unconditional draws whose mean is near the target.
  set.seed(21)
  p <- 6; t <- 0.15
  rej <- numeric(0)
  while (length(rej) < 400) {
    d <- gen_clustered(p, details = TRUE)
    r <- d$R_pop[upper.tri(d$R_pop)]
    if (abs(mean(r) - t) < 0.005) rej <- c(rej, stats::sd(r))
  }
  sir <- replicate(400, {
    R <- gen_clustered(p, mean_r = t)
    stats::sd(R[upper.tri(R)])
  })
  expect_lt(abs(mean(sir) - mean(rej)), 0.02)
  expect_gt(stats::ks.test(sir, rej)$p.value, 0.001)
})

test_that("gen_clustered(mean_r = ) warns or stops outside the calibrated region", {
  set.seed(2)
  expect_warning(d <- gen_clustered(40, mean_r = 0.35, details = TRUE), "calibrated")
  expect_gt(d$percentile, 99)
  set.seed(3); a <- runif(1); set.seed(3); port:::mean_r_reference(9, list(m = 4, mu = .5, phi = 3, pi_rev = .1, rho = .5, w = .7, s_rho = .5, s_mu = .3)); expect_identical(runif(1), a)
  expect_error(gen_clustered(30, mean_r = -0.3, max_tries = 40), "far outside")
  expect_error(gen_clustered(1, mean_r = 0.1), "at least 2")
  expect_error(gen_clustered(5, mean_r = 1), "between -1 and 1")
  expect_error(gen_clustered(5, mean_r = c(.1, .2)), "between -1 and 1")
  expect_error(gen_clustered(5, mean_r = .1, max_tries = 0), "max_tries")
})

test_that("mean_r works with fixed table-level levels and the high-loading variant", {
  set.seed(4)
  d <- gen_clustered(8, mean_r = 0.2, s_rho = 0, details = TRUE)
  expect_equal(d$mean_r_pop, 0.2, tolerance = 1e-8)
  expect_true(is.na(d$z_rho))
  d <- gen_clustered(8, mean_r = 0.2, s_mu = 0, details = TRUE)
  expect_equal(d$mean_r_pop, 0.2, tolerance = 1e-8)
  expect_true(is.na(d$z_mu))
  R <- suppressWarnings(gen_clustered_high_loadings(8, n = NULL, mean_r = 0.4))
  expect_equal(mean(R[upper.tri(R)]), 0.4, tolerance = 1e-8)
})

test_that("API consistency: n defaults, seed in gen_onion, ... in the composite", {
  expect_null(gen_clustered_high_loadings(6, details = TRUE)$n)
  expect_identical(gen_onion(5, seed = 3), gen_onion(5, seed = 3))
  set.seed(1); a <- gen_onion(5); set.seed(1); b <- gen_onion(5, seed = NULL)
  expect_identical(a, b)
  d <- gen_clustered_composite(6, n = 300, seed = 1, details = TRUE, mu = 0.8, s_mu = 0)
  expect_equal(d$items$mu_j, 0.8)
  expect_s3_class(d, "corr_draw")
})

test_that("raising a supplied n gives a warning, drawing a small one does not", {
  expect_warning(gen_clustered(40, n = 30, seed = 1), "p \\+ 10")
  expect_no_warning(gen_clustered(40, n = 50, seed = 1))
  for (s in 1:20) {
    expect_no_warning(gen_clustered(40, n = "metabus", seed = s))
  }
})
