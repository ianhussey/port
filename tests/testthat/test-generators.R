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
                    "loadings", "L", "Phi", "rho_j", "mu_j", "params"))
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
