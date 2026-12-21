test_that("gen_model_error() checks its input", {
  skip_if_not_installed("fungible")
  expect_error(gen_model_error(diag(3)), "details = TRUE")
  d <- gen_clustered(6, seed = 1, details = TRUE)
  expect_error(gen_model_error(d, target_rmsea = NULL), "target")
})

test_that("gen_model_error() hits the target RMSEA and returns valid matrices", {
  skip_if_not_installed("fungible")
  d <- gen_clustered(10, seed = 3, details = TRUE)
  out <- gen_model_error(d, target_rmsea = 0.05, seed = 4, details = TRUE)
  expect_named(out, c("R", "R_pop_me", "R_pop", "rmsea", "cfi", "method", "n",
                      "seed", "rng_state", "noisemaker", "generator"))
  expect_s3_class(out, "corr_draw")
  expect_output(print(out), "RMSEA")
  expect_equal(out$rmsea, 0.05, tolerance = 1e-3)
  expect_identical(out$R, out$R_pop_me)
  expect_null(out$n)
  expect_equal(unname(diag(out$R_pop_me)), rep(1, 10))
  expect_true(isSymmetric(out$R_pop_me))
  expect_gt(min(eigen(out$R_pop_me, only.values = TRUE)$values), 0)
  expect_gt(max(abs(out$R_pop_me - d$R_pop)), 0)

  # Same seed, same draw; details does not change the matrix
  expect_identical(gen_model_error(d, target_rmsea = 0.05, seed = 4), out$R)

  # Sampling error
  s <- gen_model_error(d, target_rmsea = 0.05, n = 200, seed = 5, details = TRUE)
  expect_equal(s$n, 200)
  expect_false(identical(s$R, s$R_pop_me))
  expect_equal(unname(diag(s$R)), rep(1, 10))
})

test_that("gen_model_error() handles a single construct", {
  skip_if_not_installed("fungible")
  d <- gen_clustered(5, m = 1e6, seed = 2, details = TRUE)
  expect_equal(d$K, 1)
  R <- gen_model_error(d, target_rmsea = 0.04, seed = 1)
  expect_equal(dim(R), c(5, 5))
})
