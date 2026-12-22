# .quick_margin() must agree with the interior-point solver, and its claims must
# carry certificates.

test_that("its bracket contains the solver's margin", {
  set.seed(21)
  for (p in c(3, 6, 12)) {
    for (R in list(gen_clustered(p, n = 60), gen_clustered_composite(max(p, 4), n = 60))) {
      b <- port:::.box_bounds(round(R, 2), 0.005)
      quick <- port:::.quick_margin(b$lo, b$hi, b$off, sign_only = FALSE, max_iter = 3000L)
      exact <- port:::.ipm_margin(b$lo, b$hi, b$off, sign_only = FALSE, tol = 1e-8)
      expect_lt(quick$t_upper - quick$t, 1e-4)
      expect_lte(quick$t, exact$t_upper + 1e-9)
      expect_gte(quick$t_upper, exact$t - 1e-9)
    }
  }
})

test_that("a feasible matrix and a refutation are both certified", {
  R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
  b <- port:::.box_bounds(R, 0.005)
  bad <- port:::.quick_margin(b$lo, b$hi, b$off)
  expect_identical(bad$status, "infeasible")
  expect_lt(port:::.matrix_witness_bound(b$lo, b$hi, b$off, bad$witness_matrix)$B_upper, 0)

  b <- port:::.box_bounds(abs(R) - 0.5 * (R != 1), 0.005)
  good <- port:::.quick_margin(b$lo, b$hi, b$off)
  expect_identical(good$status, "feasible")
  expect_true(port:::.verify_psd(good$X))
  expect_true(port:::.in_box_generic(good$X, b$lo, b$hi, b$off))
})

test_that("a box that is a single matrix is left to the other steps", {
  b <- port:::.box_bounds(diag(3), 0)
  expect_identical(port:::.quick_margin(b$lo, b$hi, b$off)$status, "undecided")
})

test_that("the critical reliability separates valid from invalid corrections", {
  set.seed(22)
  for (i in 1:5) {
    R <- round(gen_clustered(8, n = 80), 2)
    rho <- check_disattenuated_psd(R, decimals = 2)$thresholds$rho_inconsistent_box
    verdict <- function(rel) {
      check_disattenuated_psd(R, rel, decimals = 2, reliability_decimals = Inf)$verdict
    }
    expect_identical(verdict(rho - 1e-6), "inconsistent")
    expect_identical(verdict(min(rho + 2e-4, 1)), "consistent")
  }
})
