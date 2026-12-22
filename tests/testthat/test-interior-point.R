# Tests for the interior-point solver behind the fault localizer.

box_of <- function(R, delta) port:::.box_bounds(R, delta)

test_that("the largest margin matches the closed form for a free box", {
  # all cells free: the identity is best, with margin 1
  b <- box_of(diag(4), 1)
  o <- port:::.ipm_margin(b$lo, b$hi, b$off, sign_only = FALSE)
  expect_equal(o$t, 1, tolerance = 1e-6)
  # equicorrelated -0.5 +- 0.01 with p = 4: lambda_min = 1 + 3 r at r = -0.49
  R <- matrix(-0.5, 4, 4)
  diag(R) <- 1
  b <- box_of(R, 0.01)
  o <- port:::.ipm_margin(b$lo, b$hi, b$off, sign_only = FALSE)
  expect_equal(o$t, 1 + 3 * -0.49, tolerance = 1e-6)
  expect_gte(o$t_upper, 1 + 3 * -0.49)
  expect_identical(o$status, "infeasible")
})

test_that("cell endpoints match the closed form for a 3 x 3 matrix", {
  # r23 lies in r12 r13 +- sqrt((1 - r12^2)(1 - r13^2)); widest within rounding
  R <- matrix(c(1, 0.6, 0.7, 0.6, 1, 0, 0.7, 0, 1), 3, 3)
  d <- 0.005
  g <- expand.grid(a = 0.6 + c(-d, d), b = 0.7 + c(-d, d))
  half <- sqrt((1 - g$a^2) * (1 - g$b^2))
  iv <- implied_interval(R, c(2, 3), decimals = 2)
  expect_equal(iv$lo, min(g$a * g$b - half), tolerance = 1e-5)
  expect_equal(iv$hi, max(g$a * g$b + half), tolerance = 1e-5)
  # never outside the true interval
  expect_gte(iv$lo, min(g$a * g$b - half))
  expect_lte(iv$hi, max(g$a * g$b + half))
})

test_that("an endpoint of exactly 1 is reached", {
  # variables 1 and 2 relate to 3 in the same way, so r12 = 1 is possible
  R <- matrix(c(1, 0, 0.4, 0, 1, 0.4, 0.4, 0.4, 1), 3, 3)
  expect_identical(implied_interval(R, c(1, 2), decimals = 2)$hi, 1)
})

test_that("both answers are certified and agree with check_corr_psd()", {
  set.seed(3)
  n_inc <- 0L
  for (k in 1:40) {
    p <- sample(4:9, 1)
    R <- round(gen_clustered(p, n = 100), 2)
    ij <- sample(p, 2)
    R[ij[1], ij[2]] <- R[ij[2], ij[1]] <- round(runif(1, -0.95, 0.95), 2)
    b <- box_of(R, 0.005)
    o <- port:::.box_status(b$lo, b$hi, b$off)
    v <- check_corr_psd(R, decimals = 2, sdp = "never")$verdict
    if (o$status == "feasible") {
      expect_true(port:::.verify_psd(o$X))
      expect_true(all(abs(o$X - R) <= 0.005 + 1e-12))
      expect_false(v == "inconsistent")
    } else if (o$status == "infeasible") {
      n_inc <- n_inc + 1L
      bound <- port:::.matrix_witness_bound(b$lo, b$hi, b$off, o$witness_matrix)
      expect_lt(bound$B_upper, 0)
      expect_false(v == "consistent")
    }
  }
  expect_gt(n_inc, 5L)
})

test_that("a box in which nothing can vary does not break the solver", {
  R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
  b <- box_of(R, 0)
  o <- port:::.ipm_margin(b$lo, b$hi, b$off)
  expect_equal(o$t, min(eigen(R)$values))
  expect_identical(port:::.box_status(b$lo, b$hi, b$off)$status, "infeasible")
})

test_that("a 20-variable table with one flipped sign is localized", {
  set.seed(12)
  repeat {
    R <- round(gen_clustered(20, n = 300), 2)
    big <- which(abs(R) == max(abs(R[upper.tri(R)])) & upper.tri(R), arr.ind = TRUE)[1, ]
    R[big[1], big[2]] <- R[big[2], big[1]] <- -R[big[1], big[2]]
    if (check_corr_psd(R, decimals = 2)$verdict == "inconsistent") break
  }
  f <- localize_psd_fault(R, decimals = 2)
  cells <- vapply(f$evidence$sole_culprit_cells, function(x) paste(x$i, x$j), "")
  expect_true(paste(big[1], big[2]) %in% cells)
})
