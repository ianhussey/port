# Tests for the sampling-error check of check_disattenuated_psd().

two <- function(r) matrix(c(1, r, r, 1), 2, 2)

test_that("a small excess is within sampling error in a small sample only", {
  small <- check_disattenuated_psd(two(0.72), reliability = 0.7, n = 80, items = 4, decimals = 2, reliability_decimals = 2)
  expect_identical(small$verdict, "within sampling error")
  expect_true(small$sampling$explains)
  expect_true(small$forward$range_inconsistent) # still invalid as such
  large <- check_disattenuated_psd(two(0.72), reliability = 0.7, n = 50000, items = 4, decimals = 2, reliability_decimals = 2)
  expect_identical(large$verdict, "inconsistent")
  expect_lt(large$sampling$p_value, 0.01)
})

test_that("a large excess is not within sampling error", {
  o <- check_disattenuated_psd(two(0.9), reliability = 0.5, n = 200, decimals = 2, reliability_decimals = 2)
  expect_identical(o$verdict, "inconsistent")
})

test_that("without n, or with a valid matrix, nothing changes", {
  expect_identical(check_disattenuated_psd(two(0.72), 0.7, decimals = 2, reliability_decimals = 2)$verdict, "inconsistent")
  expect_null(check_disattenuated_psd(two(0.72), 0.7, decimals = 2, reliability_decimals = 2)$sampling)
  o <- check_disattenuated_psd(two(0.3), 0.7, n = 100, decimals = 2, reliability_decimals = 2)
  expect_identical(o$verdict, "consistent")
  expect_null(o$sampling)
})

test_that("an inconsistent observed matrix is never excused", {
  R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
  o <- check_disattenuated_psd(R, 0.9, n = 10, decimals = 2, reliability_decimals = 2)
  expect_identical(o$verdict, "inconsistent")
  expect_null(o$sampling)
})

test_that("the draws match an item-level simulation", {
  skip_on_cran()
  # two scales of four parallel items, constructs correlating .9, n = 100
  n <- 100
  k <- 4
  lam <- 0.7
  rel <- k * lam^2 / (1 + (k - 1) * lam^2)
  set.seed(5)
  item_level <- replicate(4000, {
    z <- rnorm(n)
    f <- cbind(z, 0.9 * z + sqrt(1 - 0.81) * rnorm(n))
    s <- lapply(1:2, function(j) lam * f[, j] + sqrt(1 - lam^2) * matrix(rnorm(n * k), n))
    a <- vapply(s, function(x) {
      k / (k - 1) * (1 - sum(apply(x, 2, var)) / var(rowSums(x)))
    }, numeric(1))
    1 - abs(cor(rowSums(s[[1]]), rowSums(s[[2]]))) / sqrt(prod(a))
  })
  P <- two(0.9 * rel)
  draws <- port:::.corrected_eigen_draws(P, rep(rel, 2), n, k, 4000)
  q <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  expect_lt(max(abs(quantile(draws, q) - quantile(item_level, q))), 0.02)
})

test_that("valid samples are rarely called inconsistent", {
  skip_on_cran()
  set.seed(6)
  D <- matrix(1, 4, 4) # four measures of one construct: the hardest case
  rel <- 0.8
  P <- D * rel
  diag(P) <- 1
  U <- chol(P)
  n <- 150
  bad <- replicate(60, {
    S <- crossprod(matrix(rnorm(n * 4), n) %*% U) / n
    df <- (n - 1) * 3
    a <- 1 - (1 - rel) * rchisq(4, df) / df / diag(S)
    o <- check_disattenuated_psd(round(cov2cor(S), 2), round(a, 2), n = n, items = 4, decimals = 2, reliability_decimals = 2)
    c(o$forward$psd_inconsistent, o$verdict == "inconsistent")
  })
  expect_gt(mean(bad[1, ]), 0.5) # most are invalid as they stand
  expect_lte(sum(bad[2, ]), 3) # 60 * .01 expected at most; P(> 3) < .01
})

test_that("the caller's random numbers and results are reproducible", {
  set.seed(1)
  a <- runif(2)
  set.seed(1)
  x <- runif(1)
  o1 <- check_disattenuated_psd(two(0.72), 0.7, n = 80, decimals = 2, reliability_decimals = 2)
  expect_identical(c(x, runif(1)), a)
  o2 <- check_disattenuated_psd(two(0.72), 0.7, n = 80, decimals = 2, reliability_decimals = 2)
  expect_identical(o1$sampling$p_value, o2$sampling$p_value)
})

test_that("two items allow for more sampling error than ten", {
  p2 <- check_disattenuated_psd(two(0.8), 0.7, n = 100, items = 2, decimals = 2, reliability_decimals = 2)$sampling$p_value
  p10 <- check_disattenuated_psd(two(0.8), 0.7, n = 100, items = 10, decimals = 2, reliability_decimals = 2)$sampling$p_value
  expect_gt(p2, p10)
})

test_that("missing cells and per-variable settings are accepted", {
  R <- matrix(0.75, 4, 4)
  diag(R) <- 1
  R[1, 4] <- R[4, 1] <- NA
  o <- check_disattenuated_psd(R, c(0.7, 0.7, 0.75, 0.7), n = 60, items = c(3, 4, 5, 6), decimals = 2, reliability_decimals = 2)
  expect_identical(o$verdict, "within sampling error")
})

test_that("the settings are validated", {
  expect_error(check_disattenuated_psd(two(0.5), 0.7, n = 2, decimals = 2, reliability_decimals = 2), "larger than the number")
  expect_error(check_disattenuated_psd(two(0.5), 0.7, n = c(50, 60), decimals = 2, reliability_decimals = 2), "single sample size")
  expect_error(check_disattenuated_psd(two(0.5), 0.7, n = 50, items = 1, decimals = 2, reliability_decimals = 2), "at least 2")
  expect_error(check_disattenuated_psd(two(0.5), 0.7, items = 4, decimals = 2, reliability_decimals = 2), "together with")
  expect_error(
    check_disattenuated_psd(two(0.5), 0.7, n = 50, sampling_level = 2, decimals = 2, reliability_decimals = 2),
    "sampling_level"
  )
})

test_that("the print method reports the sampling check", {
  expect_output(
    print(check_disattenuated_psd(two(0.72), 0.7, n = 80, items = 4, decimals = 2, reliability_decimals = 2)),
    "Sampling error can explain this"
  )
  expect_output(print(check_disattenuated_psd(two(0.72), 0.7, decimals = 2, reliability_decimals = 2)), "give `n` to check")
})
