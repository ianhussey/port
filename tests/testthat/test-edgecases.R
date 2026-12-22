test_that("non-square / non-numeric input errors", {
  expect_error(check_corr_psd(matrix(1, 2, 3), decimals = 2), "square")
  expect_error(check_corr_psd("not a matrix", decimals = 2), "numeric matrix")
})

test_that("p < 2 errors", {
  expect_error(check_corr_psd(matrix(1, 1, 1), decimals = 2), "at least 2")
})

test_that("symmetric NA off-diagonals are freed; NA diagonal / asymmetric NA error", {
  # a symmetric NA off-diagonal is now a supported "missing cell": freed to
  # [-1, 1], with the verdict holding for every value it could take
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- NA
  res <- check_corr_psd(R, decimals = 2)
  expect_equal(res$verdict, "consistent")
  expect_false(isTRUE(attr(res, "uniform_box")))

  # NA on the diagonal errors
  Rd <- diag(3)
  Rd[2, 2] <- NA
  expect_error(check_corr_psd(Rd, decimals = 2), "Diagonal")

  # asymmetric NA errors
  Ra <- diag(3)
  Ra[1, 2] <- NA
  Ra[2, 1] <- 0.2
  expect_error(check_corr_psd(Ra, decimals = 2), "symmetric")
})

test_that("non-unit diagonal errors", {
  R <- diag(3)
  R[2, 2] <- 1.2
  expect_error(check_corr_psd(R, decimals = 2), "Diagonal")
})

test_that("asymmetry is an error, apart from floating-point noise", {
  R <- matrix(c(1, 0.3, 0.2, 0.30005, 1, 0.25, 0.2, 0.25, 1), 3, 3)
  expect_error(check_corr_psd(R, decimals = 2), "not symmetric.*\\(1,2\\)")
  R[1, 2] <- 0.3 + 1e-12
  expect_no_warning(res <- check_corr_psd(R, decimals = 2))
  expect_equal(res$verdict, "consistent")
  gap <- R
  gap[1, 3] <- gap[3, 1] <- NA
  expect_equal(check_corr_psd(gap, decimals = 2)$verdict, "consistent")
  gap[1, 2] <- 0.31
  expect_error(check_corr_psd(gap, decimals = 2), "not symmetric")
})

test_that("data frames are accepted", {
  df <- as.data.frame(diag(3))
  expect_equal(check_corr_psd(df, decimals = 2)$verdict, "consistent")
})

test_that("invalid decimals / delta / tau error", {
  expect_error(check_corr_psd(diag(3), decimals = -1), "non-negative integer")
  expect_error(check_corr_psd(diag(3), decimals = 1.5), "non-negative integer")
  expect_error(check_corr_psd(diag(3), delta = -0.1), "non-negative finite")
  expect_error(check_corr_psd(diag(3), tau = -1, decimals = 2), "non-negative finite")
})

test_that("delta overrides decimals", {
  R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
  res <- check_corr_psd(R, decimals = 2, delta = 0.5)
  expect_equal(res$delta, 0.5)
})
