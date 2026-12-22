# Missing cells and pass-through arguments outside check_corr_psd().

na_matrix <- function() {
  R <- matrix(c(
    1, 0.9, 0.9, 0.5,
    0.9, 1, -0.9, 0,
    0.9, -0.9, 1, 0,
    0.5, 0, 0, 1
  ), 4, 4)
  R[1, 4] <- R[4, 1] <- NA
  R
}

test_that("excusable_delta accepts NA cells and treats them as free", {
  R <- na_matrix()
  w <- excusable_delta(R)
  expect_gt(w, 0.005) # the (1,2,3) triangle is inconsistent whatever r14 is
  # same as the complete 3x3 block: the free cell cannot help
  expect_equal(w, excusable_delta(R[1:3, 1:3]), tolerance = 1e-4)
  # a consistent matrix with a missing cell is excusable at zero
  G <- diag(4)
  G[1, 2] <- G[2, 1] <- 0.3
  G[3, 4] <- G[4, 3] <- NA
  expect_equal(excusable_delta(G), 0)
})

test_that("excusable_delta never exceeds delta for a matrix not called inconsistent", {
  set.seed(5)
  for (t in seq_len(n_reps(30, cran = 5L))) {
    p <- sample(3:7, 1)
    L <- matrix(rnorm(p * 2), p, 2)
    S <- cov2cor(L %*% t(L) + diag(0.02, p))
    R <- round(S, 2)
    v <- check_corr_psd(R, decimals = 2)$verdict
    w <- excusable_delta(R)
    expect_identical(w > 0.005, identical(v, "inconsistent"), info = paste("trial", t))
  }
})

test_that("inconsistent_triples accepts NA cells and skips triples containing them", {
  R <- na_matrix()
  tr <- inconsistent_triples(R, decimals = 2)
  expect_equal(nrow(tr), 1L)
  expect_equal(unlist(tr[1, c("i", "j", "k")]), c(i = 1L, j = 2L, k = 3L))
})

test_that("check_corr_psd_batch passes rounding through", {
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- 0.5
  out <- check_corr_psd_batch(list(a = R), rounding = "truncate", quiet = TRUE, decimals = 2)
  expect_identical(out$verdict, "consistent")
  expect_error(check_corr_psd_batch(list(a = R), rounding = "bogus", decimals = 2))
})

test_that("implied_interval rejects a malformed cells argument clearly", {
  R <- na_matrix()
  expect_error(implied_interval(R, 1, 2), "2-column")
})

test_that("localize_psd_fault handles p = 2", {
  R <- matrix(c(1, 1.2, 1.2, 1), 2, 2)
  f <- localize_psd_fault(R, decimals = 2)
  expect_s3_class(f, "corr_psd_fault")
  expect_false(identical(f$verdict, "none"))
})

test_that("NaN and Inf are rejected in matrices with missing cells", {
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- NA
  R[1, 3] <- R[3, 1] <- NaN
  expect_error(check_corr_psd(R, decimals = 2), "NaN")
  expect_error(excusable_delta(R), "NaN")
})

test_that("small asymmetry is symmetrized with a warning when cells are missing", {
  R <- matrix(c(1, 0.3, NA, 0.3, 1, 0.2, NA, 0.2, 1), 3, 3)
  R[1, 2] <- 0.3 + 5e-7
  expect_warning(res <- check_corr_psd(R, decimals = 2), "symmetrizing")
  expect_identical(res$verdict, "consistent")
  R[1, 2] <- 0.31
  expect_error(check_corr_psd(R, decimals = 2), "not symmetric")
})

test_that("implied_interval rejects out-of-range cells and excusable_delta bad tol", {
  R <- diag(3)
  expect_error(implied_interval(R, c(1, 5), decimals = 2), "1..3")
  expect_error(excusable_delta(R, tol = 0), "tol")
  expect_error(excusable_delta(R, tol = -1), "tol")
})
