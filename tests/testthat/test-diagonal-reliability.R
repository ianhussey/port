R_obs <- matrix(c(1, .60, .20, .60, 1, .15, .20, .15, 1), 3)
with_diagonal <- function(R, d) {
  diag(R) <- d
  R
}
check <- function(R, reliability = "diagonal", ...) {
  check_disattenuated_psd(R, reliability, decimals = 2, reliability_decimals = 2, ...)
}

test_that("reliabilities on the diagonal give the same result as a vector", {
  for (s in 1:20) {
    set.seed(s)
    R <- round(gen_clustered(6, n = 200), 2)
    rel <- round(stats::runif(6, 0.5, 0.95), 2)
    a <- check(with_diagonal(R, rel))
    b <- check(R, rel)
    expect_identical(a$verdict, b$verdict)
    expect_equal(a$disattenuated, b$disattenuated)
    expect_equal(a$thresholds, b$thresholds)
    expect_equal(disattenuate(with_diagonal(R, rel), "diagonal"), disattenuate(R, rel))
  }
})

test_that("a 1 and an empty cell leave a variable uncorrected", {
  rel <- c(.81, .74, 1)
  out <- check(with_diagonal(R_obs, c(.81, .74, NA)))
  expect_identical(out$reliability, rel)
  expect_identical(out$uncorrected, 3L)
  expect_equal(out$disattenuated, disattenuate(R_obs, rel))
  expect_identical(check(with_diagonal(R_obs, rel))$verdict, out$verdict)
  expect_output(print(out), "Not corrected.*variable\\(s\\) 3\\.")
  expect_identical(check(R_obs, rel)$uncorrected, 3L)
})

test_that("an unknown reliability cannot make a valid table inconsistent", {
  # Larger reliabilities only help, so 1 is the most lenient choice.
  for (s in 1:40) {
    set.seed(s)
    R <- round(gen_clustered(5, n = 100), 2)
    rel <- round(stats::runif(5, 0.4, 0.9), 2)
    full <- check(with_diagonal(R, rel))$verdict
    left_out <- check(with_diagonal(R, replace(rel, 2, NA)))$verdict
    if (left_out == "inconsistent") expect_identical(full, "inconsistent")
  }
  expect_true(TRUE)
})

test_that("it works with data frames, missing correlations and a sample size", {
  R <- with_diagonal(R_obs, c(.81, .74, NA))
  expect_identical(check(as.data.frame(R))$verdict, "consistent")
  R[1, 3] <- R[3, 1] <- NA
  expect_identical(check(R)$verdict, "consistent")
  R2 <- matrix(c(.7, .72, .72, .7), 2)
  expect_identical(check(R2)$verdict, "inconsistent")
  expect_identical(check(R2, n = 80, items = 4)$verdict, "within sampling error")
  R3 <- matrix(c(.7, .72, .2, .72, .7, .2, .2, .2, 1), 3)
  expect_identical(check(R3, n = 80, items = 4)$verdict, "within sampling error")
})

test_that("a diagonal without usable reliabilities is refused", {
  expect_error(check(R_obs), "holds no reliabilities")
  expect_error(check(with_diagonal(R_obs, NA)), "holds no reliabilities")
  expect_error(check(with_diagonal(R_obs, c(85, 74, 1))), "On the diagonal.*85 for .85")
  expect_error(check(with_diagonal(R_obs, c(-.8, .7, 1))), "On the diagonal")
  expect_error(
    check_disattenuated_psd(with_diagonal(R_obs, .8), "diagonal", decimals = 2),
    "reliability_decimals"
  )
  expect_error(disattenuate("a", "diagonal"), "square numeric")
})

test_that("other functions point to the option", {
  R <- with_diagonal(R_obs, .8)
  expect_error(check_corr_psd(R, decimals = 2), 'reliability = "diagonal"')
  R[1, 3] <- R[3, 1] <- NA
  expect_error(check_corr_psd(R, decimals = 2), 'reliability = "diagonal"')
  R <- with_diagonal(R_obs, .8)
  expect_identical(check_corr_input(R)$check, "diagonal")
  expect_identical(nrow(check_corr_input(R, reliability = "diagonal")), 0L)
  expect_identical(
    check_corr_input(with_diagonal(R_obs, 80), reliability = "diagonal")$check,
    "reliability_range"
  )
  expect_error(check_corr_psd(with_diagonal(R_obs, c(1, 1, 2)), decimals = 2),
    "= 2\\.$")
})
