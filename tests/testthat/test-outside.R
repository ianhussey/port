# Values that no correlation can have are input errors, not findings.

table_with <- function(r) matrix(c(1, r, 0.2, r, 1, 0.1, 0.2, 0.1, 1), 3, 3)

test_that("every function stops at values outside -1 to 1", {
  for (r in c(1.2, 1.01, -1.3, 35, 2.12)) {
    R <- table_with(r)
    said <- "outside -1 to 1|decimal point|minus sign"
    expect_error(check_corr_psd(R, decimals = 2), said)
    expect_error(check_corr_psd(R, decimals = 2, rounding = "truncate"), said)
    expect_error(localize_psd_fault(R, decimals = 2), said)
    expect_error(inconsistent_triples(R, decimals = 2), said)
    expect_error(implied_interval(R, c(1, 2), decimals = 2), said)
    expect_error(excusable_delta(R), said)
    expect_error(check_witness(R, 1:3, decimals = 2), said)
    expect_error(disattenuate(R, 0.9), said)
    expect_error(
      check_disattenuated_psd(R, 0.9, decimals = 2, reliability_decimals = 2), said
    )
    expect_identical(check_corr_input(R, decimals = 2)$severity, "error")
  }
  expect_error(check_corr_psd(table_with(1.2), decimals = 2), "\\(1,2\\)")
})

test_that("1 and -1 are tested, with a warning", {
  for (r in c(1, -1)) {
    expect_warning(out <- check_corr_psd(table_with(r), decimals = 2), "exactly 1 or -1")
    expect_true(out$verdict %in% c("consistent", "inconsistent"))
  }
})

test_that("floating-point noise beyond 1 is not an error", {
  # cor() can give 1 + 2e-16 for two columns that are proportional
  R <- matrix(1 + 2 * .Machine$double.eps, 2, 2)
  diag(R) <- 1
  expect_identical(suppressWarnings(check_corr_psd(R, delta = 0))$verdict, "consistent")
})
