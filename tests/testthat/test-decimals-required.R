# The checks must not assume how many decimals a table was printed with.

test_that("every check stops without decimals or delta", {
  R <- matrix(c(1, 0.5, 0.4, 0.5, 1, 0.3, 0.4, 0.3, 1), 3, 3)
  msg <- "Set `decimals`"
  expect_error(check_corr_psd(R), msg)
  expect_error(check_witness(R, c(1, -1, -1)), msg)
  expect_error(localize_psd_fault(R), msg)
  expect_error(inconsistent_triples(R), msg)
  expect_error(implied_interval(R, cells = c(1, 2)), msg)
  expect_error(check_disattenuated_psd(R, 0.8, reliability_decimals = 2), msg)
  expect_error(check_disattenuated_psd(R), msg)
  # not one error per table, although on_error = "row" is the default
  expect_error(check_corr_psd_batch(list(R, R), quiet = TRUE), msg)
  expect_error(localize_psd_fault_batch(list(R, R), quiet = TRUE), msg)
})

test_that("delta replaces decimals, and a check object carries its precision", {
  R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
  chk <- check_corr_psd(R, delta = 0.005)
  expect_identical(chk$verdict, check_corr_psd(R, decimals = 2)$verdict)
  expect_identical(
    localize_psd_fault(chk)$verdict,
    localize_psd_fault(R, decimals = 2)$verdict
  )
  expect_identical(
    check_corr_psd_batch(list(R), delta = 0.005, quiet = TRUE)$verdict,
    "inconsistent"
  )
})

test_that("reliability_decimals is required only with reliabilities", {
  R <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  expect_error(
    check_disattenuated_psd(R, 0.8, decimals = 2),
    "Set `reliability_decimals`"
  )
  expect_error(
    check_disattenuated_psd(R, 0.8, decimals = 2, reliability_decimals = 1.5),
    "single non-negative integer"
  )
  expect_identical(check_disattenuated_psd(R, decimals = 2)$mode, "critical")
  expect_identical(
    check_disattenuated_psd(R, 0.8, decimals = 2, reliability_decimals = Inf)$verdict,
    "consistent"
  )
})
