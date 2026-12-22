# Values that spreadsheets and PDFs change on the way into R.

total <- matrix(c(1, .30, .81, .30, 1, .81, .81, .81, 1), 3, 3)
minus <- matrix(c(1, .3, 2.12, .3, 1, .2, 2.12, .2, 1), 3, 3)

test_that("digits that Excel stores are not counted as decimals", {
  text <- matrix(sprintf("%.17g", total), 3)
  expect_true(any(nchar(text) > 15))
  expect_warning(chk <- check_corr_psd(text), "Excel")
  expect_identical(chk$verdict, "consistent")
  expect_identical(check_corr_input(text)$check, "false_digits")
  # one triangle, with the values below the diagonal
  text[upper.tri(text)] <- ""
  expect_warning(chk <- check_corr_psd(text), "false|Excel")
  expect_identical(chk$verdict, "consistent")
  expect_identical(check_corr_input(text)$cells, "(1,2), (1,3), (2,3)")
})

test_that("rounding false digits keeps the values", {
  x <- c("0.28999999999999998", "-8.9999999999999997E-2", "0.0050000000000000001",
    ".35", "0.123456789012345", "0.10", NA)
  out <- .round_false_digits(matrix(x, 1))
  expect_identical(as.vector(out),
    c("0.29", "-0.09", "0.005", ".35", "0.123456789012345", "0.10", NA))
  expect_identical(as.vector(attr(out, "false_digits")),
    c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  old <- options(OutDec = ",")
  on.exit(options(old))
  expect_identical(.round_false_digits(matrix(x[1], 1))[1], "0.29")
})

test_that("more than 15 decimals stop with an error everywhere", {
  D <- matrix(2, 3, 3)
  D[1, 2] <- D[2, 1] <- 17
  expect_error(check_corr_psd(total, decimals = 17), "no article prints")
  expect_error(check_corr_psd(total, decimals = D), "no article prints")
  expect_error(localize_psd_fault(total, decimals = 17), "no article prints")
  expect_error(inconsistent_triples(total, decimals = 17), "no article prints")
  expect_error(implied_interval(total, c(1, 2), decimals = 17), "no article prints")
  expect_error(check_witness(total, 1:3, decimals = 17), "no article prints")
  expect_error(
    check_disattenuated_psd(total, 0.9, decimals = 2, reliability_decimals = 17),
    "no article prints"
  )
  expect_identical(
    check_corr_psd_batch(list(total), decimals = 17, quiet = TRUE)$verdict, "error"
  )
  expect_identical(check_corr_psd(total, decimals = 2)$verdict, "consistent")
})

test_that("a minus sign read as a 2 is an input error, not a finding", {
  expect_error(check_corr_psd(minus, decimals = 2), "minus sign.*-0.12")
  expect_error(localize_psd_fault(minus, decimals = 2), "minus sign")
  expect_error(inconsistent_triples(minus, decimals = 2), "minus sign")
  gap <- minus
  gap[1, 2] <- gap[2, 1] <- NA
  expect_error(check_corr_psd(gap, decimals = 2), "minus sign")
  expect_identical(check_corr_input(minus, decimals = 2)$check, "minus_sign")
  # other impossible values are still a finding
  minus[1, 3] <- minus[3, 1] <- 1.12
  expect_identical(check_corr_psd(minus, decimals = 2)$verdict, "inconsistent")
})

test_that("results state what they assume", {
  R <- matrix(c(1, .9, .9, .9, 1, -.9, .9, -.9, 1), 3)
  expect_output(print(localize_psd_fault(R, decimals = 2)), "With more errors than that")
  expect_no_match(
    paste(capture.output(print(localize_psd_fault(diag(3), decimals = 2))), collapse = ""),
    "more errors"
  )
  bad <- check_disattenuated_psd(matrix(c(1, .72, .72, 1), 2), .6, decimals = 2,
    reliability_decimals = 2)
  expect_output(print(bad), "share items")
})

test_that("false digits are rounded, not cut off", {
  x <- sprintf("%.17g", seq(-999, 999) / 1000)
  expect_identical(
    as.numeric(as.vector(.round_false_digits(matrix(x, 1)))), seq(-999, 999) / 1000
  )
})

test_that("rounding a reliability on the diagonal gives a warning", {
  text <- matrix(c("0.81999999999999995", "0.29", "0.57", "0.29", "0.80", "0.35",
    "0.57", "0.35", "0.90"), 3)
  expect_warning(
    check_disattenuated_psd(text, reliability = "diagonal"), "rounded to 15 digits"
  )
  expect_warning(disattenuate(text, reliability = "diagonal"), "Cells: \\(1,1\\)")
})
