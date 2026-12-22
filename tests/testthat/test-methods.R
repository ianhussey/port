# Print and summary methods across verdicts and modes.

test_that("disattenuation print covers common, per-variable and critical modes", {
  R <- matrix(c(1, 0.5, 0.4, 0.5, 1, 0.45, 0.4, 0.45, 1), 3, 3)
  hi <- matrix(c(1, 0.7, 0.7, 0.7, 1, 0.7, 0.7, 0.7, 1), 3, 3)
  bad <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
  cases <- list(
    common_ok = check_disattenuated_psd(R, 0.9, decimals = 2, reliability_decimals = 2),
    common_low = check_disattenuated_psd(hi, 0.5, decimals = 2, reliability_decimals = 2),
    common_implausible = check_disattenuated_psd(hi, 0.75, max_plausible_r = 0.9, decimals = 2, reliability_decimals = 2),
    per_variable = check_disattenuated_psd(R, c(0.8, 0.9, 0.7), decimals = 2, reliability_decimals = 2),
    per_variable_bad = check_disattenuated_psd(hi, c(0.5, 0.6, 0.5), decimals = 2, reliability_decimals = 2),
    critical = check_disattenuated_psd(R, NULL, decimals = 2),
    critical_high = check_disattenuated_psd(hi, NULL, max_plausible_r = 0.9, decimals = 2),
    observed_bad = check_disattenuated_psd(bad, 0.8, decimals = 2, reliability_decimals = 2)
  )
  for (nm in names(cases)) {
    expect_output(print(cases[[nm]]), "corr_disattenuation_check", info = nm)
  }
  expect_true(any(vapply(cases, function(x) identical(x$verdict, "inconsistent"), logical(1))))
})

test_that("corr_psd_fault print covers each localization verdict we can reach", {
  bad3 <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
  set.seed(1)
  L <- matrix(rnorm(20), 10, 2)
  R <- round(cov2cor(L %*% t(L) + diag(0.3, 10)), 2)
  ij <- which(abs(R) == max(abs(R[upper.tri(R)])) & upper.tri(R), arr.ind = TRUE)[1, ]
  R[ij[1], ij[2]] <- R[ij[2], ij[1]] <- -R[ij[1], ij[2]]
  for (f in list(
    localize_psd_fault(bad3, decimals = 2),
    localize_psd_fault(R, decimals = 2),
    localize_psd_fault(diag(3), decimals = 2),
    localize_psd_fault(matrix(c(1, 1.2, 1.2, 1), 2, 2), decimals = 2)
  )) {
    expect_output(print(f), "corr_psd_fault")
    expect_type(fault_evidence(f), "list")
  }
})

test_that("corr_psd_check print covers precheck, undecided and NA notes", {
  expect_output(print(check_corr_psd(matrix(c(1, 1.2, 1.2, 1), 2, 2), decimals = 2)), "INCONSISTENT")
  und <- matrix(-0.5, 3, 3)
  diag(und) <- 1 # exactly singular; delta = 0 leaves only this matrix
  expect_output(print(check_corr_psd(und, delta = 0, tau = 0.01, sdp = "never")), "UNDECIDED")
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- NA
  expect_output(print(check_corr_psd(R, decimals = 2)), "missing")
  expect_output(print(check_corr_psd(diag(3), rounding = "truncate", decimals = 2)), "truncate")
})

test_that("heterogeneous boxes reject impossible reported values in the precheck", {
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- 1.01
  res <- check_corr_psd(R, decimals = 2, rounding = "truncate")
  expect_identical(res$verdict, "inconsistent")
  expect_identical(res$tier, "precheck")
  expect_output(print(res), "INCONSISTENT")
})
