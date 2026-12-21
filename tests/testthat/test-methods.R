# Print and summary methods across verdicts and modes, and the no-Rcsdp path.

test_that("disattenuation print covers common, per-variable and critical modes", {
  R <- matrix(c(1, 0.5, 0.4, 0.5, 1, 0.45, 0.4, 0.45, 1), 3, 3)
  hi <- matrix(c(1, 0.7, 0.7, 0.7, 1, 0.7, 0.7, 0.7, 1), 3, 3)
  bad <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
  cases <- list(
    common_ok = check_disattenuated_psd(R, 0.9),
    common_low = check_disattenuated_psd(hi, 0.5),
    common_implausible = check_disattenuated_psd(hi, 0.75, max_plausible_r = 0.9),
    per_variable = check_disattenuated_psd(R, c(0.8, 0.9, 0.7)),
    per_variable_bad = check_disattenuated_psd(hi, c(0.5, 0.6, 0.5)),
    critical = check_disattenuated_psd(R, NULL),
    critical_high = check_disattenuated_psd(hi, NULL, max_plausible_r = 0.9),
    observed_bad = check_disattenuated_psd(bad, 0.8)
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
    localize_psd_fault(bad3),
    localize_psd_fault(R),
    localize_psd_fault(diag(3)),
    localize_psd_fault(matrix(c(1, 1.2, 1.2, 1), 2, 2))
  )) {
    expect_output(print(f), "corr_psd_fault")
    expect_type(fault_evidence(f), "list")
  }
})

test_that("corr_psd_check print covers precheck, undecided and NA notes", {
  expect_output(print(check_corr_psd(matrix(c(1, 1.2, 1.2, 1), 2, 2))), "INCONSISTENT")
  und <- matrix(c(
    1, -0.24, -0.27, 0.80, -0.13,
    -0.24, 1, -0.16, -0.58, 0.18,
    -0.27, -0.16, 1, 0.32, 0.11,
    0.80, -0.58, 0.32, 1, -0.10,
    -0.13, 0.18, 0.11, -0.10, 1
  ), 5, 5, byrow = TRUE)
  expect_output(print(check_corr_psd(und, sdp = "never")), "UNDECIDED")
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- NA
  expect_output(print(check_corr_psd(R)), "missing")
  expect_output(print(check_corr_psd(diag(3), rounding = "truncate")), "truncate")
})

test_that("without Rcsdp the fallback is skipped with a note, never a verdict change", {
  local_mocked_bindings(.sdp_available = function() FALSE, .package = "port")
  und <- matrix(c(
    1, -0.24, -0.27, 0.80, -0.13,
    -0.24, 1, -0.16, -0.58, 0.18,
    -0.27, -0.16, 1, 0.32, 0.11,
    0.80, -0.58, 0.32, 1, -0.10,
    -0.13, 0.18, 0.11, -0.10, 1
  ), 5, 5, byrow = TRUE)
  res <- check_corr_psd(und)
  expect_identical(res$verdict, "undecided")
  expect_match(paste(res$note, collapse = " "), "Rcsdp")
  expect_error(check_corr_psd(diag(3), sdp = "always"), "Rcsdp")
  expect_false(port:::.sdp_enabled())
})

test_that("heterogeneous boxes reject impossible reported values in the precheck", {
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- 1.01
  res <- check_corr_psd(R, decimals = 2, rounding = "truncate")
  expect_identical(res$verdict, "inconsistent")
  expect_identical(res$tier, "precheck")
  expect_output(print(res), "INCONSISTENT")
})
