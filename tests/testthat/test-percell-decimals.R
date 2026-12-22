# One number of decimals per cell (and per reliability).

triad <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)

# The check inside the result records which path was taken; the rest must agree.
expect_same_fault <- function(a, b) {
  a$base_check <- b$base_check <- NULL
  expect_equal(a, b)
}

mixed_table <- function(p = 6, seed = 1) {
  # A singular correlation matrix, half its cells printed to 2 decimals and half
  # to 3: consistent by construction, not PSD as printed.
  set.seed(seed)
  L <- matrix(stats::rnorm(p * 3), p)
  R0 <- stats::cov2cor(L %*% t(L))
  D <- matrix(2, p, p)
  D[upper.tri(D)] <- sample(2:3, p * (p - 1) / 2, replace = TRUE)
  D[lower.tri(D)] <- t(D)[lower.tri(D)]
  R <- R0
  for (k in seq_along(R)) R[k] <- round(R0[k], D[k])
  R[lower.tri(R)] <- t(R)[lower.tri(R)]
  diag(R) <- 1
  list(R = R, D = D, R0 = R0)
}

test_that("a constant matrix of decimals gives the results of one number", {
  D <- matrix(2, 3, 3)
  for (rule in c("nearest", "truncate", "floor", "ceiling")) {
    expect_same_fault(
      localize_psd_fault(triad, decimals = D, rounding = rule),
      localize_psd_fault(triad, decimals = 2, rounding = rule)
    )
    expect_equal(
      inconsistent_triples(triad, decimals = D, rounding = rule),
      inconsistent_triples(triad, decimals = 2, rounding = rule)
    )
    expect_equal(
      implied_interval(triad, c(1, 2), decimals = D, rounding = rule),
      implied_interval(triad, c(1, 2), decimals = 2, rounding = rule)
    )
  }
  expect_same_fault(
    localize_psd_fault(triad, delta = matrix(0.005, 3, 3)),
    localize_psd_fault(triad, delta = 0.005)
  )
  R <- matrix(c(1, 0.7, 0.2, 0.7, 1, 0.6, 0.2, 0.6, 1), 3, 3)
  rel <- c(0.7, 0.8, 0.6)
  a <- check_disattenuated_psd(
    R, rel, decimals = D, reliability_decimals = c(2, 2, 2)
  )
  b <- check_disattenuated_psd(R, rel, decimals = 2, reliability_decimals = 2)
  inputs <- c("decimals", "reliability_decimals")
  expect_equal(a[setdiff(names(a), inputs)], b[setdiff(names(b), inputs)])
})

test_that("valid tables with mixed decimals are never localized", {
  for (seed in 1:10) {
    x <- mixed_table(seed = seed)
    expect_false(
      check_corr_psd(x$R, decimals = x$D)$verdict == "inconsistent"
    )
    expect_equal(localize_psd_fault(x$R, decimals = x$D)$verdict, "none")
    expect_equal(nrow(inconsistent_triples(x$R, decimals = x$D)), 0L)
    iv <- implied_interval(x$R, c(1, 2), decimals = x$D)
    expect_equal(iv$status, "feasible")
    expect_lte(iv$lo, x$R0[1, 2] + 1e-6)
    expect_gte(iv$hi, x$R0[1, 2] - 1e-6)
    expect_equal(iv$box_hi - iv$box_lo, 10^(-x$D[1, 2]))
  }
})

test_that("each cell's own precision decides the result", {
  # Consistent if cell (1, 2) has 1 decimal, not if it has 3.
  R <- matrix(c(1, 0.9, 0.9, 0.9, 1, 0.57, 0.9, 0.57, 1), 3, 3)
  D <- matrix(3, 3, 3)
  fault <- localize_psd_fault(R, decimals = D)
  expect_false(fault$verdict == "none")
  expect_equal(nrow(inconsistent_triples(R, decimals = D)), 1L)
  D[1, 2] <- D[2, 1] <- 1
  expect_equal(localize_psd_fault(R, decimals = D)$verdict, "none")
  expect_equal(nrow(inconsistent_triples(R, decimals = D)), 0L)
})

test_that("the localizer takes check results with mixed decimals", {
  J <- matrix(0.057, 5, 5)
  diag(J) <- 1
  J[1:3, 1:3] <- c(1, 0.91, 0.913, 0.91, 1, -0.887, 0.913, -0.887, 1)
  D <- matrix(3, 5, 5)
  D[1, 2] <- D[2, 1] <- 2
  fault <- localize_psd_fault(check_corr_psd(J, decimals = D))
  expect_equal(fault, localize_psd_fault(J, decimals = D))
  expect_true(fault$mixed)
  expect_equal(fault$delta, 0.005)
  expect_output(print(fault), "delta up to 0.005", fixed = TRUE)
  expect_output(print(check_corr_psd(J, decimals = D)), "up to 0.005")
  # The equal half-width that would make the table valid, whatever the mix
  expect_equal(fault$severity$excusable_delta, excusable_delta(J), tolerance = 1e-4)
  out <- localize_psd_fault_batch(list(J), decimals = D, quiet = TRUE)
  expect_equal(out$verdict, fault$verdict)
})

test_that("check_disattenuated_psd() uses each cell's and reliability's precision", {
  R <- matrix(c(1, 0.70, 0.2, 0.70, 1, 0.6, 0.2, 0.6, 1), 3, 3)
  rel <- c(0.7, 0.7, 0.9)
  D <- matrix(2, 3, 3)
  D[1, 2] <- D[2, 1] <- 1
  coarse <- check_disattenuated_psd(R, rel, decimals = 1, reliability_decimals = 2)
  fine <- check_disattenuated_psd(R, rel, decimals = 2, reliability_decimals = 2)
  mixed <- check_disattenuated_psd(R, rel, decimals = D, reliability_decimals = 2)
  expect_gte(mixed$thresholds$rho_inconsistent_box, coarse$thresholds$rho_inconsistent_box)
  expect_lte(mixed$thresholds$rho_inconsistent_box, fine$thresholds$rho_inconsistent_box)
  # A valid table: a singular construct matrix, attenuated, then rounded
  for (seed in 1:10) {
    x <- mixed_table(seed = seed)
    set.seed(seed)
    true_rel <- stats::runif(6, 0.6, 0.95)
    dr <- rep(1:3, 2)
    A <- x$R0 * sqrt(outer(true_rel, true_rel))
    for (k in seq_along(A)) A[k] <- round(A[k], x$D[k])
    A[lower.tri(A)] <- t(A)[lower.tri(A)]
    diag(A) <- 1
    rel_printed <- mapply(round, true_rel, dr)
    out <- suppressWarnings(check_disattenuated_psd(
      A, rel_printed, decimals = x$D, reliability_decimals = dr
    ))
    expect_equal(out$verdict, "consistent")
  }
  # Exact for one variable, rounded for the others
  expect_no_error(
    check_disattenuated_psd(R, rel, decimals = D, reliability_decimals = c(Inf, 2, 1))
  )
  expect_error(
    check_disattenuated_psd(R, rel, decimals = 2, reliability_decimals = c(2, 2)),
    "one per variable"
  )
})

test_that("bounds of a matrix of half-widths stay with their cells", {
  R <- matrix(c(1, 0.1, 0.2, 0.1, 1, 0.3, 0.2, 0.3, 1), 3, 3)
  delta <- matrix(c(0, 1, 2, 1, 0, 3, 2, 3, 0) / 100, 3, 3)
  b <- port:::.box_bounds(R, delta)
  expect_equal(b$hi - b$lo, 2 * delta)
})
