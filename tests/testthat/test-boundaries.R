# Valid tables at or near the boundary must not be flagged, and unusual input
# must not be misread.

# ---- Variables correlated exactly +-1 (from Lukas Jung's PR 1) --------------

test_that("variables correlated exactly +-1 are merged and certified", {
  set.seed(1)
  X <- matrix(rnorm(100 * 8), 100) %*% matrix(runif(64, -.2, .5), 8)
  R <- trunc(cor(X) * 100) / 100
  R[lower.tri(R)] <- t(R)[lower.tri(R)]
  diag(R) <- 1
  # variable 9 duplicates variable 3; variable 10 is variable 3 reverse-coded
  R <- rbind(cbind(R, R[, 3], -R[, 3]), c(R[3, ], 1, -1), c(-R[3, ], -1, 1))
  res <- check_corr_psd(R, decimals = 2, rounding = "truncate")
  expect_identical(res$verdict, "consistent")
  expect_true(res$certified)
  expect_match(paste(res$note, collapse = " "), "merged \\(8 remain\\)")
  bx <- port:::.reported_box(R, 2, NULL, "truncate")
  expect_true(port:::.in_box_generic(res$certified_matrix, bx$lo, bx$hi, bx$off))
  expect_gt(min(eigen(res$certified_matrix, symmetric = TRUE)$values), -1e-12)
})

test_that("a table of exact +-1 correlations is certified under every rule", {
  s <- c(1, -1, 1, 1, -1)
  R <- outer(s, s)
  for (rule in c("truncate", "floor", "ceiling")) {
    res <- check_corr_psd(R, decimals = 2, rounding = rule)
    expect_identical(res$verdict, "consistent", info = rule)
    expect_true(res$certified, info = rule)
  }
  # the uniform path with delta = 0
  res <- check_corr_psd(R, delta = 0)
  expect_identical(res$verdict, "consistent")
  expect_true(res$certified)
})

test_that("merging does not hide an inconsistent duplicate", {
  R <- matrix(c(1, 1, .3, 1, 1, .5, .3, .5, 1), 3)
  res <- check_corr_psd(R, decimals = 2, rounding = "truncate")
  expect_identical(res$verdict, "inconsistent")
  # contradictory pins: 1~2 = +1, 2~3 = +1, but 1~3 = -1
  R <- matrix(c(1, 1, -1, 1, 1, 1, -1, 1, 1), 3)
  expect_identical(
    check_corr_psd(R, decimals = 2, rounding = "truncate")$verdict,
    "inconsistent"
  )
  bx <- port:::.reported_box(R, 2, NULL, "truncate")
  expect_null(port:::.pinned_merge(bx$lo, bx$hi, bx$off)$P)
})

test_that("a range merely close to +-1 is not merged into an out-of-box matrix", {
  # hi = 1 - 1e-13 excludes 1, so forcing X12 = 1 would leave the box.
  lo <- matrix(c(1, 1 - 3e-13, 1 - 3e-13, 1), 2)
  hi <- matrix(c(1, 1 - 1e-13, 1 - 1e-13, 1), 2)
  off <- row(lo) != col(lo)
  expect_identical(nrow(port:::.pinned_cells(lo, hi)), 0L)
  hit <- port:::.pocs_feasible(lo, hi, off)
  if (!is.null(hit)) expect_true(port:::.in_box_generic(hit$X, lo, hi, off))

  # A computed edge a few ulps off a real +-1 still counts as pinned:
  # -1.001 under floor rounding at 3 decimals gives [-1, -1 + 1.1e-16].
  R <- matrix(c(1, -1.001, 0.3, -1.001, 1, -0.3, 0.3, -0.3, 1), 3)
  bx <- port:::.reported_box(R, 3, NULL, "floor")
  expect_identical(nrow(port:::.pinned_cells(bx$lo, bx$hi)), 1L)
})

# ---- Witnesses checked in exact integer arithmetic (from PR 1) --------------

# 200 * max over the 2-decimal rounding box of w'Xw, for the integer direction
# w = round(v * 1e5), in exact integer arithmetic (every term is an integer far
# below 2^53). Negative means inconsistent, independently of the package's
# floating-point error model. (Clipping at +-1 is ignored, which can only make
# the value larger; no cell of the matrices below is within delta of +-1.)
exact_box_max <- function(R, v) {
  w <- round(v * 1e5)
  2 * sum(outer(w, w) * round(100 * R)) + sum(abs(w))^2 - sum(w^2)
}

test_that("witnesses hold in exact integer arithmetic", {
  set.seed(11)
  n <- 0
  for (k in 1:40) {
    R <- round(gen_clustered(6, n = 200), 2)
    cell <- which(upper.tri(R), arr.ind = TRUE)
    cell <- cell[which.max(abs(R[cell])), ]
    R[cell[1], cell[2]] <- R[cell[2], cell[1]] <- -R[cell[1], cell[2]]
    res <- check_corr_psd(R, decimals = 2)
    if (max(abs(R[upper.tri(R)])) < 0.99 && !is.null(res$witness)) {
      n <- n + 1
      expect_lt(exact_box_max(R, res$witness), 0)
    }
  }
  expect_gt(n, 5)
})

# ---- Triples ----------------------------------------------------------------

test_that("a valid triple exactly on the boundary is not flagged", {
  triples <- list(c(3, 4, 5), c(5, 12, 13), c(7, 24, 25), c(8, 15, 17),
                  c(20, 21, 29), c(28, 96, 100))
  for (k in triples) {
    for (s1 in c(-1, 1)) {
      for (s2 in c(-1, 1)) {
        R <- diag(3)
        R[1, 2] <- R[2, 1] <- s1 * k[1] / k[3]
        R[1, 3] <- R[3, 1] <- s2 * k[2] / k[3]
        expect_identical(nrow(inconsistent_triples(R, delta = 0)), 0L)
        expect_false(check_corr_psd(R, delta = 0)$verdict == "inconsistent")
      }
    }
  }
  # The rounding box touches the valid region at one corner: (.6, .8, 0).
  R <- diag(3)
  R[1, 2] <- R[2, 1] <- 0.605
  R[1, 3] <- R[3, 1] <- 0.805
  R[2, 3] <- R[3, 2] <- -0.005
  expect_identical(nrow(inconsistent_triples(R, delta = 0.005)), 0L)
  # A clear violation is still found.
  R[2, 3] <- R[3, 2] <- -0.02
  expect_identical(nrow(inconsistent_triples(R, delta = 0.005)), 1L)
})

# ---- Implied intervals ------------------------------------------------------

test_that("implied_interval() does not flag valid tables by default", {
  # A composite with its parts: singular, so often not PSD once rounded.
  n_points <- 0
  for (seed in 1:8) {
    set.seed(seed)
    R <- round(gen_clustered_composite(4, n = 200), 2)
    p <- nrow(R)
    out <- implied_interval(R, cells = rbind(c(1, 2), c(1, p)), decimals = 2)
    expect_identical(out$hold, rep("box", 2))
    expect_identical(out$status, rep("feasible", 2))
    expect_true(all(abs(out$required_edit) < 1e-5))
    pt <- implied_interval(R, cells = rbind(c(1, 2), c(1, p)), hold = "points", decimals = 2)
    n_points <- n_points + any(pt$status == "empty")
  }
  expect_gt(n_points, 0) # why "points" is not the default
})

test_that("implied_interval() does not report an unsettled search as empty", {
  # The other three cells touch the valid region at one corner only.
  R <- diag(4)
  R[1, 2] <- R[2, 1] <- 0.605
  R[1, 3] <- R[3, 1] <- 0.805
  R[2, 3] <- R[3, 2] <- -0.005
  R[1:3, 4] <- R[4, 1:3] <- c(0.05, 0.05, 0)
  old <- options(port.sdp = "never")
  on.exit(options(old))
  out <- implied_interval(R, cells = c(1, 4), delta = 0.005)
  expect_false(out$status == "empty")
})

# ---- Precision --------------------------------------------------------------

test_that("invalid precision is refused by every function", {
  R <- matrix(c(1, 0.5, 0.4, 0.5, 1, 0.3, 0.4, 0.3, 1), 3)
  for (f in list(check_corr_psd, inconsistent_triples, localize_psd_fault)) {
    expect_error(f(R, decimals = 1.5), "non-negative integer")
    expect_error(f(R, delta = -1), "non-negative finite")
  }
  expect_error(implied_interval(R, c(1, 2), decimals = 1.5), "non-negative integer")
  expect_error(implied_interval(R, c(1, 2), delta = -1), "non-negative finite")
})

test_that("a table printed to fewer decimals than declared gives a warning", {
  R <- diag(4)
  R[upper.tri(R)] <- c(0.3, 0.2, -0.1, 0.4, 0.5, 0.1)
  R <- R + t(R) - diag(4)
  expect_warning(check_corr_psd(R, decimals = 2), "fewer decimals")
  expect_warning(localize_psd_fault(R, decimals = 2), "fewer decimals")
  expect_warning(
    out <- check_corr_psd_batch(list(smith2001 = R), quiet = TRUE, decimals = 2),
    "Table smith2001: .*fewer decimals"
  )
  expect_identical(out$verdict, "consistent")
  expect_no_warning(check_corr_psd(R, decimals = 1))
  expect_no_warning(check_corr_psd(R, delta = 0.005))
  # One value with two decimals does not explain four without.
  R[1, 2] <- R[2, 1] <- 0.31
  expect_warning(check_corr_psd(R, decimals = 2), "fewer decimals")
  R[1, 3] <- R[3, 1] <- 0.23
  R[2, 3] <- R[3, 2] <- -0.12
  expect_no_warning(check_corr_psd(R, decimals = 2))
  # Too few values to tell.
  expect_no_warning(check_corr_psd(R[2:4, 2:4], decimals = 2))
})
