# The localizer, inconsistent_triples() and implied_interval() under the
# rounding rules other than "nearest".

tri <- function(a, b, c) matrix(c(1, a, b, a, 1, c, b, c, 1), 3, 3)

# Impossible if the values were truncated, possible if rounded to the nearest.
truncated_only <- tri(0.48, 0.87, 0.86)

round_down <- function(x, d) floor(x * 10^d + 1e-9) / 10^d

test_that("floor and ceiling match nearest rounding around the shifted values", {
  # A value floored to 2 decimals lies in [r, r + .01] = (r + .005) +- .005.
  R <- matrix(
    c(
      1, 0.70, 0.60, 0.10,
      0.70, 1, -0.55, 0.30,
      0.60, -0.55, 1, 0.20,
      0.10, 0.30, 0.20, 1
    ),
    4,
    4
  )
  off <- upper.tri(R) | lower.tri(R)
  for (rule in c("floor", "ceiling")) {
    S <- R
    S[off] <- R[off] + if (rule == "floor") 0.005 else -0.005
    a <- localize_psd_fault(R, decimals = 2, rounding = rule)
    b <- localize_psd_fault(S, delta = 0.005)
    expect_identical(a$verdict, b$verdict)
    expect_identical(a$implicated$cells, b$implicated$cells)
    for (s in c("severity_max", "best_lambda_min")) {
      expect_equal(a$severity[[s]], b$severity[[s]], tolerance = 1e-4)
    }
    ta <- inconsistent_triples(R, decimals = 2, rounding = rule)
    tb <- inconsistent_triples(S, delta = 0.005)
    expect_gt(nrow(ta), 0)
    expect_equal(ta, tb, tolerance = 1e-10)
    cells <- t(utils::combn(4, 2))
    ia <- implied_interval(R, cells, decimals = 2, rounding = rule)
    ib <- implied_interval(S, cells, delta = 0.005)
    same <- c("lo", "hi", "box_lo", "box_hi", "required_edit", "status")
    expect_equal(ia[same], ib[same], tolerance = 1e-4)
  }
})

test_that("the localizer agrees with check_corr_psd() on truncated tables", {
  R <- truncated_only
  chk <- check_corr_psd(R, decimals = 2, rounding = "truncate")
  expect_identical(chk$verdict, "inconsistent")
  expect_identical(check_corr_psd(R, decimals = 2)$verdict, "consistent")

  from_check <- localize_psd_fault(chk)
  from_matrix <- localize_psd_fault(R, decimals = 2, rounding = "truncate")
  expect_false(identical(from_check$verdict, "none"))
  expect_identical(from_check$verdict, from_matrix$verdict)
  expect_identical(from_check$severity, from_matrix$severity)
  expect_identical(from_check$rounding, "truncate")
  expect_identical(nrow(inconsistent_triples(R, decimals = 2, rounding = "truncate")), 1L)
  expect_identical(nrow(inconsistent_triples(R, decimals = 2)), 0L)

  # The excusable half-width is about ordinary rounding, whatever the rule.
  expect_equal(from_check$severity$excusable_delta, excusable_delta(R))
  expect_output(print(from_check), "rule: truncate")
  expect_output(print(from_check), "check which rounding rule")
})

test_that("a truncated zero can have either sign", {
  R <- tri(0, 0.5, 0.5)
  iv <- implied_interval(R, c(1, 2), decimals = 2, rounding = "truncate")
  expect_equal(c(iv$box_lo, iv$box_hi), c(-0.01, 0.01))
})

test_that("valid tables are never flagged under the rule that produced them", {
  rules <- list(
    truncate = function(x) sign(x) * round_down(abs(x), 2),
    floor = function(x) round_down(x, 2),
    ceiling = function(x) -round_down(-x, 2)
  )
  set.seed(1)
  for (r in seq_len(n_reps(20L, 5L))) {
    # Four variables with rank two: on the boundary, the hardest valid case.
    X <- stats::cov2cor(tcrossprod(matrix(stats::rnorm(8), 4)))
    for (rule in names(rules)) {
      R <- rules[[rule]](X)
      diag(R) <- 1
      expect_identical(
        nrow(inconsistent_triples(R, decimals = 2, rounding = rule)),
        0L
      )
      lf <- suppressWarnings(
        localize_psd_fault(R, decimals = 2, rounding = rule)
      )
      expect_identical(lf$verdict, "none")
      iv <- implied_interval(R, c(1, 2), decimals = 2, rounding = rule)
      expect_false(identical(iv$status, "empty"))
      if (identical(iv$status, "feasible")) {
        expect_lte(iv$lo, X[1, 2] + 1e-5)
        expect_gte(iv$hi, X[1, 2] - 1e-5)
      }
    }
  }
})

test_that("missing cells and batches work with a rounding rule", {
  R <- diag(4)
  R[1:3, 1:3] <- truncated_only
  R[4, 1:2] <- R[1:2, 4] <- 0.11
  R[4, 3] <- R[3, 4] <- NA
  chk <- check_corr_psd(R, decimals = 2, rounding = "truncate")
  expect_identical(chk$verdict, "inconsistent")
  lf <- localize_psd_fault(chk)
  expect_false(identical(lf$verdict, "none"))
  expect_true(4L %in% which(lf$evidence$lofo_restoring$verdicts == "inconsistent"))

  b <- localize_psd_fault_batch(
    list(a = truncated_only),
    decimals = 2,
    rounding = "truncate",
    quiet = TRUE
  )
  expect_identical(
    b$verdict,
    localize_psd_fault(truncated_only, decimals = 2, rounding = "truncate")$verdict
  )
})

test_that("unsupported precision is refused", {
  expect_error(
    localize_psd_fault(diag(3), delta = 0.005, rounding = "floor"),
    "Supply `decimals`"
  )
})
