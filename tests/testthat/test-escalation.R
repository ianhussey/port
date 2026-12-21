# The POCS escalation tier fires only in the precision-limited zone [0, tau]
# when the cheap constructions did not settle consistency. It is self-contained
# (no external solver) and every matrix it returns is independently Rump-verified.

# A near-boundary 4x4 whose witness margin lands in [0, tau] and for which the
# cheap constructions fail: alternating projections still find an in-box PSD
# matrix, so it resolves to a *certified* consistent.
ambiguous_R <- matrix(
  c(
    1.00,
    0.96,
    0.23,
    -0.21,
    0.96,
    1.00,
    0.03,
    -0.04,
    0.23,
    0.03,
    1.00,
    0.26,
    -0.21,
    -0.04,
    0.26,
    1.00
  ),
  4,
  4,
  byrow = TRUE
)

test_that("near-boundary matrix reaches the escalation branch", {
  res <- check_corr_psd(ambiguous_R, decimals = 2)
  expect_true(res$b_upper >= 0)
  expect_true(res$b_upper <= 10 * res$delta) # inside tau default
  expect_false(identical(res$verdict, "inconsistent")) # witness did not fire
})

test_that("POCS resolves the ambiguous case to a certified consistent", {
  res <- check_corr_psd(ambiguous_R, decimals = 2)
  expect_equal(res$verdict, "consistent")
  expect_equal(res$tier, "pocs")
  expect_false(is.null(res$certified_matrix))
  # the returned matrix is genuinely in-box and rigorously PSD
  expect_true(port:::.in_box(res$certified_matrix, ambiguous_R, res$delta))
  expect_true(port:::.verify_psd(res$certified_matrix))
})

test_that("a near-boundary case is certified inconsistent without a solver", {
  # The largest attainable minimum eigenvalue is -6.5e-5, i.e. the box misses the
  # PSD cone by a hair. The witness search alone does not find a certificate;
  # the gap between the box and the cone, found by alternating projections, does.
  R <- matrix(
    c(
      1,
      -0.24,
      -0.27,
      0.80,
      -0.13,
      -0.24,
      1,
      -0.16,
      -0.58,
      0.18,
      -0.27,
      -0.16,
      1,
      0.32,
      0.11,
      0.80,
      -0.58,
      0.32,
      1,
      -0.10,
      -0.13,
      0.18,
      0.11,
      -0.10,
      1
    ),
    5,
    5,
    byrow = TRUE
  )
  res <- check_corr_psd(R, decimals = 2, sdp = "never")
  expect_gt(port:::.witness_search(R, 0.005)$B_upper, 0)
  expect_equal(res$verdict, "inconsistent")
  expect_equal(res$tier, "pocs")
  expect_true(res$certified)
  # the proposed witness passes the independent rigorous vector bound
  wb <- port:::.witness_bound(R, res$witness, res$delta)
  expect_lt(wb$B_upper, 0)

  skip_if_not_installed("Rcsdp")
  bb <- port:::.box_bounds(R, 0.005)
  expect_equal(port:::.sdp_tier(bb$lo, bb$hi, bb$off)$status, "inconsistent")
})

test_that("projection witnesses are found at any rank and never for feasible boxes", {
  set.seed(21)
  n_inc <- 0L
  for (i in seq_len(n_reps(60, cran = 10L))) {
    p <- sample(4:9, 1)
    R <- diag(p)
    R[upper.tri(R)] <- round(runif(p * (p - 1) / 2, -0.7, 0.7), 2)
    R[lower.tri(R)] <- t(R)[lower.tri(R)]
    # half-width just short of what the table needs
    w <- excusable_delta(R)
    if (!is.finite(w) || w == 0) {
      next
    }
    bb <- port:::.box_bounds(R, 0.99 * w)
    pw <- port:::.projection_witness(bb$lo, bb$hi, bb$off)
    expect_false(is.null(pw))
    W <- if (is.null(pw$witness_matrix)) pw$witness else pw$witness_matrix
    expect_lt(port:::.matrix_witness_bound(bb$lo, bb$hi, bb$off, W)$B_upper, 0)
    n_inc <- n_inc + 1L
    bb <- port:::.box_bounds(R, 1.01 * w)
    expect_null(port:::.projection_witness(bb$lo, bb$hi, bb$off))
  }
  expect_gt(n_inc, 0L)
})

test_that("a box touching only singular matrices stays undecided without the SDP tier", {
  R <- matrix(-0.5, 3, 3)
  diag(R) <- 1
  expect_equal(check_corr_psd(R, delta = 0, tau = 0.01, sdp = "never")$verdict, "undecided")
})

test_that(".pocs_consistent returns a verified in-box matrix when one exists", {
  # exactly-singular (rank-2) PSD matrix: box contains a PSD matrix
  L <- matrix(c(1, 0, 0.6, 0.8, 0.6, -0.8), 3, 2, byrow = TRUE)
  Rs <- L %*% t(L)
  diag(Rs) <- 1
  hit <- port:::.pocs_consistent(Rs, 0.005)
  expect_false(is.null(hit))
  expect_true(port:::.in_box(hit$X, Rs, 0.005))
  expect_true(port:::.verify_psd(hit$X))
  # and the top-level verdict is never inconsistent
  expect_false(identical(
    check_corr_psd(Rs, decimals = 2)$verdict,
    "inconsistent"
  ))
})
