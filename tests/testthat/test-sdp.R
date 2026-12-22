# SDP fallback tier, matrix witnesses and the boundary verdict.

test_that("matrix witness bound reduces to the vector bound for rank one", {
  set.seed(11)
  for (i in 1:50) {
    p <- sample(3:8, 1)
    R <- diag(p)
    R[upper.tri(R)] <- round(runif(p * (p - 1) / 2, -0.9, 0.9), 2)
    R[lower.tri(R)] <- t(R)[lower.tri(R)]
    bb <- port:::.box_bounds(R, 0.005)
    v <- rnorm(p)
    mb <- port:::.matrix_witness_bound(bb$lo, bb$hi, bb$off, matrix(v, ncol = 1))
    wb <- port:::.witness_box_bound(bb$lo, bb$hi, bb$off, v)
    # Both compute max over the box of v'Xv; they must agree to rounding error.
    expect_equal(mb$M_hat, wb$M_hat, tolerance = 1e-10)
  }
})

test_that("matrix witness bound is sound against random in-box matrices", {
  set.seed(12)
  for (i in 1:50) {
    p <- sample(3:7, 1)
    R <- diag(p)
    R[upper.tri(R)] <- round(runif(p * (p - 1) / 2, -0.9, 0.9), 2)
    R[lower.tri(R)] <- t(R)[lower.tri(R)]
    bb <- port:::.box_bounds(R, 0.005)
    W <- matrix(rnorm(p * 2), p, 2)
    mb <- port:::.matrix_witness_bound(bb$lo, bb$hi, bb$off, W)
    Z <- W %*% t(W)
    for (k in 1:20) {
      X <- bb$lo + (bb$hi - bb$lo) * matrix(runif(p * p), p, p)
      X[lower.tri(X)] <- t(X)[lower.tri(X)]
      diag(X) <- 1
      # B_upper is a rigorous upper bound on max over the box of <X, Z>.
      expect_lte(sum(X * Z), mb$B_upper)
    }
  }
})

test_that("MetaBUS matrices port 0.1.0 left undecided are settled, without a solver if inconsistent", {
  skip_on_cran()
  fx <- readRDS(test_path("fixtures", "metabus_undecided.rds"))
  expect_length(fx, 9L)
  for (f in fx) {
    r0 <- check_corr_psd(f$R, decimals = f$decimals, sdp = "never")
    if (identical(f$id, "JVB-50-2-291|1|503")) {
      expect_false(identical(r0$verdict, "inconsistent"), info = f$id)
      r1 <- check_corr_psd(f$R, decimals = f$decimals)
      expect_identical(r1$verdict, "consistent", info = f$id)
      expect_true(isTRUE(r1$certified), info = f$id)
      expect_false(is.null(r1$certified_matrix))
    } else {
      expect_identical(r0$verdict, "inconsistent", info = f$id)
      expect_identical(r0$tier, "pocs", info = f$id)
      expect_true(isTRUE(r0$certified), info = f$id)
      expect_lt(r0$b_upper, 0)
      expect_true(!is.null(r0$witness) || !is.null(r0$witness_matrix))
    }
  }
})

test_that("the SDP tier agrees on those matrices", {
  skip_on_cran()
  fx <- readRDS(test_path("fixtures", "metabus_undecided.rds"))
  for (f in fx) {
    bb <- port:::.box_bounds(f$R, 0.5 * 10^(-f$decimals))
    expected <- if (identical(f$id, "JVB-50-2-291|1|503")) "consistent" else "inconsistent"
    expect_identical(port:::.sdp_tier(bb$lo, bb$hi, bb$off)$status, expected, info = f$id)
  }
})

test_that("the solver reproduces the optimum that CSDP finds", {
  # t* from CSDP (Rcsdp 0.1.57.5), which port used until 0.11.0
  csdp <- c(
    "JM-28-4-517|1|206" = -0.00859833,
    "JM-39-4-1016|1|191" = -0.00463820,
    "JVB-50-2-291|1|503" = 0.00006004,
    "LQ-16-1-39|1|170" = -0.00122320,
    "JASP-36-4-979|2|547" = -0.01340796,
    "PID-51-8-1028|1|528" = -0.00310871,
    "JVB-100-1-164|1|71" = -0.00168657,
    "JAP-91-6-1375|1|144" = -0.00283822,
    "PPsych-41-1-107|1|324" = -0.00081800
  )
  fx <- readRDS(test_path("fixtures", "metabus_undecided.rds"))
  for (f in fx) {
    bb <- port:::.box_bounds(f$R, 0.5 * 10^(-f$decimals))
    sol <- port:::.sdp_solve_box(bb$lo, bb$hi, bb$off)
    expect_lt(abs(sol$t_hat - csdp[[f$id]]), 1e-7)
    # the primal matrix attains t_hat, inside the box
    expect_equal(min(eigen(sol$X)$values), sol$t_hat, tolerance = 1e-7)
    expect_true(port:::.in_box_generic(sol$X, bb$lo, bb$hi, bb$off, tol = 1e-12))
  }
})

test_that("sdp = 'always' works for every kind of box", {
  R <- matrix(c(1, 0.5, 0.4, 0.5, 1, 0.3, 0.4, 0.3, 1), 3)
  expect_gt(check_corr_psd(R, sdp = "always", decimals = 2)$t_hat, 0)
  # delta = 0: the box is one matrix, so t* is its smallest eigenvalue
  expect_equal(
    check_corr_psd(R, delta = 0, sdp = "always")$t_hat,
    min(eigen(R)$values)
  )
  N <- R
  N[1, 2] <- N[2, 1] <- NA
  expect_gt(check_corr_psd(N, sdp = "always", decimals = 2)$t_hat, check_corr_psd(R, sdp = "always", decimals = 2)$t_hat)
  expect_gt(check_corr_psd(R, rounding = "truncate", sdp = "always", decimals = 2)$t_hat, 0)
  expect_gt(check_corr_psd(matrix(c(1, 0.5, 0.5, 1), 2), sdp = "always", decimals = 2)$t_hat, 0)
})

test_that("sdp = 'always' never produces a false inconsistency", {
  set.seed(2025)
  for (t in seq_len(n_reps(150, cran = 10L))) {
    p <- sample(3:10, 1)
    k <- sample(1:p, 1)
    L <- matrix(rnorm(p * k), p, k)
    S <- L %*% t(L) + diag(runif(p, 0, 0.05), p)
    d <- sqrt(diag(S))
    S <- S / outer(d, d)
    diag(S) <- 1
    res <- check_corr_psd(round(S, 2), decimals = 2, sdp = "always")
    expect_false(identical(res$verdict, "inconsistent"), info = paste("trial", t))
  }
})

test_that("sdp = 'always' attaches t_hat without changing decided verdicts", {
  R <- matrix(c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1), 3, 3)
  a <- check_corr_psd(R, decimals = 2, sdp = "never")
  b <- check_corr_psd(R, decimals = 2, sdp = "always")
  expect_identical(a$verdict, b$verdict)
  expect_identical(a$tier, b$tier)
  expect_false(is.na(b$t_hat))
  expect_lt(b$t_hat, 0)
})

test_that("a box that touches only singular matrices is flagged boundary", {
  R <- matrix(-0.5, 3, 3)
  diag(R) <- 1 # smallest eigenvalue exactly 0; delta = 0 leaves only R
  res <- check_corr_psd(R, delta = 0)
  expect_identical(res$verdict, "consistent")
  expect_true(res$boundary)
  expect_false(res$certified)
  expect_true(all(abs(res$bracket) <= 1e-8))
  expect_match(paste(res$note, collapse = " "), "singular")
  expect_output(print(res), "boundary")
  cert <- certificate(res)
  expect_true(cert$boundary)
  expect_length(cert$bracket, 2L)
})

test_that("results are unchanged with sdp = 'never' and decided cases skip the solver", {
  set.seed(3)
  L <- matrix(rnorm(20), 10, 2)
  S <- L %*% t(L) + diag(0.3, 10)
  S <- cov2cor(S)
  G <- round(S, 2)
  a <- check_corr_psd(G, decimals = 2, sdp = "never")
  b <- check_corr_psd(G, decimals = 2)
  expect_identical(a$verdict, b$verdict)
  expect_identical(a$tier, b$tier)
  expect_true(is.na(b$t_hat))
})

test_that("batch passes sdp through and reports boundary and t_hat", {
  R <- matrix(-0.5, 3, 3)
  diag(R) <- 1
  out <- check_corr_psd_batch(list(a = R, b = diag(3)), delta = 0, quiet = TRUE)
  expect_true(all(c("boundary", "t_hat") %in% names(out)))
  expect_identical(out$boundary, c(TRUE, FALSE))
  out2 <- check_corr_psd_batch(list(a = R), delta = 0, sdp = "never", quiet = TRUE)
  expect_identical(out2$boundary, FALSE)
})

test_that("SDP tier is safe under parallel forks", {
  skip_on_cran()
  skip_on_os("windows")
  fx <- readRDS(test_path("fixtures", "metabus_undecided.rds"))
  fx <- rep(fx, 2)
  serial <- vapply(
    fx,
    function(f) check_corr_psd(f$R, decimals = f$decimals)$verdict,
    character(1)
  )
  par <- parallel::mclapply(
    fx,
    function(f) check_corr_psd(f$R, decimals = f$decimals)$verdict,
    mc.cores = 2
  )
  expect_identical(unname(unlist(par)), unname(serial))
})

test_that("excusable_delta agrees with check_corr_psd on the undecided MetaBUS fixture", {
  skip_on_cran()
  fx <- readRDS(test_path("fixtures", "metabus_undecided.rds"))
  for (f in fx) {
    d <- 0.5 * 10^(-f$decimals)
    v <- check_corr_psd(f$R, delta = d)$verdict
    w <- excusable_delta(f$R)
    expect_identical(w > d, identical(v, "inconsistent"), info = f$id)
  }
})

test_that("options(port.sdp = 'never') switches the solver off in internal oracles", {
  old <- options(port.sdp = "never")
  on.exit(options(old))
  expect_false(port:::.sdp_enabled())
})
