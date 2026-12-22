R8 <- function(seed = 1, p = 8, n = 200) round(gen_clustered(p, n = n, seed = seed), 2)

expect_valid_result <- function(x, R) {
  expect_s3_class(x, "corr_perturbation")
  expect_true(isSymmetric(x$R))
  expect_equal(unname(diag(x$R)), rep(1, ncol(R)))
  expect_identical(x$original, R)
  ch <- x$changes
  expect_true(all(ch$i < ch$j))
  expect_s3_class(ch, "tbl_df")
  # the record lists exactly the changed lower-triangle cells
  lt <- which(lower.tri(R), arr.ind = TRUE)
  diff <- !((is.na(x$R[lt]) & is.na(R[lt])) | (!is.na(x$R[lt]) & !is.na(R[lt]) & x$R[lt] == R[lt]))
  expect_setequal(paste(lt[diff, 2], lt[diff, 1]), paste(ch$i, ch$j))
  expect_equal(ch$before, R[cbind(ch$i, ch$j)])
  expect_equal(ch$after, x$R[cbind(ch$i, ch$j)])
}

test_that("sign flips change k cells and respect direction", {
  R <- R8()
  x <- perturb_sign_flip(R, k = 3, seed = 1)
  expect_valid_result(x, R)
  expect_equal(nrow(x$changes), 3)
  expect_equal(x$changes$after, -x$changes$before)
  R <- abs(R)                                      # one negative cell only
  R[2, 1] <- R[1, 2] <- -0.12
  x <- perturb_sign_flip(R, k = 1, direction = "drop_minus")
  expect_equal(x$changes$before, -0.12)
  expect_error(perturb_sign_flip(R, k = 2, direction = "drop_minus"), "only 1")
  x <- perturb_sign_flip(R, cells = rbind(c(1, 3)))
  expect_equal(c(x$changes$i, x$changes$j), c(1, 3))
  y <- perturb_sign_flip(R, cells = c(4, 2))
  expect_equal(c(y$changes$i, y$changes$j), c(2, 4))
  expect_identical(perturb_sign_flip(R, k = 2, seed = 9)$R, perturb_sign_flip(R, k = 2, seed = 9)$R)
})

test_that("reversing a variable keeps the matrix PSD (negative control)", {
  R <- R8()
  x <- perturb_reverse_variable(R, variables = c(2, 5))
  expect_valid_result(x, R)
  expect_equal(x$min_eigen[["after"]], x$min_eigen[["before"]])
  expect_equal(x$R[2, 5], R[2, 5])          # both reversed: unchanged
  expect_equal(nrow(x$changes), 2 * 6)
})

test_that("decimal shifts drop or add a zero", {
  R <- R8()
  R[3, 1] <- R[1, 3] <- 0.07
  x <- perturb_decimal_shift(R, k = 1, direction = "drop_zero", seed = 1)
  expect_valid_result(x, R)
  expect_true(all(abs(x$changes$before) < 0.1))
  expect_equal(x$changes$after, round(x$changes$before * 10, 2))
  y <- perturb_decimal_shift(R, k = 2, direction = "add_zero", seed = 1)
  expect_equal(y$changes$after, round(y$changes$before / 10, 3))
  z <- perturb_decimal_shift(R, variables = 3, direction = "add_zero")
  expect_true(all(z$changes$i == 3 | z$changes$j == 3))
  R3 <- R; R3[3, 1] <- R3[1, 3] <- 0.073
  w <- perturb_decimal_shift(R3, variables = 1, direction = "drop_zero", decimals = 3)
  expect_true(0.73 %in% w$changes$after)
})

test_that("digit transposition swaps two adjacent digits", {
  R <- R8()
  R[2, 1] <- R[1, 2] <- -0.38
  x <- perturb_digit_transpose(R, k = 4, seed = 2)
  expect_valid_result(x, R)
  swap <- function(v) { d <- sprintf("%02d", round(abs(v) * 100)); as.numeric(paste0(substr(d, 2, 2), substr(d, 1, 1))) / 100 }
  expect_equal(abs(x$changes$after), vapply(x$changes$before, swap, numeric(1)))
  expect_equal(sign(x$changes$after), sign(x$changes$before))
  expect_error(perturb_digit_transpose(R, decimals = 1), "at least 2")
})

test_that("shifted cells pull in the diagonal or leave a gap", {
  R <- R8()
  x <- perturb_shift_cells(R, variables = 5, diag_values = rep(0.88, 8))
  expect_valid_result(x, R)
  expect_equal(unname(x$R[5, 1:4]), unname(c(R[5, 2:4], 0.88)))
  y <- perturb_shift_cells(R, variables = 5, direction = "right")
  expect_true(is.na(y$R[5, 1]))
  expect_equal(unname(y$R[5, 2:4]), unname(R[5, 1:3]))
  expect_true(is.na(y$min_eigen[["after"]]))
  expect_error(perturb_shift_cells(R, variables = 1), "cannot")
})

test_that("column swaps exchange values below both columns", {
  R <- R8()
  x <- perturb_swap_columns(R, columns = c(2, 4))
  expect_valid_result(x, R)
  expect_equal(unname(x$R[5:8, 2]), unname(R[5:8, 4]))
  expect_equal(unname(x$R[5:8, 4]), unname(R[5:8, 2]))
  expect_equal(x$R[4, 2], R[4, 2])
  expect_error(perturb_swap_columns(R, columns = c(2, 8)), "before the last")
  expect_valid_result(perturb_swap_columns(R, k = 2, seed = 1), R)
})

test_that("fill order scrambles the table; 3 variables are unchanged", {
  R <- R8()
  x <- perturb_fill_order(R)
  expect_valid_result(x, R)
  expect_setequal(x$R[lower.tri(R)], R[lower.tri(R)])   # same values, moved
  expect_gt(nrow(x$changes), 0)
  R3 <- R[1:3, 1:3]
  expect_equal(nrow(perturb_fill_order(R3)$changes), 0)
})

test_that("p-hacking makes k non-significant cells significant with varied p", {
  set.seed(3)
  for (n in c(40, 150, 800)) {
    R <- round(gen_clustered(10, n = n), 2)
    k <- min(3, sum(port:::r_pvalue(R[lower.tri(R)], n) >= 0.05))
    skip_if(k < 1)
    x <- perturb_p_hack(R, n = n, k = k)
    expect_valid_result(x, R)
    expect_true(all(x$changes$p_before >= 0.05))
    expect_true(all(x$changes$p_after < 0.05))
    expect_true(all(x$changes$p_target >= 0.01 & x$changes$p_target <= 0.04))
    expect_equal(x$changes$after, round(x$changes$after, 2))
    expect_true(all(sign(x$changes$after) == sign(x$changes$before) | x$changes$before == 0))
  }
  ps <- unlist(lapply(1:60, function(i) {
    R <- round(gen_clustered(10, m = 2, n = 100, seed = i), 2)   # several constructs: non-significant cells exist
    perturb_p_hack(R, n = 100, k = 1, seed = i)$changes$p_after
  }))
  expect_gt(stats::sd(ps), 0.005)                  # results vary
  expect_error(perturb_p_hack(R8(), n = 200, p_range = c(0.01, 0.06)), "p_range")
})

test_that("mediation hacking reaches a significant indirect effect", {
  set.seed(5)
  for (full in c(FALSE, TRUE)) {
    R <- R8(seed = 7, n = 150)
    x <- perturb_mediation(R, n = 150, full = full)
    expect_valid_result(x, R)
    med <- x$mediation
    expect_lt(med$p_indirect[2], 0.05)
    if (full) expect_gte(med$p_direct[2], 0.05)
    expect_true(all(x$changes$after == round(x$changes$after, 2)))
    expect_lte(nrow(x$changes), 3)
  }
  R <- R8(seed = 7, n = 150)
  st <- port:::mediation_stats(c(R[1, 2], R[2, 3], R[1, 3]), 150)
  if (st$p_indirect < 0.05) {
    expect_error(perturb_mediation(R, n = 150, predictor = 1, mediator = 2, outcome = 3), "already")
  }
  expect_error(perturb_mediation(R, n = 150, predictor = 1, mediator = 1, outcome = 3), "different")
})

test_that("mediation statistics match regression on data with that correlation matrix", {
  set.seed(1)
  R <- matrix(c(1, .3, .2, .3, 1, .25, .2, .25, 1), 3)
  Z <- scale(matrix(rnorm(600), 200))
  Z <- Z %*% solve(chol(stats::cov(Z)))      # sample covariance exactly I
  X <- Z %*% chol(R)                         # sample correlation exactly R
  d <- data.frame(x = X[, 1], m = X[, 2], y = X[, 3])
  fit <- summary(stats::lm(y ~ x + m, d))$coefficients
  st <- port:::mediation_stats(c(.3, .25, .2), 200)
  expect_equal(st$b, fit["m", "Estimate"], tolerance = 1e-8)
  expect_equal(st$c, fit["x", "Estimate"], tolerance = 1e-8)
  expect_equal(st$p_direct, fit["x", "Pr(>|t|)"], tolerance = 1e-6)
})

test_that("fabrication replaces the table, a variable or cells", {
  R <- R8()
  x <- perturb_fabricate(R, seed = 1)
  expect_valid_result(x, R)
  expect_true(all(abs(x$R[lower.tri(R)]) <= 0.99))
  y <- perturb_fabricate(R, scope = "variable", variables = 4, dist = "uniform", min = 0.2, max = 0.4)
  expect_valid_result(y, R)
  expect_true(all(y$changes$i == 4 | y$changes$j == 4))
  expect_true(all(y$changes$after >= 0.2 & y$changes$after <= 0.4))
  z <- perturb_fabricate(R, scope = "cells", k = 3, dist = function(k) rep(0.31, k))
  expect_true(all(z$changes$after == 0.31))
  f <- perturb_fabricate(R, dist = "fisher_z", mean = atanh(0.3), sd = 0.01, seed = 2)
  expect_true(all(abs(f$R[lower.tri(R)] - 0.3) < 0.05))
  expect_error(perturb_fabricate(R, dist = "beta"), "dist")
  expect_error(perturb_fabricate(R, dist = function(k) 1:2), "as many")
})

test_that("input checks", {
  expect_error(perturb_sign_flip(matrix(1:4, 2)), "symmetric|Diagonal")
  expect_s3_class(perturb_sign_flip(as.data.frame(R8()), seed = 1), "corr_perturbation")
  expect_error(perturb_sign_flip(diag(3), k = 0), "k")
  expect_error(perturb_p_hack(R8(), n = 2), "n")
  expect_output(print(perturb_sign_flip(R8(), seed = 1)), "sign_flip")
})
