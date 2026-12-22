checks <- function(...) check_corr_input(...)$check

# Without zeros, which always give a warning.
table_10 <- function(seed = 1, decimals = 2) {
  R <- round(gen_clustered(10, n = 200, seed = seed), decimals)
  R[R == 0] <- 0.01
  R
}

test_that("a correct table has no problems and gives no warning", {
  R <- table_10()
  expect_s3_class(check_corr_input(R, decimals = 2), "corr_input_check")
  expect_identical(nrow(check_corr_input(R, decimals = 2)), 0L)
  expect_identical(nrow(check_corr_input(R)), 0L)
  expect_output(print(check_corr_input(R)), "No signs")
  expect_no_warning(check_corr_psd(R, decimals = 2))
})

test_that("few correct tables are listed", {
  p <- rep(c(4, 8, 15), 100)
  listed <- vapply(seq_along(p), function(i) {
    d <- 2 + i %% 2
    out <- checks(round(gen_clustered(p[i], n = 200, seed = i), d), d)
    any(out != "zeros")
  }, logical(1))
  expect_lte(sum(listed), 5)
})

test_that("missing decimal points stop every test", {
  R <- table_10()
  R[1, 2] <- R[2, 1] <- 35
  out <- check_corr_input(R, decimals = 2)
  expect_identical(out$check, "decimal_point")
  expect_identical(out$severity, "error")
  expect_identical(out$cells, "(1,2)")
  expect_error(check_corr_psd(R, decimals = 2), "decimal point.*\\(1,2\\)")
  expect_error(localize_psd_fault(R, decimals = 2), "decimal point")
  expect_error(excusable_delta(R), "decimal point")
  R[3, 4] <- R[4, 3] <- NA
  expect_error(check_corr_psd(R, decimals = 2), "decimal point")
  whole <- 100 * table_10()
  diag(whole) <- 1
  expect_error(check_corr_psd(whole, decimals = 2), "R / 100")
})

test_that("precision that does not fit the values is reported", {
  R <- gen_clustered(10, n = 200, seed = 2)
  mixed <- round(R, 3)
  mixed[1:6, 1:6] <- round(R, 2)[1:6, 1:6]
  expect_identical(checks(mixed, decimals = 3), "fewer_decimals")
  expect_identical(checks(mixed), "fewer_decimals")
  expect_warning(check_corr_psd(mixed, decimals = 3), "matrix with the number")
  D <- matrix(3, 10, 10)
  D[1:6, 1:6] <- 2
  expect_identical(checks(mixed, decimals = D), character())
  expect_no_warning(check_corr_psd(mixed, decimals = D))
  expect_identical(checks(mixed, decimals = 2), "more_decimals")
  expect_warning(check_corr_psd(mixed, decimals = 2), "more decimals than declared")
})

test_that("zeros that stand for blank cells are reported", {
  R <- table_10(3)
  R[abs(R) < 0.14] <- 0
  expect_identical(checks(R, decimals = 2), "zeros")
  expect_warning(check_corr_psd(R, decimals = 2), "most are probably not real")
  # A single zero may be real, and gives a milder warning.
  one <- table_10()
  one[1, 2] <- one[2, 1] <- 0
  out <- check_corr_input(one, decimals = 2)
  expect_identical(out$check, "zeros")
  expect_identical(out$cells, "(1,2)")
  expect_no_match(out$message, "probably")
  expect_warning(check_corr_psd(one, decimals = 2), "must be NA")
})

test_that("repeated variables and perfect correlations are reported", {
  R <- table_10(4)
  R[2, ] <- R[1, ]
  R[, 2] <- R[, 1]
  R[2, 2] <- 1
  expect_setequal(checks(R, decimals = 2), c("perfect", "duplicate"))
  R[1, 2] <- R[2, 1] <- 0.6
  expect_identical(checks(R, decimals = 2), "duplicate")
  # Equal correlations throughout are a design, not a repeated row.
  E <- matrix(0.35, 8, 8)
  diag(E) <- 1
  expect_identical(checks(E, decimals = 2), character())
})

test_that("the order of rows and reliabilities is checked", {
  R <- table_10(5)
  dimnames(R) <- list(letters[1:10], letters[1:10])
  expect_no_warning(check_corr_psd(R, decimals = 2))
  rel <- stats::setNames(rep(0.9, 10), rev(letters[1:10]))
  expect_identical(checks(R, reliability = rel), "reliability_order")
  expect_error(
    check_disattenuated_psd(R, rel, decimals = 2, reliability_decimals = 2),
    "another order than the variables"
  )
  rownames(R) <- rev(letters[1:10])
  expect_identical(checks(R), "names_order")
  expect_error(check_corr_psd(R, decimals = 2), "another order than the columns")
  # Different names, such as numbered rows, say nothing about the order.
  rownames(R) <- paste0(1:10, ". ", letters[1:10])
  expect_identical(checks(R), character())
})

test_that("problems with triangles, diagonal and reliabilities are explained", {
  R <- table_10(6)
  two <- R
  two[lower.tri(two)] <- table_10(7)[lower.tri(two)]
  expect_identical(checks(two), "triangles")
  expect_error(check_corr_psd(two, decimals = 2), "two samples")
  alpha <- R
  diag(alpha) <- 0.85
  expect_match(check_corr_input(alpha)$message, "reliabilities")
  expect_identical(checks(R, reliability = 85), "reliability_range")
  expect_error(
    check_disattenuated_psd(R, 85, decimals = 2, reliability_decimals = 2),
    "85 for .85"
  )
  half <- R
  half[lower.tri(half)] <- NA
  expect_identical(checks(half, decimals = 2), "one_sided")
  expect_error(check_corr_psd(half, decimals = 2), "One triangle.*parse_corr_table")
  R[abs(row(R) - col(R)) > 2] <- NA
  expect_identical(checks(R, decimals = 2), "missing")
})

test_that("text is reported and refused, not read", {
  R <- table_10(8)
  text <- matrix(sprintf("%.2f", R), 10)
  expect_identical(checks(text), "not_numeric")
  expect_error(check_corr_psd(text, decimals = 2), "text, not numbers.*parse_corr_table")
  text[1, 2] <- ".50**"
  out <- check_corr_input(text)
  expect_identical(out$cells, "(1,2)")
  expect_match(out$message, ".50**", fixed = TRUE)
  df <- data.frame(name = c("a", "b"), a = c(1, 0.5), b = c(0.5, 1))
  expect_error(localize_psd_fault(df, decimals = 2), "\\(1,1\\), \\(2,1\\)")
  expect_error(excusable_delta(text), "not a number")
  expect_error(disattenuate(text, 0.9), "not a number")
})

test_that("a total score with its subscales is reported before the correction", {
  R <- gen_clustered(5, n = 200, seed = 9)
  w <- c(1, 1, 1, 0, 0)
  S <- rbind(cbind(R, R %*% w), c(R %*% w, t(w) %*% R %*% w))
  S <- round(stats::cov2cor(S), 2)
  expect_warning(
    check_disattenuated_psd(S, 0.8, decimals = 2, reliability_decimals = 2),
    "total score"
  )
  expect_no_warning(
    check_disattenuated_psd(round(R, 2), 0.8, decimals = 2, reliability_decimals = 2)
  )
})

test_that("one warning lists all problems and can be muffled by class", {
  R <- table_10(3)
  R[abs(R) < 0.14] <- 0
  R[1, 2] <- R[2, 1] <- 1
  w <- testthat::capture_warnings(check_corr_psd(R, decimals = 2))
  expect_length(w, 1)
  expect_match(w, "exactly 0.*exactly 1")
  expect_warning(check_corr_psd(R, decimals = 2), class = "corr_input_warning")
})

test_that("a `delta` that looks like a number of decimals gives a warning", {
  R <- table_10()
  expect_warning(check_corr_psd(R, delta = 2), "Did you mean `decimals`")
})

test_that("check_corr_input() refuses what is no table", {
  expect_error(check_corr_input(1:3), "square matrix")
  expect_error(check_corr_input(matrix(TRUE, 2, 2)), "numeric")
  expect_error(check_corr_input(diag(3), decimals = 1.5), "non-negative integer")
})
