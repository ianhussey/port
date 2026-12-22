# check_corr_stars(): levels against r and n.

levels_apa <- c(0.05, 0.01, 0.001)
mark <- function(p) {
  out <- ifelse(p < 0.001, 0.001, ifelse(p < 0.01, 0.01, ifelse(p < 0.05, 0.05, 1)))
  diag(out) <- NA
  out
}
sample_table <- function(n, p = 8, seed = 1) {
  set.seed(seed)
  X <- matrix(stats::rnorm(n * p), n) %*% chol(gen_clustered(p, n = NULL, seed = seed))
  P <- matrix(1, p, p)
  for (i in 1:(p - 1)) for (j in (i + 1):p) {
    P[i, j] <- P[j, i] <- stats::cor.test(X[, i], X[, j])$p.value
  }
  list(R = stats::cor(X), p = P)
}
two <- function(r) matrix(c(1, r, r, 1), 2)
lev <- function(s) matrix(c(NA, s, s, NA), 2)
verdict <- function(r, s, n, tails = 2, ...) {
  suppressWarnings(
    check_corr_stars(two(r), lev(s), n, tails, decimals = 2, levels = levels_apa, ...)
  )$verdict
}

test_that("p-values are those of cor.test()", {
  s <- sample_table(50)
  up <- upper.tri(s$R)
  expect_equal(.cor_p(abs(s$R[up]), 50), s$p[up])
  expect_equal(.cor_p(1, 50), 0)
})

test_that("tables with correct stars are never flagged", {
  for (seed in 1:60) {
    n <- c(12, 60, 200, 900)[1 + seed %% 4]
    d <- 2 + seed %% 2
    s <- sample_table(n, seed = seed)
    R <- round(s$R, d)
    run <- function(sig, ...) {
      if (!any(sig < 1, na.rm = TRUE)) return("consistent")
      suppressWarnings(check_corr_stars(R, sig, ..., decimals = d))$verdict
    }
    expect_identical(run(mark(s$p), n, 2), "consistent")
    expect_identical(run(mark(s$p), n, c(1, 2)), "consistent")
    expect_identical(run(mark(s$p / 2), n, 1), "consistent")
    expect_identical(run(mark(s$p / 2), n, c(1, 2)), "consistent")
    expect_identical(run(mark(s$p), c(n - 5, n + 5), 2), "consistent")
    N <- matrix(n, 8, 8)
    expect_identical(run(mark(s$p), N, 2), "consistent")
    # only two levels in use
    low <- mark(s$p)
    low[low == 0.001] <- 0.01
    expect_identical(run(low, n, 2), "consistent")
  }
})

test_that("the rounding rule is used", {
  # .197 is significant with n = 100 (limit .1966), and is printed as .19 if cut off
  expect_identical(verdict(0.19, 0.05, 100), "inconsistent")
  expect_identical(verdict(0.19, 0.05, 100, rounding = "truncate"), "consistent")
})

test_that("levels that r and n rule out are flagged", {
  expect_identical(verdict(0.05, 0.001, 100), "inconsistent")
  expect_identical(verdict(0.50, 1, 100), "inconsistent")
  expect_identical(verdict(0.50, 0.05, 100), "inconsistent")
  expect_identical(verdict(0.50, 0.001, 100), "consistent")
  expect_identical(verdict(-0.50, 0.001, 100), "consistent")
  R <- matrix(c(1, .42, .05, .42, 1, .25, .05, .25, 1), 3,
    dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  sig <- matrix(c(NA, .001, .001, .001, NA, .05, .001, .05, NA), 3)
  out <- check_corr_stars(R, sig, n = 100, tails = 2, decimals = 2)
  expect_identical(out$verdict, "inconsistent")
  expect_identical(out$cells$verdict, c("consistent", "inconsistent", "consistent"))
  expect_identical(out$cells$problem, c(NA, "r too small", NA))
  expect_output(print(out), "(1,3) a & c: r = 0.05 is too small", fixed = TRUE)
})

test_that("the number of tails matters and must be given", {
  # r = .18, n = 100: p = .073 two-tailed, .037 one-tailed
  expect_identical(verdict(0.18, 0.05, 100, 2), "inconsistent")
  expect_identical(verdict(0.18, 0.05, 100, 1), "consistent")
  expect_identical(verdict(0.18, 0.05, 100, c(1, 2)), "consistent")
  # one-tailed, not significant: the sign may be the unexpected one
  expect_identical(verdict(0.50, 1, 100, 1), "consistent")
  expect_error(check_corr_stars(two(.3), lev(.05), 100, decimals = 2), "Set `tails`")
})

test_that("cells without a level, value or sample size are not tested", {
  R <- matrix(c(1, .42, NA, .42, 1, .25, NA, .25, 1), 3)
  sig <- matrix(c(NA, NA, .05, NA, NA, .05, .05, .05, NA), 3)
  out <- check_corr_stars(R, sig, 100, 2, decimals = 2)
  expect_identical(out$cells$verdict, c("not tested", "not tested", "consistent"))
  expect_output(print(out), "2 not tested")
  N <- matrix(100, 3, 3)
  N[2, 3] <- N[3, 2] <- NA
  N[1, 2] <- N[2, 1] <- 90
  sig[1, 2] <- sig[2, 1] <- 0.05
  out <- check_corr_stars(R, sig, N, 2, decimals = 2)
  expect_identical(out$cells$verdict, c("consistent", "not tested", "not tested"))
})

test_that("input that cannot be used is refused", {
  R <- two(.3)
  ok <- lev(.05)
  expect_error(check_corr_stars(R, ok, 100, 2), "Set `decimals`")
  expect_error(check_corr_stars(R, ok, tails = 2, decimals = 2), "Set `n`")
  for (n in list(2, 10.5, NA, "100", 1:3, matrix(100, 3, 3))) {
    expect_error(check_corr_stars(R, ok, n, 2, decimals = 2), "`n`")
  }
  expect_error(check_corr_stars(R, lev("*"), 100, 2, decimals = 2), "not symbols")
  expect_error(check_corr_stars(R, lev(5), 100, 2, decimals = 2), "`sig` must be")
  expect_error(check_corr_stars(R, .05, 100, 2, decimals = 2), "`sig` must be")
  expect_error(check_corr_stars(R, matrix(c(NA, .05, .01, NA), 2), 100, 2, decimals = 2),
    "symmetric")
  expect_error(check_corr_stars(R, lev(NA), 100, 2, decimals = 2), "no significance level")
  expect_error(check_corr_stars(R, lev(1), 100, 2, decimals = 2), "Set `levels`")
  expect_error(check_corr_stars(R, ok, 100, 2, decimals = 2, levels = .01), "`levels`")
  expect_error(check_corr_stars(two(35), ok, 100, 2, decimals = 2), "decimal point")
})

test_that("a printed table goes from parser to star check", {
  s <- sample_table(150, seed = 5)
  text <- matrix(sprintf("%.2f", s$R), 8)
  m <- mark(s$p)
  text[] <- paste0(text, ifelse(is.na(m) | m == 1, "",
    ifelse(m == .05, "*", ifelse(m == .01, "**", "***"))))
  text[upper.tri(text)] <- ""
  tab <- suppressMessages(parse_corr_table(text, unmarked = "ns"))
  expect_equal(unname(tab$sig), m)
  run <- function(tab) suppressWarnings(
    check_corr_stars(tab$R, tab$sig, 150, 2, decimals = tab$decimals)
  )
  expect_identical(run(tab)$verdict, "consistent")
  # a wrong key flags many cells, and the output says to check it first
  other <- suppressMessages(parse_corr_table(text, unmarked = "ns",
    key = c("*" = .01, "**" = .001, "***" = .0001)))
  expect_output(print(run(other)), "check the assumptions first")
})
