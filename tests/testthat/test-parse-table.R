# parse_corr_table(): a table as printed -> numbers, levels and a list of changes.

quiet <- function(expr) suppressMessages(suppressWarnings(expr))
# 2 x 2 table with one cell as given, read with the APA key.
one <- function(x, ...) quiet(parse_corr_table(matrix(c("1", x, "", "1"), 2), ...))
r_of <- function(x, ...) one(x, ...)$R[2, 1]
sig_of <- function(x, ...) one(x, ...)$sig[2, 1]

test_that("numbers are read in every spelling", {
  same <- c("-.35", "-0.35", "\u2212.35", "\u2013.35", "\u2010.35", "- .35", "-. 35",
    "-0 .35", " -.35 ", "\u00a0-.35", "-,35", "-0,35", "-\u00b735", "-3.5e-1",
    "\u2212 .35")
  for (x in same) expect_identical(r_of(x), -0.35, info = x)
  expect_identical(r_of("+.35"), 0.35)
  expect_identical(r_of(".350"), 0.35)
  expect_equal(one(".350")$decimals[2, 1], 3)
  expect_equal(one("-3.5e-1")$decimals[2, 1], 2)
  expect_identical(r_of("0"), 0)
  expect_equal(one("0")$decimals[2, 1], 0)
})

test_that("changes are listed, and only changes", {
  expect_identical(nrow(one("-.35")$changes), 1L) # the empty triangle
  tab <- one("\u2212 .35 **")
  cell <- tab$changes[!is.na(tab$changes$row), ]
  expect_true(all(cell$row == 2 & cell$col == 1))
  expect_identical(cell$change, c("another character for the minus sign",
    "space inside the number removed", "significance symbol moved to `sig`"))
  expect_identical(cell$from[1], "\u2212 .35 **")
  expect_identical(cell$to[3], "-.35")
  full <- parse_corr_table(matrix(c("1", ".35", ".35", "1"), 2))
  expect_identical(nrow(full$changes), 0L)
  expect_output(print(full), "changes      : none")
  expect_output(print(tab), "changes, listed in")
})

test_that("asterisks and crosses count in every character", {
  for (star in c("*", "\u2217", "\u204e", "\uff0a", "\u2731")) {
    expect_identical(sig_of(paste0(".35", star)), 0.05, info = star)
    expect_identical(sig_of(paste0(".35", star, " ", star)), 0.01, info = star)
  }
  expect_identical(sig_of(".35\u2042"), 0.001)
  key <- 0.1
  for (named in c("\u2020", "\u271d", "+")) {
    names(key) <- named
    for (cross in c("\u2020", "\u271d", "\u271e", "+", "\u207a")) {
      expect_identical(sig_of(paste0(".35", cross), key = key), 0.1,
        info = paste(named, cross))
    }
  }
  # both in the key: two symbols
  key <- c(0.1, 0.05)
  names(key) <- c("\u2020", "+")
  expect_identical(sig_of(".35+", key = key), 0.05)
  expect_identical(sig_of(".35\u2020", key = key), 0.1)
})

test_that("the key is the user's, and the APA default is announced", {
  expect_message(parse_corr_table(matrix(c("1", ".35*", "", "1"), 2)), "APA levels")
  expect_no_message(parse_corr_table(matrix(c("1", ".35", "", "1"), 2)))
  key <- c("*" = 0.1, "**" = 0.05, a = 0.01)
  expect_no_message(parse_corr_table(matrix(c("1", ".35*", "", "1"), 2), key = key))
  expect_identical(sig_of(".35*", key = key), 0.1)
  expect_identical(sig_of(".35a", key = key), 0.01)
  expect_true(one(".35*")$key_assumed)
  expect_false(one(".35*", key = key)$key_assumed)
  expect_error(one(".35\u2020"), "not in the key.*\\(2,1\\)")
  expect_error(one(".35****"), "not in the key")
  expect_error(one(".35 (.04)"), "not in the key")
  dropped <- one(".35\u2020", key = "ignore")
  expect_identical(dropped$R[2, 1], 0.35)
  expect_true(all(is.na(dropped$sig)))
  expect_true("symbol removed" %in% dropped$changes$change)
  for (bad in list(0.05, c("*" = 5), c("*" = NA), "stars", stats::setNames(c(.05, .01), c("*", "\u2217")))) {
    expect_error(one(".35*", key = bad), "`key`")
  }
})

test_that("a value without a symbol claims something only if the user says so", {
  expect_identical(sig_of(".35"), NA_real_)
  expect_identical(sig_of(".05 ns"), 1)
  expect_identical(sig_of(".05n.s."), 1)
  text <- matrix(c("1", ".35*", ".05", "", "1", "", "", "", "1"), 3)
  tab <- quiet(parse_corr_table(text, unmarked = "ns"))
  expect_identical(tab$sig[lower.tri(tab$sig)], c(0.05, 1, NA)) # .35*, .05, empty
  expect_warning(parse_corr_table(matrix(c("1", ".3", "", "1"), 2), unmarked = "ns"),
    "claims that no")
  expect_error(one(".3", unmarked = "ns", key = "ignore"), "cannot be used")
})

test_that("empty cells stay empty", {
  text <- matrix(c("1", ".3", "\u2014", "ns", "", "1", ".2", ".1", "", "", "1", "-",
    "", "", "", "1"), 4)
  tab <- quiet(parse_corr_table(text))
  expect_identical(tab$R[lower.tri(tab$R)], c(.3, NA, NA, .2, .1, NA))
  expect_true(isSymmetric(tab$R))
  expect_true(all(is.na(tab$sig)))
  expect_identical(quiet(check_corr_psd(tab$R, decimals = tab$decimals))$verdict,
    "consistent")
})

test_that("cells that are not a number are errors, and impossible values stay", {
  for (x in c("abc", ".5a.", "?", "l.35", "(.35)", "< .01", ".3.5")) {
    expect_error(one(x), "\\(2,1\\)", info = x)
  }
  expect_identical(r_of("35"), 35)
  expect_error(check_corr_psd(one("35")$R, decimals = 2), "decimal point")
  expect_error(check_corr_psd(one("2.12")$R, decimals = 2), "minus sign")
})

test_that("triangles that differ are not mixed", {
  text <- matrix(c("1", ".30*", ".20", ".35", "1", ".10", ".25", ".15", "1"), 3)
  expect_error(quiet(parse_corr_table(text)), "triangles differ in 3 of 3.*lower")
  low <- quiet(parse_corr_table(text, triangle = "lower"))
  up <- quiet(parse_corr_table(text, triangle = "upper"))
  expect_identical(low$R[lower.tri(low$R)], c(.30, .20, .10))
  expect_identical(up$R[upper.tri(up$R)], c(.35, .25, .15))
  expect_identical(low$sig[2, 1], 0.05)
  expect_true(all(is.na(up$sig)))
  marks <- matrix(c("1", ".30*", ".30**", "1"), 2)
  expect_error(quiet(parse_corr_table(marks)), "different significance symbols")
  # marked in one triangle only
  marks[1, 2] <- ".30"
  expect_identical(quiet(parse_corr_table(marks))$sig[1, 2], 0.05)
  # another number of decimals: the wider range
  marks <- matrix(c("1", ".30", ".3", "1"), 2)
  expect_equal(parse_corr_table(marks)$decimals[1, 2], 1)
})

test_that("the diagonal is kept apart", {
  text <- matrix(c("(.85)", ".3", ".2", "", "[.7]", ".1", "", "", "\u2014"), 3)
  tab <- parse_corr_table(text)
  expect_identical(diag(tab$R), c(1, 1, 1))
  expect_identical(tab$diagonal, c(.85, .7, 1))
  expect_identical(tab$diagonal_decimals, c(2, 1, Inf))
  out <- check_disattenuated_psd(tab$R, tab$diagonal, decimals = 2,
    reliability_decimals = tab$diagonal_decimals)
  expect_identical(out$verdict, "consistent")
  expect_null(one(".3")$diagonal)
})

test_that("names and layout are recognized", {
  text <- cbind(c("1. Age", "2. Mood", "3. Sleep"), c("\u2014", ".3", ".2"),
    c("", "\u2014", ".1"))
  # the last column has nothing in it and was left out
  tab <- parse_corr_table(text)
  expect_identical(rownames(tab$R), c("1. Age", "2. Mood", "3. Sleep"))
  expect_identical(unname(tab$R[3, 1:2]), c(.2, .1))
  expect_match(tab$changes$change[1], "last column")
  with_means <- cbind(text, c("", "", ""), c("3.2", "1.1", "0.4"))
  expect_error(parse_corr_table(with_means), "means, standard deviations")
  R <- matrix(c("1", ".3", ".3", "1"), 2, dimnames = list(c("b", "a"), c("a", "b")))
  expect_error(parse_corr_table(R), "another order")
  expect_error(parse_corr_table(matrix("", 3, 3)), "no correlations")
  expect_error(parse_corr_table(1:3), "data frame or a matrix")
})

test_that("decimals that cannot be known are not made up", {
  num <- matrix(c(1, .3, .3, 1), 2)
  expect_warning(tab <- parse_corr_table(num), "lost the zeros")
  expect_null(tab$decimals)
  expect_identical(tab$R, num)
  R <- gen_clustered(6, n = 200, seed = 3)
  R[1, 2] <- R[2, 1] <- 0.5
  text <- matrix(sprintf("%.2f", R), 6)
  expect_no_warning(parse_corr_table(text))
  typo <- text
  typo[1, 2] <- typo[2, 1] <- ".5"
  typo[1, 3] <- typo[3, 1] <- ".40"
  expect_warning(parse_corr_table(typo), "fewer decimals than the others.*\\(1,2\\)")
  excel <- matrix(as.character(round(R, 2)), 6)
  expect_warning(parse_corr_table(excel), "none ends in zero")
})
