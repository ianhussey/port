# The same table, in every form in which it is printed, through every function.

vars <- c("age", "stress", "mood", "sleep")
num <- matrix(
  c(1, 0.91, 0.92, 0.13, 0.91, 1, -0.88, 0.05, 0.92, -0.88, 1, 0.21, 0.13, 0.05,
    0.21, 1),
  4, dimnames = list(vars, vars)
)
lower_only <- function(R) {
  R[upper.tri(R)] <- NA
  R
}
upper_only <- function(R) {
  R[lower.tri(R)] <- NA
  R
}
as_text <- matrix(sprintf("%.2f", num), 4, dimnames = dimnames(num))
printed <- lower_only(as_text)
printed[2, 1] <- ".91**"
printed[3, 2] <- "\u2212.88*"
diag(printed) <- "\u2014"
from_file <- data.frame(Variable = vars, unname(printed), check.names = FALSE)

forms <- list(
  lower = lower_only(num), upper = upper_only(num), text = as_text,
  printed = printed, data_frame = as.data.frame(num), from_file = from_file
)

# Results without what may differ: the column names of the input.
functions <- list(
  check = function(R) check_corr_psd(R, decimals = 2)[c("verdict", "b_upper", "witness")],
  localize = function(R) {
    localize_psd_fault(R, decimals = 2)[c("verdict", "implicated", "notes", "vars")]
  },
  triples = function(R) inconsistent_triples(R, decimals = 2),
  interval = function(R) implied_interval(R, c("mood", "stress"), decimals = 2),
  excusable = function(R) excusable_delta(R),
  witness = function(R) check_witness(R, c(1, -1, -1, 0), decimals = 2),
  disattenuated = function(R) {
    check_disattenuated_psd(R, 0.9, decimals = 2, reliability_decimals = 2)$verdict
  },
  disattenuate = function(R) unname(disattenuate(R, 0.9)),
  input = function(R) check_corr_input(R, decimals = 2)
)

test_that("every function reads every form of a table", {
  for (f in names(functions)) {
    expected <- functions[[f]](num)
    for (form in names(forms)) {
      expect_equal(functions[[f]](forms[[form]]), expected, info = paste(f, form))
    }
  }
})

test_that("decimals are counted in tables given as text", {
  expect_equal(check_corr_psd(as_text)$delta, 0.005)
  expect_equal(check_corr_psd(printed)$verdict, "inconsistent")
  mixed <- printed
  mixed[4, 1] <- ".131"
  fault <- localize_psd_fault(mixed)
  D <- matrix(2, 4, 4)
  D[4, 1] <- D[1, 4] <- 3
  R <- num
  R[4, 1] <- R[1, 4] <- 0.131
  expect_true(fault$mixed)
  expect_equal(fault$severity, localize_psd_fault(R, decimals = D)$severity)
  # What the user declares wins
  expect_equal(suppressWarnings(check_corr_psd(as_text, decimals = 1))$delta, 0.05)
  expect_equal(suppressWarnings(check_corr_psd(as_text, delta = 0.1))$delta, 0.1)
  # Typed differently in the two triangles: the wider range
  both <- as_text
  both[1, 4] <- ".1"
  both[4, 1] <- ".10"
  expect_equal(suppressWarnings(check_corr_psd(both))$delta, 0.05)
  # Numbers have lost their zeros, also next to a text column
  expect_error(check_corr_psd(num), "Set `decimals`")
  part <- data.frame(a = c(1, 0.5), b = c(".5", "1"))
  expect_error(check_corr_psd(part), "Set `decimals`")
  expect_equal(check_corr_psd(part, decimals = 2)$verdict, "consistent")
  sci <- matrix(c("1", "1e-2", "1e-2", "1"), 2)
  expect_error(check_corr_psd(sci), "Set `decimals`")
  expect_error(check_corr_psd(matrix(c("1", ".5a", ".5a", "1"), 2)), "not a number")
})

test_that("decimals of reliabilities are counted on a text diagonal", {
  R <- matrix(c(".81", ".60", ".20", ".60", ".7", ".15", ".20", ".15", ""), 3)
  out <- check_disattenuated_psd(R, "diagonal")
  expect_equal(out$reliability_decimals, c(2, 1, Inf))
  N <- matrix(c(.81, .60, .20, .60, .7, .15, .20, .15, NA), 3)
  same <- check_disattenuated_psd(N, "diagonal", decimals = 2,
    reliability_decimals = c(2, 1, Inf))
  expect_equal(out$verdict, same$verdict)
  expect_equal(out$forward, same$forward)
})

test_that("a table with gaps in both triangles is still refused", {
  R <- num
  R[1, 2] <- NA
  expect_error(check_corr_psd(R, decimals = 2), "must be symmetric")
  R <- num
  diag(R)[2] <- NA
  expect_error(check_corr_psd(R, decimals = 2), "Diagonal")
})

test_that("results name the variables", {
  check <- check_corr_psd(num, decimals = 2)
  expect_named(certificate(check)$witness, vars)
  expect_output(print(check), "age 0.5", fixed = TRUE)
  fault <- localize_psd_fault(check)
  expect_output(print(fault), "(1,2) age & stress", fixed = TRUE)
  tr <- inconsistent_triples(num, decimals = 2)
  expect_equal(c(tr$var_i, tr$var_j, tr$var_k), vars[1:3])
  iv <- implied_interval(num, c("stress", "mood"), decimals = 2)
  expect_equal(c(iv$i, iv$j), 2:3)
  expect_equal(c(iv$var_i, iv$var_j), vars[2:3])
  expect_error(implied_interval(num, c("stress", "moot"), decimals = 2), "moot")
  expect_match(
    localize_psd_fault_batch(list(num), decimals = 2, quiet = TRUE)$implicated,
    "(1,2) age & stress", fixed = TRUE
  )
  expect_equal(dimnames(disattenuate(num, 0.9)), dimnames(num))
  big <- num
  big[1, 2] <- big[2, 1] <- 1.2
  expect_match(paste(check_corr_psd(big, decimals = 2)$note, collapse = " "),
    "age & stress")
  whole <- num
  whole[1, 2] <- whole[2, 1] <- 91
  expect_error(check_corr_psd(whole, decimals = 2), "age & stress")
  # Without names, or with names that only repeat the position
  for (R in list(unname(num), as.data.frame(unname(num)))) {
    expect_true(is.na(inconsistent_triples(R, decimals = 2)$var_i))
    expect_output(print(localize_psd_fault(R, decimals = 2)), "(1,2), (1,3)",
      fixed = TRUE)
  }
})

test_that("every function warns about the same signs of typing errors", {
  set.seed(1)
  X <- matrix(stats::rnorm(1200), 200) + stats::rnorm(200)
  R <- round(stats::cor(X), 1)
  coarse <- "fits 1 decimal"
  expect_warning(check_corr_psd(R, decimals = 2), coarse)
  expect_warning(localize_psd_fault(R, decimals = 2), coarse)
  expect_warning(inconsistent_triples(R, decimals = 2), coarse)
  expect_warning(implied_interval(R, c(1, 2), decimals = 2), coarse)
  expect_warning(check_witness(R, 1:6, decimals = 2), coarse)
  expect_warning(check_disattenuated_psd(R, decimals = 2), coarse)
  R <- num
  rownames(R) <- rev(vars)
  expect_error(excusable_delta(R), "another order")
  expect_error(disattenuate(R, 0.8), "another order")
})

test_that("localize_psd_fault() does not ignore arguments", {
  check <- check_corr_psd(num, decimals = 2)
  expect_error(localize_psd_fault(check, decimals = 2), "Leave out")
  expect_error(localize_psd_fault(check, delta = 0.1), "Leave out")
  expect_error(localize_psd_fault(check, rounding = "truncate"), "Leave out")
})

test_that("batch functions accept settings per table", {
  mats <- list(a = unname(num), b = unname(num)[1:3, 1:3], c = printed)
  D <- matrix(2, 4, 4)
  dec <- list(a = D, b = 1, c = 2)
  rules <- c("truncate", "nearest", "floor")
  for (batch in list(check_corr_psd_batch, localize_psd_fault_batch)) {
    run <- function(...) suppressWarnings(batch(mats, ..., quiet = TRUE))
    all_of <- run(decimals = dec, rounding = rules)
    for (i in 1:3) {
      one <- suppressWarnings(batch(mats[i], decimals = dec[[i]],
        rounding = rules[i], quiet = TRUE))
      expect_equal(all_of[i, ], one)
    }
    expect_equal(run(decimals = dec[c("c", "a", "b")]), run(decimals = dec))
    expect_equal(run(decimals = c(2, 2, 2)), run(decimals = 2))
    expect_equal(run(delta = c(0.005, 0.005, 0.005)), run(delta = 0.005))
    expect_error(run(decimals = 1:2), "one per table \\(3\\)")
    expect_error(run(decimals = c(x = 1, b = 1, c = 2)), "names")
    expect_error(run(decimals = 2, rounding = "up"), "rounding")
    expect_error(batch(mats[1:2], quiet = TRUE), "Set `decimals`")
    expect_equal(batch(mats["c"], quiet = TRUE)$verdict[1] == "error", FALSE)
  }
})

test_that("check_disattenuated_psd() uses the rounding rule", {
  shift <- function(R, by) {
    R[upper.tri(R) | lower.tri(R)] <- R[upper.tri(R) | lower.tri(R)] + by
    R
  }
  R <- matrix(c(1, .70, .60, .70, 1, .65, .60, .65, 1), 3)
  rel <- c(.73, .71, .69)
  # Rounded down, .70 means .70 to .71: the range of .705 at half the step
  down <- check_disattenuated_psd(R, rel, decimals = 2, reliability_decimals = 2,
    rounding = "floor")
  D <- shift(R, 0.005)
  near <- port:::.disattenuated_box(
    D, rel, port:::.reported_box(D, NULL, 0.005, "nearest"), rel + 0.01
  )
  floor_box <- port:::.disattenuated_box(
    R, rel, port:::.reported_box(R, 2, NULL, "floor"), rel + 0.01
  )
  expect_equal(floor_box[c("lo", "hi", "min_abs")], near[c("lo", "hi", "min_abs")])
  expect_equal(down$rounding, "floor")
  expect_output(print(down), "rule: floor")
  # Valid tables, truncated: never flagged under that rule
  set.seed(4)
  for (k in 1:15) {
    L <- matrix(stats::rnorm(12), 6)
    C <- stats::cov2cor(L %*% t(L))
    r <- stats::runif(6, 0.85, 0.99)
    A <- trunc(C * sqrt(outer(r, r)) * 100) / 100
    diag(A) <- 1
    out <- suppressWarnings(check_disattenuated_psd(A, trunc(r * 100) / 100,
      decimals = 2, reliability_decimals = 2, rounding = "truncate"))
    expect_equal(out$verdict, "consistent")
    expect_equal(out$observed_verdict, "consistent")
  }
})

test_that("localize_psd_fault() gives the input warning once", {
  R <- diag(6)
  R[1:3, 1:3] <- c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1)
  said <- character()
  withCallingHandlers(localize_psd_fault(R, decimals = 2), warning = function(w) {
    said <<- c(said, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_length(said, 1L)
})
