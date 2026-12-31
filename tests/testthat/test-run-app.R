test_that("the app ships with the package", {
  expect_identical(list_apps(), "port")
  dir <- system.file("apps", "port", package = "port")
  expect_true(file.exists(file.path(dir, "app.R")))
  expect_true(file.exists(file.path(dir, "example_correlation_matrix.csv")))
  expect_true(file.exists(file.path(dir, "www", "logo.png")))
})

test_that("run_app() rejects unknown apps", {
  expect_error(run_app("nope"), "should be")
})

test_that("the app tests its example file", {
  skip_on_cran()
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  dir <- system.file("apps", "port", package = "port")
  example <- file.path(dir, "example_correlation_matrix.csv")
  shiny::testServer(shiny::shinyAppDir(dir), {
    session$setInputs(
      file = list(name = basename(example), datapath = example),
      decimals = 2, rounding = "nearest", localize = 0
    )
    expect_match(output$check_print, "INCONSISTENT", fixed = TRUE)
  })
})
