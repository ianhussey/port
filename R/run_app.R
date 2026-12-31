#' Run the port Shiny app
#'
#' Opens the point-and-click app that ships with port. Upload a reported
#' correlation matrix as a `.csv` or Excel file, and the app reads it with
#' [parse_corr_table()], tests it with [check_corr_psd()], and shows where an
#' inconsistency comes from with [localize_psd_fault()], [implied_interval()]
#' and [inconsistent_triples()]. The same app is on the
#' [website](https://ianhussey.github.io/port/app/), where it runs in your browser
#' and does not need R.
#'
#' The app needs packages that port only suggests: 'shiny' and 'bslib', plus
#' 'readxl' to read Excel files and 'writexl' to download the results.
#' `run_app()` stops with the install command if any are missing.
#'
#' @param app Name of the app to run. `list_apps()` gives the apps that are
#'   available. port has one, `"port"`.
#' @param ... Passed to [shiny::runApp()], e.g. `launch.browser` or `port`.
#'
#' @return `run_app()` is called for its side effect of starting the app and
#'   returns what [shiny::runApp()] returns once the app is closed.
#'   `list_apps()` returns a character vector of app names.
#'
#' @examples
#' list_apps()
#' if (interactive()) {
#'   run_app()
#' }
#' @export
run_app <- function(app = "port", ...) {
  app <- match.arg(app, list_apps())
  needed <- c("shiny", "bslib", "readxl", "writexl")
  missing <- needed[!vapply(needed, requireNamespace, logical(1),
                            quietly = TRUE)]
  if (length(missing) > 0) {
    stop("The ", app, " app needs ", paste0("'", missing, "'", collapse = ", "),
         ". Install with install.packages(c(",
         paste0('"', missing, '"', collapse = ", "), ")).", call. = FALSE)
  }
  shiny::runApp(system.file("apps", app, package = "port"),
                display.mode = "normal", ...)
}

#' @rdname run_app
#' @export
list_apps <- function() {
  list.files(system.file("apps", package = "port"))
}
