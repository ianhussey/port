# Run the port Shiny app

Opens the point-and-click app that ships with port. Upload a reported
correlation matrix as a `.csv` or Excel file, and the app reads it with
[`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md),
tests it with
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md),
and shows where an inconsistency comes from with
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md),
[`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
and
[`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md).
The same app is on the [website](https://ianhussey.github.io/port/app/),
where it runs in your browser and does not need R.

## Usage

``` r
run_app(app = "port", ...)

list_apps()
```

## Arguments

- app:

  Name of the app to run. `list_apps()` gives the apps that are
  available. port has one, `"port"`.

- ...:

  Passed to
  [`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html), e.g.
  `launch.browser` or `port`.

## Value

`run_app()` is called for its side effect of starting the app and
returns what
[`shiny::runApp()`](https://rdrr.io/pkg/shiny/man/runApp.html) returns
once the app is closed. `list_apps()` returns a character vector of app
names.

## Details

The app needs packages that port only suggests: 'shiny' and 'bslib',
plus 'readxl' to read Excel files and 'writexl' to download the results.
`run_app()` stops with the install command if any are missing.

## Examples

``` r
list_apps()
#> [1] "port"
if (interactive()) {
  run_app()
}
```
