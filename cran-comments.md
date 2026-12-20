## Submission

This is a new submission.

## Test environments

- GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release, oldrel-1)
- Ubuntu 24.04, R 4.3.3, `R CMD check --as-cran`
- local macOS (aarch64), R 4.5.2 (release)
- win-builder (x86_64-w64-mingw32), R-devel, via `devtools::check_win_devel()`

## R CMD check results

0 errors | 0 warnings | 1 note.

The one NOTE is the standard "New submission" flag; there are no other notes on
CRAN's machines. (A local `R CMD check --as-cran` additionally reports an
HTML-Tidy version note, which is specific to the local `tidy` install and does
not occur on the CRAN check farm.)

## Notes for the reviewer

* `urlchecker::url_check()` reports five DOI links in README.md as
  "403: Forbidden" (doi.org links to JSTOR, Oxford University Press, SIAM,
  Taylor & Francis and SAGE). Those publishers block automated requests; all
  five links resolve in a browser.
* The package was also checked with its suggested packages ('Rcsdp',
  'clusterGeneration') unavailable; examples, tests and the vignette pass.

* The package uses domain terms and author names that a spell-checker does
  not recognise but are spelled correctly and intentional: PSD (positive
  semidefinite), semidefinite, disattenuation, metascience, and the cited
  authors Higham and Rump. These are recorded in `inst/WORDLIST`, so
  `spelling::spell_check_package()` and the incoming spell-check pass with no
  spelling NOTE. The two references are given as `Authors (year) <doi:...>`.
* Long-running Monte-Carlo property tests are scaled down to a fast smoke on
  CRAN (via the `NOT_CRAN` environment variable) and run in full locally and
  in CI, so the check stays well within time limits.
* The package has no compiled code and writes no files outside `tempdir()`.
  The optional solver (suggested package 'Rcsdp') is run in a per-process
  subdirectory of `tempdir()`, because it writes a parameter file to its
  working directory; the original working directory is restored on exit.
* Suggested packages ('Rcsdp', 'clusterGeneration', 'fungible') are used conditionally,
  and tests that need them are skipped when they are not installed. The
  example for gen_model_error() uses @examplesIf, because 'fungible' needs
  R >= 4.5.
* The simulation functions (`gen_*()`) call `set.seed()` only when the user
  passes a `seed` argument; by default they leave the random number stream
  alone.
