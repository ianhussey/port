# Notes for coding agents (and people) working on port

`port` is an R package that tests whether a published, rounded correlation table is possible. A wrong `inconsistent` verdict can lead to an unfounded accusation, so avoiding false positives comes before speed, detection rate and convenience.

## Before a bug review, or a change to any calculation

Read the [error checklist for forensic packages](https://github.com/lhdjung/design-guide/blob/main/forensic-error-checklist.md) ([plain text](https://raw.githubusercontent.com/lhdjung/design-guide/main/forensic-error-checklist.md)) and go through its sections one by one. It is shared by several packages and kept in the design-guide repository, so do not copy it here. If you cannot open it, say so. In a review, report for each section what you checked and what you found, including "nothing found". Reproduce a suspected bug with a small example before reporting it.

After fixing a bug:

1. Add a regression test that fails without the fix.
2. If the bug is of a kind the checklist does not cover, propose adding it there, in design-guide. If the kind is covered, add nothing.

## Rules that are easy to break

- A solver or search may only propose an answer. `inconsistent` needs a witness that passes the rigorous bound (`R/witness.R`, `R/witness-matrix.R`, `R/rigor.R`). `consistent` with `certified = TRUE` needs a matrix that passes `.verify_psd()` (`R/verify.R`).
- A search that did not settle the question returns `undecided`. It never becomes one of the other verdicts.
- Do not add or widen a tolerance to make a test pass. State what error it covers and which verdict it favors.

## Conventions

- For each pull request that is a meaningful addition, raise the version in `DESCRIPTION` and add an entry to `NEWS.md`.
- Breaking changes are fine. Do not add deprecation warnings or aliases for old names.
- US spelling (`Language: en-US`).
- Files outside the built package (`simulations/`, `application/`, `manuscript/`, `dev/`) are listed in `.Rbuildignore`. They and the Shiny app (`inst/apps/port/`) call the package, so check them when an argument, default or verdict changes.
- While working, run the test files that cover your change, for example `testthat::test_local(filter = "boundaries")`. Run them all before opening a pull request.
