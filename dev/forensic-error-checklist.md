# Error checklist for forensic packages

> **Superseded.** Use the [new version of this checklist](https://github.com/lhdjung/design-guide/blob/main/forensic-error-checklist.md) ([plain text](https://raw.githubusercontent.com/lhdjung/design-guide/main/forensic-error-checklist.md)) in the design-guide repository, and add new kinds of error there. The text below is no longer updated.

Where errors usually come from in software that tests whether published statistics are possible (GRIM-type tests, p-value recalculation, correlation tables and so on). It is written for any such package. Lines marked **port**, [**recalc**](https://github.com/ianhussey/recalc), [**scrutiny**](https://github.com/lhdjung/scrutiny) or [**strait**](https://github.com/ianhussey/strait) are bugs that these packages actually had, with the issue number or the version that fixed them.

For every approximation, tolerance, default and fallback, ask first: **if this is slightly wrong, does it push toward flagging a sound study or toward missing an error?** Errors should fall on the side of not flagging, and the output should say when that happens.

Outputs shown as `# result` were run in R 4.3.3.

## 1. Rounding in the reported numbers

- [ ] **A printed value is a range, not a number.** .35 stands for .345 to .355. Look for any step that uses the printed value as exact, including steps that hold the *other* values fixed.
  **port:** `implied_interval()` did this by default and called about half of valid tables with a composite impossible (fixed in 0.10.0).
- [ ] **All inputs are rounded, not only the main one.** Means, SDs, test statistics, reliabilities and percentages each need their range. If several cells share one rounded input, they must share the same value of it.
  **port:** each corrected correlation was treated separately although cells share a reliability, so some impossible tables passed (0.8.0).
- [ ] **The number of decimals is a claim.** Reading `.50` as a number loses the trailing zero (`as.character(0.50)  # "0.5"`). Read reported values as text, or ask for the decimals and warn when they do not fit the values. Allow for decimals that differ within a table.
  **port:** one-decimal tables were tested at the default of two (warning since 0.10.0). Its MetaBUS count gave every cell the largest number of decimals in its table, and called 41 valid tables with mixed decimals inconsistent.
- [ ] **Several true values can lie behind one printed value.** Test all of them, not only the nearest.
  **scrutiny:** GRIMMER tried only the sum nearest to mean × n and flagged consistent results (#80).
- [ ] **What must hold together, and what need not.** One candidate has to meet all conditions at once. Ties are different: the mean may have been rounded up and the SD down.
  **scrutiny:** two checks passed on two different sums of squares, so an impossible result passed (#85). **strait:** `brimmest()` rounded the mean and SD in the same direction only, and called a possible report impossible (#14).
- [ ] **The rounding rule is unknown.** Half up, half away from zero, half to even and truncation all occur. They differ at ties, and half up and half away from zero differ only for negative numbers. Accept a result that is possible under any plausible rule, or make the rule an argument.
- [ ] **Range ends.** Decide whether each end is included. Including both is the lenient choice.
- [ ] **Clip ranges to possible values:** r to [-1, 1], p to [0, 1], SD to 0 or more, means to the scale limits.

## 2. Rounding in our own code

- [ ] **No rounding before the last step.** Search for `round()`, `signif()`, `format()`, `sprintf()` and values passed through CSV files. Rounding twice changes results: .3449 rounds to .345, which half up makes .35, while the correct value is .34.
- [ ] **Compare like with like.** Before comparing a recalculated value with a printed one, compare ranges, or round the recalculated value by the same rule as the printed one. Simulated tables need the same rounding as the published ones they are compared with.
  **port:** the generator was calibrated on unrounded simulated tables against rounded published ones (0.9.0).
- [ ] **`round()` and `sprintf()` do not round half up, and work on the stored binary value.** `round(0.285, 2)  # 0.28`, `round(2.5)  # 2`, `round(0.15, 1)  # 0.1`. `round()` for decimals also changed in R 4.0.0.
- [ ] **Printed output must not contradict the verdict.** A p-value of .0496 printed as ".05, significant", or a violation printed as 0, looks like a bug in the finding. Print enough digits, or "< .001".

## 3. Zeros, signs and exact values

- [ ] **A printed zero is rarely zero.** .00 can be -.004. p = .000 means p < .0005. An SD of 0.00 can be positive. Look for division by, or a log or sign of, a rounded value.
- [ ] **Signs disappear with rounding.** `sign(round(-0.004, 2))  # 0`. Counts of negative values change once values are rounded.
  **port:** a printed .00 was compared with small negative simulated values (0.9.0).
- [ ] **Negative zero.** `sprintf("%.2f", -0.004)  # "-0.00"`, which does not match "0.00" as text.
- [ ] **Printed ±1 and other limits.** r = 1.00 makes a matrix singular and Fisher's z infinite. p = 1.00 and percentages of 0 or 100 have similar problems.
  **port:** tables with r = 1.00 under truncation were always `undecided` (0.10.0).
- [ ] **Exact values are not rounded.** The diagonal of a correlation matrix, sample sizes and scale limits have no rounding range.

## 4. Floating point

- [ ] **No `==`, `%in%`, `floor()` or `ceiling()` on computed decimals.** `0.1 + 0.2 == 0.3  # FALSE`, `floor(0.29 * 100)  # 28`, `ceiling(0.07 * 100)  # 8`, `0.3 %in% seq(0, 1, .1)  # FALSE`.
- [ ] **Counting tests compare whole numbers.** Write range ends as fractions, for example 1025/1000, and multiply out. Results are exact below 2^53, about 9e15; refuse larger values. Snapping to the nearest limit with a small tolerance repairs some cases and breaks others.
  **scrutiny:** `(1.03 - 0.005) * 40 > 41  # TRUE`, although 41/40 is exactly 1.025. Such errors flagged results that real data give, and passed impossible ones (#86). **strait:** `trunc(113 / 25 * 100)  # 451`, not 452, made `brimmest()` reject a real sample. The first fix, snapping within 1e-9, misplaced other values (0.4.11, 0.5.0).
- [ ] **Long sequences drift.** `3.14 - 305 * 0.01 == 0.09  # FALSE`. Round each step back to its decimals.
  **scrutiny:** sequences failed from step 305 on (#83).
- [ ] **Range ends are computed decimals too.** `0.28 + 0.005 == 0.285  # FALSE`. Across the values .00 to .99, the upper end of one value differs from the lower end of the next in 19 of 100 cases.
- [ ] **Exact boundary cases.** Valid data can lie exactly on the limit: a total score with its subscales, duplicated variables, (.6, .8, 0). Computed smallest eigenvalues and determinants then come out slightly below zero, so a bare `< 0` flags valid data. Test with rounding switched off as well.
  **port:** `inconsistent_triples()` flagged 12 of 24 such triples (0.10.0).
- [ ] **Rounding ranges and floating-point tolerance are different things.** The first is about .005, the second about 1e-15. One must not stand in for the other. Search for every constant such as `1e-8` and check that it has a reason, a scale (absolute or relative) and a safe direction. The default tolerance of `all.equal()` is 1.5e-8.
- [ ] **Loss of precision.** `1 - pnorm(9)  # 0`, but `pnorm(9, lower.tail = FALSE)  # 1.1e-19`. Subtracting nearly equal numbers, and inverting a nearly singular matrix, have the same problem.
- [ ] **Limits overshot by a hair.** Clip before `sqrt(1 - r^2)`, `acos()` or `atanh()`: a computed r of 1.0000000000000002 gives `NaN`.
- [ ] **A result should not depend on the machine.** Check borderline verdicts on another operating system or linear algebra library.

## 5. Searches, solvers and verdicts

- [ ] **"Not found" is not "impossible".** Trace what happens when a search hits its iteration limit, a solver fails or `tryCatch()` returns `NULL`. The result must be `undecided`.
  **port:** an unsettled search was reported as `empty` (0.10.0).
- [ ] **A method that fails does not disappear.** When a value is compared with several methods, a method that stops with an error leaves the set smaller, and the value it would have explained is flagged. Use a fallback, or say which method was not tried.
  **recalc:** Fisher's exact test was dropped without a message when R could not compute it for a large table, so a correct p was flagged (0.10.0).
- [ ] **Every branch says what was found.** Read the last `else` of each verdict and its message. Ask which cases reach it that its author did not have in mind.
  **port:** tables with several possible one-cell repairs were labelled "no small explanation" (0.7.0).
- [ ] **Naming the culprit assumes one error.** With two errors, the one value that could repair everything alone can be a correct one. Test the search with several planted errors, and state the assumption next to the result.
  **port:** the verdict `cell` named a correct cell in 13 of 98 tables with two flipped signs (0.18.0 says so).
- [ ] **Preconditions are checked in code, not only in a comment.** Typical ones are invertible, positive definite, sorted, complete and n > p.
  **port:** `implied_interval()` inverted a matrix without checking that it was valid, and returned ranges that do not exist (0.7.0).
- [ ] **Shortcut searches.** A greedy search or early stop can miss the best answer. Compare with a full search on small cases.
  **port:** the search for wrong cells always started with cell (1, 2) (0.7.0), and a severity value was off by up to .003 (0.11.0).
- [ ] **Undecided and failed cases stay visible** in batch results and in reported percentages.

- [ ] **A missing input gives a missing verdict,** unless every possible value would lead to the same one.
  **strait:** a missing SD passed `brimmer()` (0.5.0). **scrutiny:** `audit()` counted cases without a result as inconsistent (1.0.0).
- [ ] **"Passed" is not "possible".** Most tests check necessary conditions only. Say so, or offer an exact test.
- [ ] **One fault, one count.** If a second test depends on the first, do not count both as failed.
  **strait:** a GRIM failure was also counted as a GRIMMER failure (0.6.1).
- [ ] **Plots make claims too.** Check shading, gaps and points outside the axis limits against the numbers.
  **strait:** gaps in a shaded region suggested that no SD was possible there (0.4.10).

## 6. Statistical assumptions

- [ ] **Is the test true of sample values, or only of population values?** If only of population values, sampling error alone can break it.
  **port:** `check_disattenuated_psd()` flagged 40% of sound studies with n = 200 and constructs correlated .9 (option added in 0.11.0).
- [ ] **Harmless explanations.** Look for pairwise deletion, other types of correlation, covariates, weights, imputation, corrected p-values or degrees of freedom, one-sided tests, and values combined from several samples. The output should name those that apply.
- [ ] **Which formula did the authors use?** SD with n or n - 1, SE printed as SD, pooled or Welch t, which standardizer for d. A mismatch with one formula is not an error if another common one fits.
- [ ] **Simulated results differ between runs.** A p-value from a Monte Carlo test, bootstrap or permutation cannot be reproduced exactly. Allow for its simulation error, or say that it cannot be tested.
  **recalc:** 31.5% of correct p-values from a simulated Fisher's test were flagged (0.10.0).
- [ ] **Sample size and number of items.** The n per analysis is often smaller than the n in the methods section. Means of multi-item scales have finer steps than single items. Sum scores are one whole number per person.
  **scrutiny:** GRIMMER was wrong for multi-item scales (#20). **strait:** sum scores were treated as item averages, which made GRIM too lenient (0.5.0).
- [ ] **Can the test detect anything here?** GRIM says nothing about a single-item mean with two decimals once n reaches 100. Report "not testable", not "passed".
- [ ] **Many tests.** With a non-zero false-positive rate, screening thousands of tables produces flags by chance. Report the rate for the whole table or article.

## 7. Reading the data

- [ ] **Number formats.** Test a Unicode minus sign, a decimal comma, a thousands separator, `.35**`, `<.001`, a dash for missing, and a missing leading zero. `as.numeric()` turns most of these into `NA`, and `suppressWarnings()` hides it.
- [ ] **Characters that change in copied text.** Some PDFs give a 2 for a minus sign, so that -.12 becomes 2.12, or drop it. An impossible value is then an input error, not a finding.
  **port:** answered `inconsistent` for 2.12 (0.18.0).
- [ ] **Excel adds false digits.** Excel can store .29 as `0.28999999999999998`, although the cell shows 0.29. Read as text, that looks like 17 decimals, so the rounding range almost disappears and correct results are flagged. Look for every step that counts decimals, in the package and in the scripts that prepare its input. Drop the false digits first, for example `as.character(signif(as.numeric(x), 15))  # "0.29"`, and warn when a count is implausible. Excel also drops zeros at the end (.50 becomes 0.5), so a count can be too low as well.
  **port:** its own count for tables given as text took the false digits as real, and flagged 14 of 40 valid tables (0.18.0). **recalc:** it does not count digits itself, but with digits counted this way its t-test check flagged 43 of 60 correct p-values.
- [ ] **Inequalities.** p < .05 is a range, not .05. F < 1 is not F = 1.
- [ ] **Inequalities keep their full range.** p < .001 reaches down to 0. If the code cuts it off at a smallest value, for example to turn it into a z, very strong effects fall outside the range.
  **recalc:** the cut limited z to about 8.2, and 7 of 400 correct mediation results were flagged (0.10.0).
- [ ] **Layout.** Check upper against lower triangle, a diagonal that holds reliabilities, shifted rows, and rows and columns in a different order. If something is overwritten, such as the diagonal, say so.
- [ ] **Rows and columns may be exchanged.** Check whether each test gives the same result for the transposed table. If not, try both layouts.
  **recalc:** the unpooled z-test for two proportions depends on which variable is in the rows, and only one layout was tried (0.10.0).
- [ ] **Columns keep their meaning.** Refer to them by name, not by position, also after reshaping, renaming or swapping groups.
  **scrutiny:** means and SDs were swapped in half of the rows of some results (#81).
- [ ] **R's own conversions.** `as.numeric(factor(c("10", "20")))  # 1 2`. `as.character(100000)  # "1e+05"`. `options(OutDec = ",")` changes the decimal mark in text.
  **scrutiny:** decimals were counted as zero under a decimal comma (1.0.0).
- [ ] **Rule out our own transcription error first.** Compare a flagged table with the article before interpreting it. This applies to databases such as MetaBUS as well.

## 8. Settings and R

- [ ] **No silent default for anything that only the article can tell.** This covers decimals, number of items, type of data and what the "SD" is. Require it, and let the error message explain how to find it.
  **scrutiny:** decimals, `items_averaged` and `data_type` have no default since 1.0.0. The old default of one item silently tested scale means as single items (#94). **port:** the checks assumed two decimals, and flagged valid tables printed to one (0.13.0 requires `decimals`).
- [ ] **Settings reach every function.** Follow `decimals`, the rounding rule and tolerances from the user's call to the last helper, the batch version, the app and the scripts. Look for a second function that quietly uses its own default. Results should record the settings they were made with.
  **port:** the app passed the rounding rule only to the main check. The localizer, triples and intervals assumed ordinary rounding (0.14.0).
  **scrutiny:** `audit()` tested again without the original rounding settings, which could reverse a result (1.0.0).
- [ ] **Argument names.** R accepts shortened names, so an outdated or wrong name can silently match another argument. Putting `...` before optional arguments prevents this.
- [ ] **Invalid settings stop with an error:** negative or fractional decimals, negative widths, `NA`.
  **port:** three functions accepted such values (0.10.0).
- [ ] **`NA` in conditions.** `isTRUE(NA > 0)` is `FALSE`, `all(logical(0))` is `TRUE`, and `max(numeric(0))` is `-Inf`. Missing must not end up as "passed" or "failed".
- [ ] **Small sizes.** Try one row, two variables, no flagged cells. Watch for `1:length(x)`, `sample(x, 1)` with a single number, and matrices that turn into vectors without `drop = FALSE`.
- [ ] **Random numbers.** Set and record seeds. Check that conditions do not share a random stream by accident.
  **port:** a shared stream made the calibration stop early (0.9.0).
- [ ] **Borrowed code and dependencies.** A published algorithm or another package can contain the bug. Test it like your own, and follow its issues.
  **scrutiny:** the GRIMMER bug in #80 was in every released version of the algorithm.
- [ ] **Stale results.** Saved results and rendered reports must come from the current version.
  **port:** a cached MetaBUS screen from an older version left 10 tables undecided that the current version settles.

## 9. Consistency between functions

A user who has learned one function expects the next one to work the same way. Where it does not, they get a wrong result without a message, or give up on a table that could be tested. Make a table of all exported functions against their arguments, defaults, accepted inputs, warnings and outputs, and explain every gap.

- [ ] **The same argument accepts the same values everywhere,** and means the same thing. Try each form that one function accepts (a single number, one per variable, one per cell, `Inf`) in all others.
  **port:** `decimals` could differ by cell in the main check, but not in the functions that look for the wrong cell. `check_disattenuated_psd()` took such input with only a recycling warning from R, and gave a wrong critical reliability (0.17.0).
- [ ] **Batch versions can do what the single version can.** Published tables differ in decimals, sample size and rounding, so each table needs its own settings.
  **port:** `check_corr_psd_batch()` took one `decimals` for all tables, so the MetaBUS report had to call it once per table (0.17.0).
- [ ] **No argument is ignored without a message.** Look for combinations in which one argument makes another irrelevant, and stop with an error.
  **port:** `localize_psd_fault()` ignored `decimals` and `rounding` when it was given the result of a check instead of a table (0.17.0).
- [ ] **All functions accept the table as it is printed.** Articles print one triangle, names, blank cells, and sometimes reliabilities on the diagonal. If one function can read this, so should the rest.
  **port:** a table with only one triangle filled in, or typed as text, worked in `check_corr_input()` but stopped with an error in the tests (0.17.0). Since 0.19.0 all tests take only numbers, and one parser reads every other form.
- [ ] **The same problem gives the same warning,** whichever function the user calls first.
  **port:** one-decimal tables tested at two decimals gave a warning in the main check, but not in `inconsistent_triples()` or `implied_interval()` (0.17.0).
- [ ] **Results use the names of the user's variables,** not only their positions. A wrong position in a report accuses the wrong correlation.
  **port:** cells were reported as (1,2) even if the table had names (0.17.0).
- [ ] **One idea, one name.** Verdicts, units and columns have the same name and the same wording in every output, including batch tables and plots. Compare `verdict`, `status` and `TRUE`/`FALSE` for the same question.
  **port:** `check_witness()` returned `inconsistent = TRUE` where other functions return a `verdict` (0.17.0).
- [ ] **Differences that are intended are explained** in the help page. A simulation function may have a default that a test of published numbers must not have.

## Tests that catch most of this

1. **Start from valid data.** Generate raw data, calculate the statistics, round them with each rule and at 1, 2 and 3 decimals, and run the test. An exact test must never flag these. Include singular data, small samples and values near 0 and ±1.
2. **Plant known errors** and record how many are found, so that a fix for false positives does not quietly stop the test from finding anything.
3. **Change what should not matter.** Reordering variables, reversing a variable's sign or swapping groups must leave the verdict the same.
4. **Move in one direction.** Wider rounding ranges must never turn `consistent` into `inconsistent`.
5. **Check with a second method:** exact whole-number arithmetic, a full search on small cases, or another package. For small samples, list every possible dataset and compare all verdicts, under every rounding rule. scrutiny and strait both do this.
6. **Test at the boundary,** exactly on it and just to either side.
7. **Give every function the same inputs.** Run one table in every form (one triangle, names, text, blank cells, decimals per cell) through all functions and compare the verdicts, warnings and errors.
