# Error checklist for forensic packages

Where errors usually come from in software that tests whether published statistics are possible (GRIM-type tests, p-value recalculation, correlation tables and so on). It is written for any such package. Lines marked **port** are bugs that this package actually had.

For every approximation, tolerance, default and fallback, ask first: **if this is slightly wrong, does it push toward flagging a sound study or toward missing an error?** Errors should fall on the side of not flagging, and the output should say when that happens.

Outputs shown as `# result` were run in R 4.3.3.

## 1. Rounding in the reported numbers

- [ ] **A printed value is a range, not a number.** .35 stands for .345 to .355. Look for any step that uses the printed value as exact, including steps that hold the *other* values fixed.
  **port:** `implied_interval()` did this by default and called about half of valid tables with a composite impossible (fixed in 0.10.0).
- [ ] **All inputs are rounded, not only the main one.** Means, SDs, test statistics, reliabilities and percentages each need their range. If several cells share one rounded input, they must share the same value of it.
  **port:** each corrected correlation was treated separately although cells share a reliability, so some impossible tables passed (0.8.0).
- [ ] **The number of decimals is a claim.** Reading `.50` as a number loses the trailing zero (`as.character(0.50)  # "0.5"`). Read reported values as text, or ask for the decimals and warn when they do not fit the values. Allow for decimals that differ within a table.
  **port:** one-decimal tables were tested at the default of two (warning since 0.10.0).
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

- [ ] **No `==`, `%in%`, `floor()` or `ceiling()` on computed decimals.** `0.1 + 0.2 == 0.3  # FALSE`, `floor(0.29 * 100)  # 28`, `ceiling(0.07 * 100)  # 8`, `0.3 %in% seq(0, 1, .1)  # FALSE`. Counting tests such as GRIM should work in whole numbers of the last decimal.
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
- [ ] **Every branch says what was found.** Read the last `else` of each verdict and its message. Ask which cases reach it that its author did not have in mind.
  **port:** tables with several possible one-cell repairs were labelled "no small explanation" (0.7.0).
- [ ] **Preconditions are checked in code, not only in a comment.** Typical ones are invertible, positive definite, sorted, complete and n > p.
  **port:** `implied_interval()` inverted a matrix without checking that it was valid, and returned ranges that do not exist (0.7.0).
- [ ] **Shortcut searches.** A greedy search or early stop can miss the best answer. Compare with a full search on small cases.
  **port:** the search for wrong cells always started with cell (1, 2) (0.7.0), and a severity value was off by up to .003 (0.11.0).
- [ ] **Undecided and failed cases stay visible** in batch results and in reported percentages.

## 6. Statistical assumptions

- [ ] **Is the test true of sample values, or only of population values?** If only of population values, sampling error alone can break it.
  **port:** `check_disattenuated_psd()` flagged 40% of sound studies with n = 200 and constructs correlated .9 (option added in 0.11.0).
- [ ] **Harmless explanations.** Look for pairwise deletion, other types of correlation, covariates, weights, imputation, corrected p-values or degrees of freedom, one-sided tests, and values combined from several samples. The output should name those that apply.
- [ ] **Which formula did the authors use?** SD with n or n - 1, SE printed as SD, pooled or Welch t, which standardizer for d. A mismatch with one formula is not an error if another common one fits.
- [ ] **Sample size and number of items.** The n per analysis is often smaller than the n in the methods section. Means of multi-item scales have finer steps than single items.
- [ ] **Can the test detect anything here?** GRIM says nothing about a single-item mean with two decimals once n reaches 100. Report "not testable", not "passed".
- [ ] **Many tests.** With a non-zero false-positive rate, screening thousands of tables produces flags by chance. Report the rate for the whole table or article.

## 7. Reading the data

- [ ] **Number formats.** Test a Unicode minus sign, a decimal comma, a thousands separator, `.35**`, `<.001`, a dash for missing, and a missing leading zero. `as.numeric()` turns most of these into `NA`, and `suppressWarnings()` hides it.
- [ ] **Inequalities.** p < .05 is a range, not .05. F < 1 is not F = 1.
- [ ] **Layout.** Check upper against lower triangle, a diagonal that holds reliabilities, shifted rows, and rows and columns in a different order. If something is overwritten, such as the diagonal, say so.
- [ ] **Rule out our own transcription error first.** Compare a flagged table with the article before interpreting it. This applies to databases such as MetaBUS as well.

## 8. Settings and R

- [ ] **Settings reach every function.** Follow `decimals`, the rounding rule and tolerances from the user's call to the last helper, the batch version, the app and the scripts. Look for a second function that quietly uses its own default.
- [ ] **Invalid settings stop with an error:** negative or fractional decimals, negative widths, `NA`.
  **port:** three functions accepted such values (0.10.0).
- [ ] **`NA` in conditions.** `isTRUE(NA > 0)` is `FALSE`, `all(logical(0))` is `TRUE`, and `max(numeric(0))` is `-Inf`. Missing must not end up as "passed" or "failed".
- [ ] **Small sizes.** Try one row, two variables, no flagged cells. Watch for `1:length(x)`, `sample(x, 1)` with a single number, and matrices that turn into vectors without `drop = FALSE`.
- [ ] **Random numbers.** Set and record seeds. Check that conditions do not share a random stream by accident.
  **port:** a shared stream made the calibration stop early (0.9.0).
- [ ] **Stale results.** Saved results and rendered reports must come from the current version.
  **port:** a cached MetaBUS screen assumed two decimals everywhere: 811 inconsistent tables instead of 871.

## Tests that catch most of this

1. **Start from valid data.** Generate raw data, calculate the statistics, round them with each rule and at 1, 2 and 3 decimals, and run the test. An exact test must never flag these. Include singular data, small samples and values near 0 and ±1.
2. **Plant known errors** and record how many are found, so that a fix for false positives does not quietly stop the test from finding anything.
3. **Change what should not matter.** Reordering variables, reversing a variable's sign or swapping groups must leave the verdict the same.
4. **Move in one direction.** Wider rounding ranges must never turn `consistent` into `inconsistent`.
5. **Check with a second method:** exact whole-number arithmetic, a full search on small cases, or another package.
6. **Test at the boundary,** exactly on it and just to either side.
