# Package index

## Reading a printed table

- [`parse_corr_table()`](https://ianhussey.github.io/port/reference/parse_corr_table.md)
  : Read a correlation table as it is printed

## Testing a reported matrix

Is any positive semidefinite matrix consistent with the rounded values?

- [`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
  : Decide whether a rounded correlation matrix can be positive
  semidefinite

- [`check_corr_psd_batch()`](https://ianhussey.github.io/port/reference/check_corr_psd_batch.md)
  : Screen a corpus of correlation matrices

- [`check_corr_input()`](https://ianhussey.github.io/port/reference/check_corr_input.md)
  : Check a correlation table for typing and reading errors

- [`check_corr_stars()`](https://ianhussey.github.io/port/reference/check_corr_stars.md)
  : Check significance levels against the correlations and the sample
  size

- [`certificate()`](https://ianhussey.github.io/port/reference/certificate.md)
  :

  Extract the inconsistency certificate from a `corr_psd_check`

- [`check_witness()`](https://ianhussey.github.io/port/reference/check_witness.md)
  : Check a witness vector against a reported correlation table

- [`excusable_delta()`](https://ianhussey.github.io/port/reference/excusable_delta.md)
  : Smallest reporting imprecision that could excuse a matrix

## Locating and explaining a violation

- [`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
  : Localize the fault in an inconsistent-given-rounding correlation
  matrix
- [`localize_psd_fault_batch()`](https://ianhussey.github.io/port/reference/localize_psd_fault_batch.md)
  : Batch fault localization over a list of matrices
- [`inconsistent_triples()`](https://ianhussey.github.io/port/reference/inconsistent_triples.md)
  : Scan for rounding-robust inconsistent triples
- [`implied_interval()`](https://ianhussey.github.io/port/reference/implied_interval.md)
  : Implied interval for a correlation cell (and single-cell imputation)
- [`fault_evidence()`](https://ianhussey.github.io/port/reference/fault_evidence.md)
  : Accessor for the raw fault-localization evidence

## Disattenuated correlations

- [`disattenuate()`](https://ianhussey.github.io/port/reference/disattenuate.md)
  : Disattenuate a correlation matrix for measurement (un)reliability
- [`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
  : Check whether a disattenuated correlation matrix can be valid

## Simulating realistic correlation matrices

Generators calibrated on published correlation tables, and stress-test
variants.

- [`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  [`gen_clustered_high_loadings()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  [`gen_clustered_composite()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
  : Simulate realistic published correlation matrices (clustered
  constructs)
- [`gen_model_error()`](https://ianhussey.github.io/port/reference/gen_model_error.md)
  : Add model error to a generated correlation matrix
- [`gen_onion()`](https://ianhussey.github.io/port/reference/gen_onion.md)
  : Random correlation matrices by the onion method
- [`print(`*`<corr_draw>`*`)`](https://ianhussey.github.io/port/reference/print.corr_draw.md)
  : Print a simulated correlation matrix and its details

## Perturbing correlation matrices

Transcription errors, p-hacking and fabrication, for simulations of
detection power.

- [`perturb_sign_flip()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
  [`perturb_reverse_variable()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
  [`perturb_decimal_shift()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
  [`perturb_digit_transpose()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
  [`perturb_shift_cells()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
  [`perturb_swap_columns()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
  [`perturb_fill_order()`](https://ianhussey.github.io/port/reference/perturb_transcription.md)
  : Perturb a correlation matrix: transcription errors
- [`perturb_p_hack()`](https://ianhussey.github.io/port/reference/perturb_qrp.md)
  [`perturb_mediation()`](https://ianhussey.github.io/port/reference/perturb_qrp.md)
  [`perturb_fabricate()`](https://ianhussey.github.io/port/reference/perturb_qrp.md)
  : Perturb a correlation matrix: p-hacking and fabrication

## Package

- [`port`](https://ianhussey.github.io/port/reference/port-package.md)
  [`port-package`](https://ianhussey.github.io/port/reference/port-package.md)
  : port: Certify Whether a Rounded Correlation Matrix Can Be PSD
- [`run_app()`](https://ianhussey.github.io/port/reference/run_app.md)
  [`list_apps()`](https://ianhussey.github.io/port/reference/run_app.md)
  : Run the port Shiny app
