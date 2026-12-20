# port: Certify Whether a Rounded Correlation Matrix Can Be PSD

Given a reported correlation matrix whose off-diagonal entries are
rounded to a fixed number of decimals,
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
decides whether *any* positive semidefinite (PSD) matrix is consistent
with the induced rounding box. The tool is designed for
research-integrity / forensic metascience: its payload is certifying
**inconsistency** (no PSD matrix fits the rounding box), which is
evidence that a reported matrix cannot be a genuine correlation matrix.

## Details

See
[`check_corr_psd()`](https://ianhussey.github.io/port/reference/check_corr_psd.md)
for the main entry point and the package README for the mathematics and
the rigor guarantee.

## See also

Useful links:

- <https://github.com/ianhussey/port>

- Report bugs at <https://github.com/ianhussey/port/issues>

## Author

**Maintainer**: Ian Hussey <ian.hussey@unibe.ch>
