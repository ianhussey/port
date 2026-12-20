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
for the main entry point,
[`localize_psd_fault()`](https://ianhussey.github.io/port/reference/localize_psd_fault.md)
for locating the source of an inconsistency,
[`check_disattenuated_psd()`](https://ianhussey.github.io/port/reference/check_disattenuated_psd.md)
for disattenuated correlations, and
[`gen_clustered()`](https://ianhussey.github.io/port/reference/gen_clustered.md)
for simulating realistic correlation matrices. The package README and
website (<https://ianhussey.github.io/port/>) describe the mathematics
and the rigor guarantee.

## See also

Useful links:

- <https://ianhussey.github.io/port/>

- <https://github.com/ianhussey/port>

- [doi:10.5281/zenodo.21434236](https://doi.org/10.5281/zenodo.21434236)

- Report bugs at <https://github.com/ianhussey/port/issues>

## Author

**Maintainer**: Ian Hussey <ian.hussey@unibe.ch>
([ORCID](https://orcid.org/0000-0001-8906-7559)) \[copyright holder\]
