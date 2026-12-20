# MetaBUS "beyond rounding" matrices checked against the source articles

Source list: `plots/data/metabus_beyond_rounding.csv`, ranked by excess (how far the smallest eigenvalue falls below the worst-case rounding bound (p−1)·0.5·10^−dec). MetaBUS matrices come from `ianhussey/pd-ness/data/matrixList.RData`.

Per-article folders contain `metabus_table*.csv` (the MetaBUS matrix), `article_table*.csv` (the matrix transcribed from the PDF) and `comparison_table*.csv` (every cell side by side; `diff` = MetaBUS − article). PDFs sit next to the folders. Code is in `code/` (`lib.py` plus one script per article).

**21 articles checked** (all among the ~100 worst matrices, plus a few lower-ranked second tables from the same papers). How they were obtained: open-access copies for 3; publisher PDFs through Uni Bern access (T&F, Sage, Wiley, APA) for the rest. Not checked: Simons 2007 (JAP-92-3-650; the only copy lacks the correlation table), Mulinge 2001 (HR-54-3-285; scanned PDF, 38 variables), ScienceDirect/Emerald articles (blocked).

## Headline

| Where the non-PD-ness comes from | Articles |
|---|---|
| **MetaBUS transcription error only** (printed table is PD or within rounding) | 10 |
| **Printed table itself is non-PD** beyond rounding | 11 (MetaBUS also adds errors in 6 of these) |

Hirschi & Valero has one table in each group. Its Study 1 counts under MetaBUS error, and the article is counted once, in the second group.

**MetaBUS error types:**
- Dropped or flipped minus signs (11 articles). This is by far the most common, and T&F PDFs that render "−" as "2" are a likely cause.
- Structural misreads (3). Column shifts that pull the Alpha column or the diagonal reliabilities into the correlations (Antonakis & House, Bourdage), and "decimals omitted" −04 read as −.40 (Boudreau).
- Digit misreads: .7x/.5x read as .3x (Wirtz, Hirschi, Gunia).
- Metadata: the N field is wrong (Martin-Krumm: 278 instead of 62 analysed), and the decimals field is overstated (Wickramasinghe: 3, though the table is 2 dp).

**Why printed tables are non-PD:**
- Sign typos in single cells, or blocks of inverted signs: Martin-Krumm, Hirschi S2, Haar & Spell, Gruys, Kim.
- Columns swapped relative to rows: Mauno.
- Correlations computed on different subsets (pairwise deletion, varying waves or n): Sung, Hyun. Country-level scores assigned to individuals or firms adds to this: Peretz, Hyun, García.
- Impossible correlations among exhaustive dummy sets: Lin.
- Tables that look garbled overall (stars inconsistent with N): Wickramasinghe, Lin.

**Near-rounding cases:** composites or derived variables in the same table make the matrix singular by construction, so small negative eigenvalues are expected (Gunia, Wirtz, Rego).

**Not Pearson correlations:** latent or interfactor correlations in Antonakis & House and Trépanier, though PD is still expected there. Everything else is Pearson, including point-biserial and phi for dummies.

## Summary table

Rank = position in `metabus_beyond_rounding.csv` by excess. "Article min eig" is the matrix as printed.

| Rank | Article | N, p | MetaBUS min eig | Article min eig | Bound | Verdict |
|---|---|---|---|---|---|---|
| 1 | EWOP-25-6-914 Mauno et al. 2016 | 926, 22 | −1.90 | **−1.90** | 0.105 | Printed table: Exhaustion/Vigour columns swapped vs rows in later waves. Swapping back gives +0.11. MetaBUS matches print exactly. |
| 2 | IJHRM-21-10-1617 Wickramasinghe 2010 | 68, 22 | −1.71 | **−0.50** | 0.105 | Printed table impossible. Stars inconsistent in 61/231 cells, r = −.89 implausible. MetaBUS adds 8 sign flips (checked against the published PDF) and decimals=3 when the table is 2 dp. |
| 3, 83 | JVB-58-1-53 Boudreau et al. 2001 T2, T1 | 1871, 22 / 1885, 26 | −1.66 / −0.66 | +0.34 / +0.31 | 0.105 / 0.125 | MetaBUS error: decimals omitted, so −04 was read as −.40 (every wrong cell is 10×). T1 uses pairwise deletion and is still PD. |
| 6 | LQ-25-4-746 Antonakis & House 2014 T4 | 418 leaders, 15 | −1.46 | +0.23 | 0.07 | MetaBUS shifted the Alpha column into the correlations (exact reconstruction). These are latent interfactor correlations. |
| 9 | IJSA-18-4-439 Gruys et al. 2010 (article T3) | 262, 16 | −1.27 | **−1.30** | 0.075 | Printed table: the other-report OCB/CWB block has inverted signs (OCB-I×OCB-O = −.73). That block goes from −0.75 to +0.21 when flipped. Other errors remain (supervisor rating × job points = −.91), around −0.43 after fixes. MetaBUS adds 1 sign flip. |
| 10 | IJHRM-24-17-3343 Darwish et al. 2013 | 99, 11 | −1.19 | +0.15 | 0.05 | MetaBUS dropped 4 minus signs. |
| 11 | IJHRM-26-6-875 Peretz et al. 2015 | "5000", 21 | −1.23 | **−1.24** | 0.10 | Printed table impossible. The country-level block alone is −1.13. Country scores were assigned to organisations across 22 countries, with likely varying n. MetaBUS has 1 digit error. |
| 14 | JAP-102-6-910 Sung et al. 2017 | 599 (varies), 22 | −1.07 | **−1.07** | 0.105 | Printed table impossible. Mixes waves with n = 908/830/599/815/149, so it is almost certainly computed on varying subsets. Odd test-retest values (.15, −.26). MetaBUS matches. |
| 27 | JAP-96-4-774 Gunia et al. 2011 (article T3) | 50 dyads, 8 | −0.82 | −0.004 | 0.035 | MetaBUS errors: .74 read as .44, plus 1 sign flip. The printed table is within rounding. It contains composites (Q&A = Q + A; S&O = S + O), so it is singular by design. |
| 31 | EWOP-21-4-518 Lavigne et al. 2012 T2 | 325, 10 | −0.81 | +0.13 | 0.045 | MetaBUS dropped 2 minus signs. |
| 33 | IJHRM-20-12-2471 García et al. 2009 | 2290, 22 | −0.83 | +0.06 | 0.105 | MetaBUS dropped 5 minus signs. Country GLOBE/Hofstede scores assigned to individuals. |
| 40 | EWOP-21-2-244 Rego et al. 2012 | 595, 11 | −0.75 | −0.002 | 0.05 | MetaBUS dropped 2 minus signs. Printed table within rounding (includes the positivity ratio and its square). |
| 41, 500 | IJHRM-24-5-966 Kim et al. 2013 (Korean / Chinese) | 288 / 230, 9 | −0.73 / −0.11 | **−0.73 / −0.11** | 0.04 | Printed table: 69 of 72 values negative, which looks like a typesetting error (age×rank −.64). An all-positive version is PD (+0.28 / +0.45). MetaBUS matches print. |
| 43 | WS-27-2-123 Trépanier et al. 2013 | 1179, 6 | −0.70 | +0.04 | 0.025 | MetaBUS dropped 2 minus signs (checked visually, because the PDF text layer drops minus signs). These are latent correlations. |
| 66 | IJHRM-22-5-1128 Lin 2011 | 57, 23 | −0.59 | **−0.56** | 0.011 | Printed table impossible. Two exhaustive dummy sets; "other cities"×Guangzhou = +.252 is impossible. 8 star inconsistencies. MetaBUS adds 3 sign flips and 1 value error. |
| 80 | IJHRM-26-6-806 Hyun et al. 2015 | 927 obs / 401 subsidiaries, 15 | −0.62 | **−0.33** | 0.07 | Printed table non-PD. The text says **pairwise deletion**, and the country-level institutional variables (assigned to subsidiaries) drive the negative eigenvalue (country block alone −0.30). MetaBUS dropped 5 minus signs, incl. performance×population −.51 → +.51. |
| 84 | IJHRM-20-8-1827 Haar & Spell 2009 | 184, 10 | −0.57 | **−0.57** | 0.045 | Printed table: job satisfaction × turnover intentions = +.79**, which is surely −.79. Fixed, the matrix is +0.13. MetaBUS matches print. |
| 93 | HP-25-3-179 Bourdage et al. 2012 | 262, 14 | −0.56 | +0.30 (without tenure) | 0.065 | MetaBUS error: the table has no Tenure column (tenure is correlated only with sex and age). MetaBUS read each row left to right into a Sex, Age, Tenure, … grid, so the diagonal alphas became correlations (e.g. tenure × H-H = .77). Exact reconstruction. |
| 212, 556 | JVB-88-1-220 Hirschi & Valero 2015 S2, S1 | 1226 / 350, 10 / 8 | −0.32 / −0.09 | **−0.30** / +0.26 | 0.045 / 0.035 | S2 printed table non-PD: CSE×confidence = −.48 is likely a sign typo (fixed: +0.22). MetaBUS also misread three .5x as .3x. S1: MetaBUS flipped one sign. |
| 303 | PID-35-7-1685 Martin-Krumm et al. 2003 | 62 analysed (MetaBUS: 278), 8 | −0.23 | **−0.23** | 0.035 | Printed table: anxiety×rebound = +.56 is likely a sign typo (fixed: +0.22). MetaBUS N is wrong (278 screened, 62 extreme-group); explanatory style is binary. |
| 304 | JOHP-18-2-121 Wirtz et al. 2013 | 43, 24 | −0.31 | −0.04 | 0.115 | MetaBUS misread four .7x as .3x (and .330 as .30). The printed table is within rounding; MAP is a composite of SBP/DBP. Listwise deletion, Pearson. |

## Checks requested

- **Precision.** All tables are 2 dp except Lin (3 dp) and Wickramasinghe (mostly 2 dp with two stray 3-dp values). MetaBUS's decimals field was right except for Wickramasinghe. Boudreau prints values with decimals omitted.
- **Pearson or not.** All tables are product-moment correlations (including dummies), except Antonakis & House (CFA interfactor correlations) and Trépanier (latent correlations). PD is still expected for those.
- **Pairwise deletion or varying n.** It is stated explicitly in Boudreau T1 (still PD) and Hyun (non-PD). It is strongly implied by the design in Sung (waves with different n) and Peretz (multi-country, N "5000"). Haar & Spell, Bourdage (N 260/262) and Wirtz use listwise or near-complete data. Nearly all other papers say nothing about missing data.
- **Significance stars vs N** were used as a sanity check. They exposed garbled tables in Wickramasinghe (61/231 inconsistent) and Lin (8 inconsistent).

## Implications for the PD analysis

1. About half of the worst MetaBUS matrices are not evidence about published tables at all; they are coding errors. Dropped minus signs are systematic enough that sign-flip detection (does flipping one cell restore PD?) could flag them automatically.
2. When the printed table is non-PD, the cause is usually a visible reporting error (a sign typo, swapped columns, inverted block) rather than rounding or legitimate pairwise deletion. Only Hyun, Sung and Peretz plausibly reflect varying-n computation, and even there the data were partly assigned at country level.
3. Matrices with composites or derived variables (Gunia, Wirtz, Rego) can legitimately sit just below zero within the rounding bound. They should be excluded or treated as expected-singular.


## Batch 2 (December 2026): port-flagged tables, sources available without manual downloads

Scope: the 871 MetaBUS tables that port certifies as inconsistent (`simulations/data/metabus_port_screen.csv`), minus the 21 articles above (836 tables in 801 articles). DOIs and open-access status came from OpenAlex. The only full texts reachable without manual steps were:
- Ian's local APA PsycArticles archive: 26 of the articles, as full-text XML (2012 onwards) or PDF (2011).
- One PubMed Central author manuscript.

Not used:
- Zotero held none of the 801.
- The publisher logins in the in-app browser had expired.
- About 100 other open-access PDFs exist on repositories, but saving them from the in-app browser needs a manual save confirmation, and the cloud container can't reach those hosts.

Method: tables were parsed from the XML (or transcribed from the PDF and checked by eye), variables were matched to MetaBUS by name, and every cell was compared. The printed table was then checked with port's `check_corr_psd()` / `excusable_delta()` at its printed precision, and `localize_psd_fault()` was run where it was inconsistent. Per-table results, with one line of explanation each, are in `batch2_results.csv`. The code is in `code/batch2/`.

Results for 28 tables in 27 articles:

| Verdict | Tables |
|---|---|
| MetaBUS extraction error (printed table is consistent) | 12 |
| Printed table inconsistent: sign typo, clear or probable (a single flip restores PSD) | 4 |
| Printed table inconsistent: one implausible cell (port, tentative) | 2 |
| Printed table inconsistent: impossible correlation between mutually exclusive dummies | 1 |
| Printed table inconsistent: benign structure (composite next to its parts, exhaustive dummies) | 3 |
| Printed table inconsistent: marginal (s* < 2), no single cause | 2 |
| Printed table inconsistent: diffuse, unexplained (likely unreported varying n) | 1 |
| Not checkable (table is an image in the archive) or layout unresolvable | 3 |

MetaBUS errors follow the same patterns as in batch 1:
- Sign flips. In JOHP-16-2-187, every flipped value carried significance stars.
- Digit misreads (.79 → .39, .73 → .33, −.08 → −.98).
- One more case of the alpha column being read into the correlations (JOHP-19-4-413).
- One −.11 entered as 1.00.

Two printed tables computed with pairwise deletion (stated n ranges) were nonetheless PSD.

## Batch 3: open-access repository copies (Dec 2026)

Source: after the environment's network allowlist was widened to the repositories hosting green/bronze open-access copies of the 801 flagged articles, 29 not-yet-checked articles could be downloaded (accepted manuscripts or published versions). The rest were blocked by publishers or bot checks (SSRN, ScienceDirect, Wiley), turned out to be the wrong file, or had already been checked. PDFs are git-ignored; copies are in `_work/oa/` on Ian's Mac.

Method: as in batch 2. Tables were read from the PDF text layer via PyMuPDF (unmapped minus glyphs restored); rotated or garbled tables were transcribed by eye from page images. Every cell was compared with MetaBUS, and the printed table was checked with port and `localize_psd_fault()`. Results, one line each, are in `batch3_results.csv`; code in `code/batch3/`.

Caveat: many copies are accepted manuscripts, so the printed (journal) table can differ. Two cases showed clear version differences (EWOP-23-4-511, JOB-21-2-185) and are marked inconclusive.

Results for 30 tables in 29 articles:

| Verdict | Tables |
|---|---|
| MetaBUS extraction error (printed table is consistent) | 7 |
| Printed table inconsistent: clear typo localized to one cell or row (fixing it restores PSD) | 8 |
| Printed table inconsistent: probable typos plus pairwise deletion | 1 |
| Printed table inconsistent: diffuse, no single cause | 1 |
| Both a printed typo and MetaBUS sign errors | 1 |
| Benign structure (composites next to their parts, difference scores, compositional shares, multilevel tables) | 9 |
| Inconclusive (manuscript differs from published version) | 2 |
| Not checkable (scanned PDF) | 1 |

Typical printed-table typos: a dropped "0" after the decimal point (".73" for .073, "0,65" for .065, "-0.95" for -0.095); sign flips that contradict the same cell in another sample or time point (self-control x violation +.54 vs -.56; exhaustion x cynicism -.51; exhaustion T1 x T2 printed "-75"); and one corrupted row (HRMJ-26-2-151: an education row at a different precision, without stars). The decimal typos are recognisable because the value has a different number of decimals from the rest of the table and no significance star.

MetaBUS errors are again mostly dropped minus signs (IJSA-11-4-253 has 14), plus -.01 read as -1.00, 0.00 read as 1.00, and an alpha read as a correlation.
