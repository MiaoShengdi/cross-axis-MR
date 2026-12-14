# Cross-axis Mendelian randomization of gut microbiota and 18 disease endpoints

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25017800-blue.svg)](https://doi.org/10.5281/zenodo.25017800)

Analysis code for the manuscript *Apparent cross-axis structure of gut
microbiota–disease associations is consistent with spectrum overlap and
instrument pleiotropy: a Mendelian randomisation study of 211 taxa and 18
diseases* (Frontiers in Genetics, special issue RT 82860).

The design pairs 211 MiBioGen taxa (197 unique names) with 18 FinnGen R12
endpoints grouped into four axes (gut, skin, brain, metabolic–liver), giving
3,798 exposure–outcome pairs analysed under one instrument-selection rule and
one sensitivity pipeline.

What the analysis shows, in one sentence: no pair survives FDR control, and the
apparent axis structure is accounted for by shared phenotype spectra, a shared
control pool and instrument pleiotropy, not by organ-specific microbial effects.

## Code maintainers

| Name | Role | Contact |
|---|---|---|
| Yang Liu | first author, analysis and code | 202530191299@hunnu.edu.cn · [@yyyyyyyLLLL](https://github.com/yyyyyyyLLLL) |
| Shengdi Miao | second author, code and archival | miaoshengdi@hunnu.edu.cn |

Correspondence about the manuscript: Yong Zhang, thaddeus@hunnu.edu.cn.

## Data

Raw data are not distributed here. All four sources are public.

- **Exposures**: MiBioGen gut microbiome GWAS summary statistics (18,340
  individuals, 24 cohorts). Place the file at `data/raw/MBG.allHits.p1e4.txt`.
- **Outcomes**: FinnGen release 12, <https://r12.finngen.fi/>. The 18 endpoints
  are listed in `R/00_config.R`; place them at
  `data/raw/finngen/<PHENOTYPE>.csv.gz` (the reverse step also reads the full
  summary statistics, `data/raw/finngen_R12_<PHENOTYPE>.gz`).
- **eQTL regions** for colocalisation: GTEx v8 (liver, transverse colon,
  sun-exposed skin) and eQTL Catalogue (DLPFC). One `.tsv` per gene in
  `data/raw/regions/`, with columns `snp`, `beta`, `se`, `pval`, `maf`, `n`.
- **Reverse MR**: MiBioGen harmonised files from the GWAS Catalog
  (`33462485-<GCST>-EFO_0007874.h.tsv.gz`) plus `data/raw/taxon_gcst_map.csv`,
  which maps taxon name to accession with columns `taxon,GCST`.

`data/README.md` documents how each source was retrieved and where the
conventions differ between them.

## Requirements

R 4.4.2 (2024-10-31, ucrt) was used throughout. The versions that produced the
results:

```
TwoSampleMR            0.6.29
ieugwasr               1.1.0.9000
MendelianRandomization 0.10.0
coloc                  5.2.3
susieR                 0.15.4
data.table             1.18.2.1
dplyr                  1.2.1
ggplot2                4.0.3
patchwork              1.3.2
cowplot                1.1.4
magick                 2.9.0
```

Newer versions of `TwoSampleMR` and `coloc` have changed defaults (coloc prior
handling, the random-effects switch), so exact reproduction needs these versions
or a diffed comparison. `openxlsx` is optional and only used to assemble the
composite supplementary workbook.

Two environment notes that cost time:

- **PostScript fonts.** The figure scripts use `cairo_pdf` with
  `base_family = "sans"`. Asking for `Arial` explicitly makes `pdf()` abort with
  *font family 'Arial' not found in PostScript font database*.
- **No LD panel on this machine.** The OpenGWAS API was unreachable and no 1000
  Genomes reference was available locally, so the reverse analysis prunes by
  1 Mb physical distance instead of LD clumping. This keeps slightly more
  variants than r² < 0.001 clumping, which inflates Q and therefore the standard
  errors; the reverse estimates are conservative. Swap in a clumping call if a
  panel is available.

## Running

From the repository root, in order:

```
Rscript run_all.R                    # the whole pipeline
Rscript run_all.R 03 04              # only the steps starting 03 or 04
Rscript R/03_run_mr.R                # or one script at a time
```

| Step | What it does |
|---|---|
| `R/01_prepare_exposure.R` | tidy exposures, drop palindromic SNPs, one record per SNP per taxon |
| `R/02_prepare_outcomes.R` | harmonise the 18 outcome files to a common schema |
| `R/03_run_mr.R` | all 3,798 pairs: IVW (main), MR-Egger, weighted median, weighted mode |
| `R/04_screen_axis.R` | Z-score matrix, D statistic, permutation and Mantel nulls, spectrum regression, leave-one-pair-out |
| `R/04b_sample_overlap.R` | control-sample overlap against pair-level Z correlation |
| `R/04c_recurrence_null.R` | cross-axis and within-axis recurrence against a cell-resampling null (10,000 draws without replacement, seed 20240103) |
| `R/05_coloc.R` | colocalisation, with prior, lead-SNP and window sensitivity |
| `R/06_robustness_power.R` | F statistics, mdes80, power, SE-inflation audit, headline numbers |
| `R/06b_alternative_estimators.R` | weighted mode and trimmed IVW for the nominal pairs |
| `R/07_export_tables.R` | supplementary tables, instrument-threshold sensitivity |
| `R/07b_positive_controls.R` | three published taxon–disease pairs, before and after removing pleiotropic loci |
| `R/08a–08d` | Figures 1–4 |
| `R/09_fig_supp.R` | Figures S1–S3 |
| `R/10_reverse_mr.R` | reverse MR for the 25 nominal pairs |
| `R/11_number_ledger.R` | one row per number quoted in the manuscript |
| `R/12_dedup_ledger.R` | independent-test ledger: 320 duplicate rows, 3,478 tests, and the same count when the printed OR/CI are rounded |
| `R/99_session_info.R` | records the R and package versions used |

Intermediate results go to `02_results/`, figures to `03_figures/`; both are
created on first run and both are git-ignored.

### Versioned scripts

`R/v12`, `R/v13`, `R/v15`, `R/v17`, `R/v19` and `R/v21` are additive to the
base pipeline and retain the scripts that produced the revised numbers and final
figures. They are not needed for the core 3,798-pair run; see each folder's
`CODE_MAP.md` for what changed and which output it writes. In particular,
`R/v21` fixes the reproducibility of the axis-label permutation, applies the
complete Li–Ji eigenvalue formula and rebuilds Figure 3 from the saved null.

## Outputs

| Path | Content |
|---|---|
| `02_results/MR_primary.csv` | 3,798 pairs: IVW estimate, Q, Egger intercept, FDR |
| `02_results/MR_long.csv` | same pairs under four estimators |
| `02_results/matrix_Z.csv` | 211 × 18 matrix of MR Z scores |
| `02_results/axis_test.csv`, `null_H2.csv` | observed D and its 10,000-permutation null |
| `02_results/Table22_spectrum_regression.csv` | axis versus spectrum regression |
| `02_results/Table18_loo_spectrum.csv` | leave-one-pair-out refits |
| `02_results/Table17_sample_overlap.csv` | control overlap per phenotype pair |
| `02_results/Table16_recurrence.csv` | recurrence counts and resampling P |
| `02_results/Table4_coloc.csv` | 588 gene rows, PP.H0–PP.H4 |
| `02_results/Table7_coloc_sensitivity.csv` | prior, lead-SNP and window sensitivity |
| `02_results/Table8_robust_estimators.csv` | weighted mode and trimmed IVW |
| `02_results/Table28_power.csv` | R², effective N, mdes80, power per pair |
| `02_results/Table15_positive_control.csv` | three positive controls |
| `02_results/reverse_MR_results.csv` | 25 nominal pairs, disease as exposure |
| `02_results/Table6G_number_ledger.csv` | every number in the text, with its source |
| `03_figures/Fig1..Fig4_*.png/pdf` | main figures, 300 dpi, 180 mm wide |
| `03_figures/FigS1..FigS4_*.png/pdf` | supplementary figures |

Every figure also has a `_gray.png` sibling: the palette uses four luminance
steps (`#24476B`, `#B04A3A`, `#6FA0A8`, `#E3B04B`) so that a greyscale printout
stays readable.

## Four details that are easy to get wrong

**Multiplicative random effects.** When Cochran's Q exceeds its degrees of
freedom the standard error is scaled by √(Q/df), and in this dataset that scales
SE up to 15.9-fold for 2,226 of 3,798 pairs. The scaling is correct, but it
moves the nominal-significance threshold with heterogeneity, so the fixed-effect
and random-effect specifications disagree about the overall picture (206 versus
166 nominal pairs; λ_GC 0.983 versus 0.735). Both are reported; neither is a
licence to pick the flattering one.

**λ_GC is not evidence of absence.** Because SE inflation pushes test statistics
down, a deflated λ (0.735) follows mechanically from the estimator, so quoting it
as independent evidence of "no signal" is circular. The same applies to the
deficit of nominal pairs: under multiplicative random effects 25 pairs fall below
P < 0.01 against 38 expected (P = 0.034), while under fixed effects 38 are
observed, exactly as expected. The honest statement is that the two
specifications bracket the null and cannot be distinguished from it; the negative
claim rests on the colocalisation and positive-control failures.

**MR-PRESSO is not reported, on purpose.** Its outlier test needs an adequate
instrument count to return a stable global statistic, and this dataset has a
median of 11 instruments per pair (range 3–21); the test returned no usable
statistic for most pairs. Trimmed IVW and the weighted mode take over that
robustness role, and both are reported in `Table8_robust_estimators.csv`.

**Q values are not interchangeable across tables.** `MR_primary.csv` and
`Table5_robustness.csv` compute Q along different paths, and the latter runs
about 11% higher. Figure 4A uses the primary table.

## Reproduction check

Run the pipeline and compare these lines with the console output; they are the
numbers the manuscript is built on.

| Quantity | Value |
|---|---|
| pairs analysed / independent tests after collapsing shared instrument sets | 3,798 / 3,478 (320 duplicate rows) |
| nominal at P < 0.05 / after de-duplication / at FDR < 0.05 | 166 / 145 / 0 |
| within-axis, between-axis correlation, D | 0.1368, 0.0433, 0.0935 (P < 1e-4) |
| Mantel r over the 153 off-diagonal cells | 0.2838 (P = 0.0005) |
| D after the six spectrum pairs are removed (unweighted two-group difference) | 0.0253 (P = 0.13) |
| spectrum regression: axis only / spectrum only / both | 0.0935 (R² 0.081) / 0.4066 (R² 0.332) / 0.0253 and 0.4114 (R² 0.337) |
| cross-axis recurrence at P < 0.05, de-duplicated | 31 observed vs 25.4 expected (P = 0.056) |
| within-axis recurrence at P < 0.05, de-duplicated | 18 observed vs 11.8 expected (P = 0.022) |
| control overlap, 153 pairs | 0.771–0.995, mean 0.968 |
| overlap against Z correlation | Pearson −0.248 (P = 0.002), Spearman −0.017 |
| largest SE inflation, i.e. largest √(Q/df) | 15.92 (FamilyXIIIAD3011group → coeliac) |
| pairs with I² > 0.5 | 424 (median 0.101) |
| mdes80 at 80% power | median 1.157, minimum 1.015 |

Three things to keep in mind when comparing with the submitted tables.

- Permutation P values move in the third decimal between seeds. Every script
  sets a seed, so a rerun is stable, but the null means can differ by a few
  tenths from the numbers written in an earlier draft.
- The Mantel denominator matters. Correlating all 324 entries of the 18 × 18
  matrix, diagonal included, inflates r to about 0.43; the diagonal is 1 by
  construction, so the test here uses the 153 off-diagonal pairs.
- The spectrum regression is reported here exactly as the scripts print it:
  0.0253 for the axis term (P = 0.29, two-sided) and 0.4114 for the spectrum term
  with R² = 0.3374 when the axis indicator is restricted to pairs that are not
  also same-spectrum. With overlapping coding the spectrum coefficient is 0.3861
  and R² is unchanged, because both codings span the same column space. Earlier
  drafts of the manuscript carried 0.0208 / 0.4117 / 0.3725 from a superseded
  build of this table; the submitted version uses the values above.

## Citation

```
Liu Y, Miao S, Wu J, Zhang Y. Apparent cross-axis structure of gut
microbiota-disease associations is consistent with spectrum overlap and
instrument pleiotropy: a Mendelian randomisation study of 211 taxa and 18
diseases. 2026. GitHub repository.
```

`CITATION.cff` is machine-readable and is picked up by GitHub's "Cite this
repository" button.

The archived release v1.0.0 is preserved on Zenodo and has its own DOI:

```
doi:10.5281/zenodo.25017800
```

Any release tagged on this repository is archived automatically by Zenodo, so a
version-specific DOI can also be cited.

## License

MIT. See `LICENSE`.

## Calibration devices and analysis priors (manuscript v31)

Every null reported in the manuscript is listed here with the script that
implements it, its draw count and its seed. Devices that were described in
earlier drafts but never implemented (column shuffling, curveball) have been
removed from the text rather than re-implemented, because neither can change
the multiset of nominal P values in a fixed matrix and therefore neither can
reproduce the reported expectations.

| Device | Implemented in | Draws | Seed | Output |
|---|---|---|---|---|
| Binomial expectation for a marginal count | `R/06_robustness_power.R` (`N x alpha`, `binom.test`) | analytic | none needed | printed to log |
| Axis-label permutation, D null | `R/v21/axis_null_v21.R`, `R/v22/D_sets_v22.R`, `R/04_screen_axis.R` | 10,000 | 20261209 | `02_results/axis_test.csv`, `null_H2.csv` |
| Cell resampling, recurrence null | `R/04c_recurrence_null.R` | 10,000 without replacement | 20240103 | `02_results/Table16_recurrence.csv`, `Table16c_within_axis_recurrence.csv` |
| Outcome-only baseline, 1,500 random SNPs | `R/v12/411_random_snp_null_v12.py` | 5,000 bootstrap, 10,000 axis permutations | 20261210 | `02_results/v12/413_random_snp_D_final.txt` |

Three further settings that the manuscript states explicitly:

- Colocalisation uses `p12 = 1e-4` as the primary prior and `1e-5` as a
  sensitivity scenario (`R/05_coloc.R`).
- Confidence intervals for D use 5,000 taxon-level bootstrap replicates that
  keep the endpoint correlation structure (`R/v22/D_sets_v22.R`).
- MR-PRESSO and radial screening in the full matrix use per-pair Bonferroni
  (`0.05 / L`) and a chi-square(1) cutoff at `1 - 0.05 / L` respectively
  (`R/v12/215_presso_radial_sim.R`); the global MR-PRESSO test (1,000
  simulations) is run only for the 24 pairs with P < 0.01
  (`R/v12/567_presso_v12.R`).
