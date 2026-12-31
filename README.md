# Cross-axis Mendelian randomisation audit: 211 MiBioGen taxa × 18 FinnGen endpoints

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25661343-blue.svg)](https://doi.org/10.5281/zenodo.25661343)
[![Microorganisms](https://img.shields.io/badge/Microorganisms-accepted%2031%20December%202026-2ea44f.svg)](docs/Acceptance-Certificate-microorganisms-4811901.pdf)

Analysis code for the manuscript accepted for publication in *Microorganisms* (MDPI):

> Organ-axis patterning or shared endpoint architecture? A full-matrix
> Mendelian randomisation calibration audit of 211 MiBioGen taxa across
> 18 FinnGen endpoints

The design pairs 211 MiBioGen taxa (197 unique names) with 18 FinnGen R12
endpoints grouped into four prespecified axes (gut, skin, brain,
metabolic–liver), giving 3,798 exposure–outcome pairs estimated under one
instrument rule and one sensitivity pipeline. Nothing is selected by
significance: the pair is the unit and the denominator is fixed.

What the analysis shows: no pair survives FDR control, the apparent axis
structure collapses once disease spectra are represented once, and recurrence
at nominal thresholds is explained by taxa that accumulate many hits rather
than by axis assignment. Colocalisation and reverse MR add no pair-level
support.

## Publication status

Accepted for publication in *Microorganisms* (MDPI; ISSN 2076-2607) on
31 December 2026 — manuscript ID `microorganisms-4811901`.

Authors: Yang Liu, Shengdi Miao, Jinxin Wu, Yong Zhang.

![Certificate of acceptance](docs/Acceptance-Certificate-microorganisms-4811901.png)

The signed certificate is also available as a PDF:
[`docs/Acceptance-Certificate-microorganisms-4811901.pdf`](docs/Acceptance-Certificate-microorganisms-4811901.pdf).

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
conventions differ.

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
| `R/04_screen_axis.R` | Z-score matrix, D statistic, 10,000 axis-label permutations (seed 20261209), spectrum regression on the 153 unordered pairs, leave-one-pair-out |
| `R/04b_sample_overlap.R` | control-sample overlap against pair-level Z correlation |
| `R/04c_recurrence_null.R` | cross-axis and within-axis recurrence against a cell-resampling null (10,000 draws without replacement, seed 20240103) |
| `R/04d_degree_preserving.R` | recurrence null with both margins fixed (200,000 2×2 swaps, thinning 20, burn-in 2,000, seed 20240103) |
| `R/04e_spectrum_permutation.R` | spectrum coefficient with spectrum labels permuted within each axis (10,000 permutations, seed 20261211; `Table22b_spectrum_permutation.csv`) |
| `R/04j_instrument_clusters.R` | Jaccard clustering of taxon instrument sets (22 taxa in 17 clusters at h = 0.2) and adjusted Rand index at k = 4 (−0.0574) |
| `R/05_coloc.R` | reduced colocalisation check at p12 = 1e-4, writing `*_repro.csv`; the archived Tables 4 and 7 come from `R/12_coloc_eqtlcat.R` and `R/v12/408_coloc_sensitivity_v12.R` |
| `R/06_robustness_power.R` | F statistics, mdes80, power, SE-inflation audit, headline numbers |
| `R/06b_alternative_estimators.R` | exploratory weighted mode and trimmed IVW at P < 0.05 (166 pairs; not reported; Table S7 comes from 415 and 301) |
| `R/06c_equivalence.R` | TOST equivalence at OR margins of 10%, 15% and 20% |
| `R/06d_coloc_bf.R` | BF43 from the unrounded `v12/Table7b_coloc_BF.csv` (`Table21_coloc_bf.csv`) |
| `R/07_export_tables.R` | supplementary tables, instrument-threshold sensitivity |
| `R/07b_positive_controls.R` | three published taxon–disease pairs, before and after removing pleiotropic loci |
| `R/08a–08d` | legacy Figures 1–4 scripts; the submitted eight-figure plates are built by `R/v25/make_figs_v25.py` |
| `R/09_fig_supp.R` | legacy supplementary figure script, not used in the current submission |
| `R/10_reverse_mr.R` | reverse MR for the 24 pairs at P < 0.01 (19 distinct estimates; IVW for ≥2 variants, Wald ratio for 1; `TableS12_reverse_mr.csv`) |
| `R/11_number_ledger.R` | one row per number quoted in the manuscript |
| `R/12_dedup_ledger.R` | independent-test ledger for shared instrument sets |
| `R/99_session_info.R` | records the R and package versions used |

Intermediate results go to `02_results/`, figures to `03_figures/`; both are
created on first run and both are git-ignored.

### Versioned scripts

`R/v12`, `v13`, `v15`, `v17`, `v19`, `v21`, `v22`, `v23`, `v24` and `v25` are
additive to the base pipeline and retain the scripts that produced the revised
numbers and final figure plates. They are not needed for the core 3,798-pair
run; see each folder's `CODE_MAP.md`. In particular:

- `R/v21/axis_null_v21.R` fixes the reproducibility of the axis-label
  permutation.
- `R/v22/D_sets_v22.R` recomputes D under endpoint and spectrum deletion.
- `R/v12/301_mr_raps_round5.R` adds MR-RAPS to the Table S7 estimator set.
- `R/v25/make_figs_v25.py` builds Figures 1–8 from the saved results.

## Outputs

| Path | Content |
|---|---|
| `02_results/MR_primary.csv` | 3,798 pairs: IVW estimate, Q, Egger intercept, FDR |
| `02_results/MR_long.csv` | same pairs under four estimators |
| `02_results/matrix_Z.csv` | 211 × 18 matrix of MR Z scores |
| `02_results/axis_test.csv`, `null_H2.csv` | observed D and its 10,000-permutation null |
| `02_results/Table22_spectrum_regression.csv` | axis versus spectrum regression on 153 unordered pairs |
| `02_results/Table22b_spectrum_permutation.csv` | within-axis endpoint-label permutation for the spectrum coefficient |
| `02_results/Table18_loo_spectrum.csv` | leave-one-pair-out refits |
| `02_results/Table17_sample_overlap.csv` | control overlap per phenotype pair |
| `02_results/Table16_recurrence.csv` | recurrence counts and cell-resampling P |
| `02_results/Table17_degree_preserving.csv` | recurrence counts with both margins fixed |
| `02_results/Table20_equivalence.csv` | TOST results at three OR margins |
| `02_results/Table4_coloc.csv` | 588 gene rows, PP.H0–PP.H4 |
| `02_results/Table7_coloc_sensitivity.csv` | prior, lead-SNP and window sensitivity |
| `02_results/Table21_coloc_bf.csv` | prior-free BF43 for each stored posterior |
| `02_results/Table8_robust_estimators.csv` | weighted mode and trimmed IVW |
| `02_results/Table28_power.csv` | R², effective N, mdes80, power per pair |
| `02_results/Table15_positive_control.csv` | three positive controls |
| `02_results/reverse_MR_results.csv` | 24 pairs, disease as exposure (19 estimates) |
| `02_results/Table6G_number_ledger.csv` | every number in the text, with its source |

Every figure also has a `_gray.png` sibling: the palette uses four luminance
steps (`#24476B`, `#B04A3A`, `#6FA0A8`, `#E3B04B`) so that a greyscale printout
stays readable.

## Reproduction check

Run the pipeline and compare these lines with the console output; they are the
numbers the manuscript is built on.

| Quantity | Value |
|---|---|
| pairs analysed / unique variants | 3,798 / 2,195 |
| nominal at P < 0.05 / P < 0.01 / P < 0.001 / FDR < 0.05 | 172 / 24 / 3 / 0 |
| binomial expectation at the same thresholds | 189.9 / 38.0 / 3.8 |
| genomic inflation λGC | 0.737 (deflated) |
| mean within-axis, between-axis correlation; D (95% bootstrap CI) | 0.136, 0.043, 0.0935 (0.0577–0.1307) |
| axis-label permutation P for D | 0.0012 |
| D after removing four nested pairs | 0.0415 (P = 0.023) |
| D after representing each of 12 spectra once | −0.0148 (P = 0.708) |
| spectrum regression: axis / spectrum / R² | 0.0100 (P = 0.662) / 0.4056 (P_perm = 6.0×10⁻⁴) / 0.401 |
| cross-axis recurrence, cell null | 34 observed vs 33.1 expected (P = 0.45) |
| within-axis recurrence, cell null | 23 vs 15.7 (P = 0.015) |
| cross-axis recurrence, both margins fixed | 34 vs 36.6 (P = 0.91) |
| within-axis recurrence, both margins fixed | 23 vs 19.1 (P = 0.13) |
| equivalent to the null at OR margins ±10% / ±15% / ±20% | 14.9% / 33.8% / 50.3% |
| median power at OR 1.10 / median mdes80 | 0.227 / 1.157 |
| colocalisation: combinations / > 0.5 at p12 = 1e-4 / at 1e-5 | 588 / 12 / 1 |
| FAM163B–type 2 diabetes BF43 at p12 = 1e-6, 1e-5, 1e-4 | 4.23×10⁻³ / 4.24×10⁻³ / 4.26×10⁻³ (favours two distinct variants) |
| outcome-only baseline D (1,500 variants) | 0.1044 (P = 0.0001) |
| reverse MR | 24 pairs → 19 estimates |
| positive controls reaching nominal P < 0.05 | 0 / 3 |
| Q > df / maximum Q / maximum SE inflation | 2,208 (58.1%) / 232.5 / 15.2-fold |

Three things to keep in mind when comparing with the submitted tables.

- Permutation P values move in the third decimal between seeds. Every script
  sets a seed, so a rerun is stable, but null means can differ by a few tenths
  from earlier drafts.
- The spectrum regression uses the 153 unordered endpoint pairs. An earlier
  build regressed both orders of each pair (306 rows), which left the
  coefficients unchanged but halved the residual degrees of freedom and
  understated the P values.
- The joint model is the standard adjusted specification, `same_axis +
  same_spectrum`. Because every shared-spectrum pair also shares an axis, the
  spectrum coefficient (0.4056) is the increment over same-axis pairs that do
  not share a spectrum. A non-overlapping coding (`axis_only + spectrum`) gives
  0.4156 for the same fitted surface; that is a total contrast against pairs
  sharing neither, not the adjusted coefficient, and is not reported.
- The 153 endpoint pairs are not independent, so the OLS P for the spectrum
  coefficient (1.3×10⁻¹⁵) is descriptive only. `R/04e_spectrum_permutation.R`
  keeps the 18 × 18 correlation matrix fixed and permutes spectrum labels among
  endpoints within each axis; the reported P is 6.0×10⁻⁴.
- The axis-label permutation redistributes the four axis labels but does not
  hold spectrum membership fixed. It therefore calibrates the naive partition;
  the spectrum term in the regression is what separates axis from spectrum.

## Four details that are easy to get wrong

**Multiplicative random effects.** When Cochran's Q exceeds its degrees of
freedom the standard error is scaled by √(Q/df), and in this dataset that scales
SE up to 15.2-fold. The scaling is correct, but it moves the nominal-significance
threshold with heterogeneity: 206 pairs reach P < 0.05 under the fixed-effect
standard error and 172 after Q-inflation. Both are reported; neither is a licence
to pick the flattering one.

**λGC is not evidence of absence.** Because SE inflation pushes test statistics
down, a deflated λ (0.737) follows mechanically from the estimator, so quoting it
as independent evidence of "no signal" is circular. The same applies to the
deficit of nominal pairs: at P < 0.01, 24 pairs are observed against 38.0
expected, while under fixed-effect standard errors the count matches expectation.
The two specifications bracket the null and cannot be distinguished from it; the
negative claim rests on the spectrum-adjusted model, the outcome-only baseline
and the positive-control failures.

**MR-PRESSO has two roles.** At least one outlier was flagged in 120 pairs, which
is a screening result. The global distortion test, which needs an adequate
instrument count, was run only for the 24 pairs at P < 0.01 and is reported as a
post hoc sensitivity analysis. Trimmed IVW and weighted mode cover the rest.

**Q values are not interchangeable across tables.** `MR_primary.csv` and
`Table5_robustness.csv` compute Q along different paths, and the latter runs
about 11% higher. Figure 4A uses the primary table.

## Citation

```
Liu Y, Miao S, Wu J, Zhang Y. Organ-axis patterning or shared endpoint
architecture? A full-matrix Mendelian randomisation calibration audit of
211 MiBioGen taxa across 18 FinnGen endpoints. Microorganisms 2026
(accepted 31 December 2026). GitHub repository.
```

`CITATION.cff` is machine-readable and is picked up by GitHub's "Cite this
repository" button.

The current archived release (v2.0.0) is preserved on Zenodo: <https://doi.org/10.5281/zenodo.25661343>. The concept DOI <https://doi.org/10.5281/zenodo.25017799> always resolves to the latest version.
The repository is the living version; the revised-manuscript numbers are the ones in the current release.
