# v22 code map

v22 is a verification pass, not a new analysis pipeline. It re-derives every number that
appears in the manuscript, the eight figures and Supplementary Tables S1-S13 from the
archived inputs, and fixes the places where the earlier text and tables disagreed with the
computed values.

## Inputs

| File | Role |
|---|---|
| `02_results/MR_primary.csv` | 3,798 pairs; IVW estimate, Q, SE, P |
| `02_results/matrix_Z.csv` | 211 taxa x 18 endpoints matrix of MR Z scores |
| `02_results/Table4_coloc.csv` | 588 gene-endpoint posterior rows |
| `02_results/Table7_coloc_sensitivity.csv` | prior grid and window scenarios |
| `02_results/Table28_power.csv` | mdes80 and power at the observed OR |
| `02_results/v12/Table9_robust_estimators_v12.csv` | weighted median, mode, Egger |
| `00_exposure/exposure_clean.csv` | 2,804 instrument records, 2,195 unique SNPs |

## Scripts

| Script | Output |
|---|---|
| `D_sets_v22.R` | `D_sets_v22_R.csv`: D, bootstrap CI and permutation P for the full set, the pair-deduplicated set, the 16-endpoint set, the 12-spectrum reference combination and the seven axis-deletion sets |
| `make_fig3_v22.py` | `Figure3_axis_source_v22.png`: panels A-E of Figure 3, with panel D on the values from `D_sets_v22_R.csv` |
| `compose_fig3_v22.py` | `Figures6/Figure3.png`: assembled Figure 3 at 300 dpi, 2115 px wide |
| `rebuild_supp_v22.py` | `Supplementary_Tables_S1-S13_v22.xlsx`: S1 counts, S4 wording, S5 decomposition and regressions, S9 observed-OR row, S11 column layout, S13 ladder |

## Numbers fixed in v22

- D intervals: 0.0577-0.1307 (full), 0.0054-0.0798 (deduplicated), 0.0163-0.0880 (16 endpoints), -0.0556 to 0.0276 (12 spectra). Figure 3D and Supplementary Table S5(L) now use the same values.
- mdes80 median 1.162 (the text had 1.247).
- S1(C): 24 pairs at P < 0.01 and 3 at P < 0.001 (the sheet had 25 and 2).
- S5(B): the within-axis decomposition is recomputed from `matrix_Z.csv`, which removes a shifted row and restores the contribution percentages.
- S5(C): one regression table (axis only, spectrum only, both; 12 and 13 spectra) with coefficients from `reg_models.py`. The duplicate block is removed.
- S9: the observed-OR row now matches `Table28_power.csv` (median 0.153; quartiles 0.067 and 0.378).
- S11: the 588-row posterior block is rewritten on the 26-column schema. BF43 is `(PP.H4/PP.H3) x (p1p2/p12)`; for FAM163B it is 0.004227 at p12 = 1e-6, 1e-5 and 1e-4 and 0.001176 at 1e-3; no combination exceeds 1 (maximum 0.03354).
- S13: taxa, instrument records and pairs are reported for each threshold; "estimable" (at least one instrument) is distinguished from "two or more variants".

## Regression coefficients (reproduced)

| Model | Term | Estimate | SE | P | R2 |
|---|---|---|---|---|---|
| r ~ axis | same_axis | 0.09349421 | 0.02564861 | 0.00036699 | 0.08087928 |
| r ~ spectrum (12) | same_spectrum | 0.41372388 | 0.04123089 | 1.80e-18 | 0.40004977 |
| r ~ axis + spectrum (12) | same_axis | 0.00999261 | 0.02277655 | 0.66149318 | 0.40081863 |
| r ~ axis + spectrum (12) | same_spectrum | 0.40557923 | 0.04531849 | 1.26e-15 | |
| r ~ spectrum (13) | same_spectrum | 0.42526243 | 0.04566886 | 1.40e-16 | 0.36477457 |
| r ~ axis + spectrum (13) | same_axis | 0.02152255 | 0.02304084 | 0.35175128 | 0.36844831 |
| r ~ axis + spectrum (13) | same_spectrum | 0.40783941 | 0.04934884 | 6.87e-14 | |

The axis term raises R2 by 0.0008 (12 spectra) and 0.0037 (13 spectra).

## Paths

The scripts assume the archive layout above and write into `v22_OriginalResearch/`. Set
`CROSS_AXIS_ROOT` or edit the first path constant in each script if the archive lives
elsewhere. R was run under R 4.4.2; Python under 3.11 with pandas, numpy, matplotlib,
openpyxl and python-docx.
