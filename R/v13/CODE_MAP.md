# v13 code map

The scripts in this folder are the ones that produced the revised numbers and the v13
four-figure layout. They are additive: `R/01_*`–`R/11_*` remain the original pipeline and
still run, but the v12/v13 results cannot be reproduced from them alone.

| v12 script | What it changes | Supersedes |
|---|---|---|
| `402_mr_scan_v12.R` | joins heterogeneity and Egger statistics on `id.exposure` instead of taxon name; IVW SE inflated by Cochran Q/(L-1), Rucker Q as sensitivity | the name-keyed merge in the earlier scan |
| `402b_build_primary_v12.R` | rebuilds the 3,798-row primary table from the long output | `07_export_tables.R` for the primary table |
| `402c_alias_long.R` | adds Q/Q_df compatibility columns | — |
| `403_threshold_v12.R` | instrument-threshold ladder, keyed on identifier | `26_cross_phenotype_replication.R` |
| `407_replication_v12.R` | rebuilds the 24 nominal pairs | name-keyed selection |
| `408/410/412/416_coloc_*` | Bayes factors for H4 vs H3, lead-variant diagnostic, scenario runs at p12 = 1e-5 | `05_coloc.R` posteriors only |
| `415_robust_estimators_v12.R` | weighted median/mode/Egger/RAPS on the 24 nominal pairs | `06b_alternative_estimators.R` |
| `497_mhc_v12.R` | reruns the MHC-excluded scan with the identifier-keyed join (172/24/3, lambda 0.7379) | `205_mhc_sensitivity.R` |
| `503/509/511b_*` | rebuilds the axis-structure table (fit, variance partition, 48 spectrum-representative choices) | old S5 values in `02_results/` |
| `521_s3_rebuild.R` | leave-one-variant-out refits for the 24 nominal pairs (261 rows) | fixed 25-pair table |
| `567_presso_v12.R` | MR-PRESSO global test on the 24 v12 nominal pairs (range 0.386-0.947) | 25-pair validation table |
| `562_s11_full.py` | appends all 588 colocalisation posteriors at p12 = 1e-4 to S11 | 12-combination excerpt |
| `96–101_fig*_v12.py` | figures 1–4 and S1–S6; the four main figures are the v13 consolidated versions (2C TOST, 2D MHC Δlog OR, 3E endpoint strip, 4E outlier counts) | `08*/09_*` |

Notes
- `10_reverse_mr.R` prunes at 1 Mb (`PRUNE_KB <- 1000`), which is what Section 2.7 of the
  manuscript states; the forward instrument step prunes at 10 Mb.
- Scripts were run with R 4.4.2 and Python 3.13; the Python figure scripts expect
  `fig_style_v9.py` on the path.
- Outputs are written under `02_results/v12/`, which is the folder the manuscript cites.
