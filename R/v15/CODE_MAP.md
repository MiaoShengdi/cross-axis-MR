# v15 code map

These scripts are additive to the v12/v13 pipeline. They reproduce the v15
sensitivity numbers and the final main/supplementary figure builds; the core
3,798-pair MR pipeline remains `R/01_*`–`R/12_*`.

| Script | What it does | Output |
|---|---|---|
| `calc_D_P.py` | D statistic and 10,000 axis-label permutations for all 18 endpoints, the four removed non-independent pairs, the 16-endpoint set and the 12-spectrum set | console |
| `calc_D_sets2.py` | bootstrap confidence intervals (20,000 replicates) and permutation P values for the same endpoint sets | `02_results/v15/D_sets_bootstrap.csv` |
| `calc_single_wald.py` | Wald ratios for the six reverse-MR pairs with one instrument, replacing missing multi-variant estimates | `02_results/v15/reverse_wald_single.csv` |
| `build_rev_v15.py` | merges the reverse-MR table with the single-variant Wald rows | `02_results/v15/reverse_MR_results_v15.csv` |
| `99_fig2_v15.py` | final Figure 2 (volcano, 24-pair forest, direction bars, MHC and outlier panels) | `03_figures/v15/Figure2.png/.pdf` |
| `103_figs_supp_composite_v15.py` | final composite supplementary Figures S1–S3 | `03_figures/v15/FigureS1–S3.png/.pdf` |
| `fig_style_v9.py` | shared palette and figure style; resolves the repository root from its own path | — |

Run the analysis scripts from the repository root, after the base pipeline has
created `02_results/MR_primary.csv`, `02_results/matrix_Z.csv`,
`02_results/reverse_MR_results.csv` and `02_results/reverse_MR_snp_level.csv`.
The figure scripts additionally need the v12 candidate-pair and TOST tables
(`03_figures/Table1_candidate_pairs_v12.csv`,
`02_results/v12/Table29b_tost_summary.csv`,
`02_results/v12/Table29c_tost_by_endpoint.csv`).

The v15 manuscript layout (figure placement, legends and page numbering) is a
production step, not part of the analysis code.
