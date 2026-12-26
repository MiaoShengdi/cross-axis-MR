# Revised analysis scripts and summary outputs

This folder contains the scripts added during the revision of the manuscript
(Microorganisms, MDPI). They cover the additional analyses reported in the
revised text:

- `v36_threshold_D.R` — instrument-threshold ladder (1e-5, 1e-6, 5e-8) and
  within- versus between-axis separation statistic D.
- `v36_pruning_two_step.R` — physical-pruning window sensitivity (1, 5, 10,
  20 Mb) with the two-step heterogeneity-calibrated IVW estimator.
- `v36_mibiogen_subset.R`, `v36_query_r13*.R`, `v36_r13_*.py` — extraction,
  forward and reverse Mendelian randomisation against FinnGen release 13 for
  version comparison.
- `make_fig1_v36.py`, `make_fig6_v36.py`, `make_fig7_v36.py`, `export_tif.py`
  — redrawn Figure 1, Figure 6 and Figure 7 panels and 300-dpi TIFF export.
- `test_tabix.R` — tabix connectivity check used during data extraction.

Summary tables are stored in `02_results/v36/`. They include the deduplicated
524-gene colocalisation analysis (`Table_S11_dedup524_v36.csv`), the
leave-one-out D sensitivity analysis (`Table_S18_leave_one_out_D.csv`),
threshold-ladder results, and FinnGen R13 forward/reverse summary tables.
Raw FinnGen and MiBioGen summary statistics are not redistributed here; they
are publicly available from the source consortia.