# v19 code map — six-figure composite build

This folder contains the scripts that turn the nine separate figure files of the
previous submission version into the six composite figures used in the v19/v20
manuscript, plus the two supplementary figures.

All scripts read the panel-level PNGs produced by the earlier `R/08*` and
`R/09_fig_supp.R` scripts (kept in `03_figures/Figures1-9` in the working
directory) and write into the manuscript folder. Image paths are absolute in the
original working copy; change them to your own paths before rerunning.

| Script | Purpose |
|---|---|
| `compose6.py` | Builds Figure 1–6 by cropping panels from the old nine-figure set. `cells` holds the crop box of every panel, `white` and `extra_white` the boxes that remove the old panel letters and stray labels, `LAY` the row/column layout. Canvas width is 2115 px (7.05 in at 300 dpi); each row must stay ≤ 6.94 in or the letter header is clipped. Panels are trimmed, then rescaled to the target width with LANCZOS. |
| `make_fig7_compact.py` | Redraws panel A of Figure 6 (the two-column reverse-direction forest) with matplotlib, two columns of 11 and 13 rows, shared baseline, axis colours Gut `#1b7f79`, Skin `#3b6fb6`, Brain `#7d3cbf`, Metabolic-liver `#c46a1a`. Data: `Supplementary_Tables_S1-S13_v17.xlsx`, sheet `S12 reverse MR`, `header=2`, columns exposure/pheno/beta/lci/uci/p. |
| `make_6b.py` | Redraws panel B of Figure 6 (taxon-deletion distribution of D). The original panel carried duplicated, struck-through text and could not be cropped cleanly. |
| `mk_cb.py` | Builds the shared colour bar used by the 18 × 18 and 12 × 12 matrices (Figure 4A,B), so both panels use one scale. |
| `merge6.py` | Replaces the nine figure slots in the DOCX with the six composites, rewrites the six figure legends (English and Chinese sets, panel letters according to the new structure), renumbers every `Figure N` / `图 N` reference and panel letter in the body with a single regex pass guarded by placeholders, and updates the `Figures: 9` / `图：9 幅` front-matter counts. |
| `make_supp_figs_v19.py` | Builds Supplementary Figures S1 (colocalisation Bayes factors) and S2 (prior sensitivity) at the journal column width. |

Output: `Figure1.png` (7.05 × 7.27 in), `Figure2.png` (6.18 in),
`Figure3.png` (5.01 in), `Figure4.png` (6.57 in), `Figure5.png` (4.32 in),
`Figure6.png` (3.75 in), all 2115 px wide at 300 dpi, stored in
`03_figures/Figures6/`.

Panel inventory of the six composites:

* Figure 1 — design, instrument strength, calibration: flow diagram; threshold
  counts; Q–Q plot; minimum detectable OR forest.
* Figure 2 — primary screen and the 24 nominal pairs: volcano plot; forest of
  the 24 pairs; F-statistic distribution; TOST proportions; MHC Δlog OR.
* Figure 3 — axis structure: within/between means; permutation null; correlation
  by nesting level; D across endpoint sets; endpoint-specific differences.
* Figure 4 — dependence structure and colocalisation: 18 × 18 matrix; 12 × 12
  spectrum matrix; PP.H4 at p12 = 1 × 10⁻⁵; prior grid; Cochran Q P density.
* Figure 5 — heterogeneity and MHC sensitivity: outlier counts; four pairs that
  move after MHC exclusion; Q/df distribution; fixed versus Q-inflated counts;
  log OR before and after MHC exclusion.
* Figure 6 — reverse MR and matrix influence: reverse-direction forest (two
  columns); D after deleting each taxon; D against case count; D after deleting
  each endpoint.

Requires: Python 3.11+, `Pillow`, `numpy`, `pandas`, `matplotlib`, `python-docx`,
`openpyxl`.
