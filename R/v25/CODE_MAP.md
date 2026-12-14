# R/v25 — eight-plate figure layer for the v25 Original Research version

`make_figs_v25.py` draws the eight main figures embedded in
`v25_OriginalResearch/cross_axis_MR_OriginalResearch_英文稿_v25.docx` and its
Chinese counterpart (22 and 21 pages, 4,805 English words / 10,098 Chinese
characters of body text, 3 tables, 48 references, 8 figures).

The layout follows the geometry the authors preferred in the v17 submission:
two-column or 2×2 plates, every panel drawn at its final physical size
(180 mm canvas, 300 dpi), so panel letters, tick labels and symbols keep one
size across the eight plates. Legends and axis keys sit outside the data area;
no two panels share a colour meaning.

## What changed from v24

1. **Figure 1B rebuilt from the primary p-values.** The archived
   `02_results/qq_data.csv` mixed two scales in its `obs` column (p values in
   the lower half of the file, −log10 p in the upper half), so plotting
   `-log10(obs)` produced a curve that sat above the diagonal while λGC was
   0.737. The panel now recomputes `-log10(p)` from `MR_primary.csv` and draws a
   pointwise 95% envelope from the beta distribution; the curve lies below the
   diagonal, and the Bonferroni bound (1.3×10⁻⁵) is drawn above every point.
2. **One axis-label size.** `mpl.rcParams["axes.labelsize"] = 6.8` after the
   style import; several `set_xlabel` calls carry no explicit size, and in v24
   they rendered at 8 pt against 6 pt ticks.
3. **Figure 7** carries the 12 combinations that exceed PP.H4 = 0.5 at the
   default prior, re-evaluated at p12 = 1×10⁻⁵; the colour-bar label is now
   horizontal under the bar, and the x-axis label matches the tick size.
4. **Figure 3 and Figure 5** split the structure panels: the 18 × 18 matrix and
   the within–between contrast sit on Figure 3, the 4 × 4 axis means, the
   permutation null, the R² decomposition and the stratum gradient on Figure 5.
5. Checklist and supplementary tables renumbered to the eight-figure layout
   (Supplementary Tables S1–S13 carry no figures of their own).

## Inputs (read-only, not shipped)

Paths resolve against `CROSS_AXIS_ROOT`, or two levels above this file:

| file | role |
|---|---|
| `02_results/MR_primary.csv` | 3,798 IVW pairs: b, se, pval, OR, CI, Cochran Q, nsnp |
| `02_results/Table28_power.csv` | per-pair mdes80 at 80% power |
| `02_results/v12/Table29b_tost_summary.csv` | TOST shares at margins 1.10/1.15/1.20 |
| `02_results/v12/Table29c_tost_by_endpoint.csv` | endpoint-level TOST shares |
| `02_results/matrix_Z.csv` | 211 × 18 MR Z matrix |
| `02_results/Table4_coloc.csv` | 588 gene–endpoint coloc records |
| `02_results/v12/Table7b_coloc_BF.csv` | prior grid for five leading combinations |
| `02_results/v12/Table7d_coloc_scenarios_p12e5.csv` | lead-SNP and ±250 kb scenarios |
| `02_results/reverse_MR_results_v15.csv` | 23 reverse-direction fits |
| `02_results/Table11_axis_consistency.csv` | per-endpoint within and between means |
| `200_revision_round9/leave_one_out_D.csv` | full + 211 taxa + 18 endpoint fits |
| `200_revision_round9/axis_null_seed20261209.csv` | 10,000 axis-label permutations (seed 20261209) |
| `200_revision_round10/D_sets_v22_R.csv` | eleven model variants of the D statistic |

`fig_style_v9.py` supplies the shared palette (`AXC`, `AX_MARKER`, `TEAL`,
`CM_HM`), axis styling and the `panel()`/`badge()` helpers. It must sit next to
`make_figs_v25.py`; `save()` writes PNG and PDF into `03_figures/v25/`.

`build/` holds the two docx builders and the tagged body text used for the
English and Chinese manuscripts. They read the figures from `03_figures/v25/`
and reuse the three tables and the 48 references already present in the v24
docx, which is why that file is listed as a template rather than shipped here.

## Panels

| figure | panels |
|---|---|
| 1 | A threshold counts vs permutation expectation; B Q–Q with λGC and Bonferroni bound; C mdes80 for the 24 nominal pairs; D F per variant–taxon record |
| 2 | A volcano; B 24-pair OR forest by axis; C TOST equivalence at three margins; D log-OR shift after MHC exclusion |
| 3 | A 18 × 18 Spearman matrix with axis bars; B within- minus between-axis correlation by endpoint |
| 4 | A Q/df distribution; B fixed vs Q-inflated nominal counts; C Q P-value density; D outlier-screen cascade |
| 5 | A 4 × 4 axis means; B axis-label permutation null; C R² decomposition; D stratum gradient (n = 7/27/119) |
| 6 | A D across eleven endpoint sets with the outcome-only baseline; B per-endpoint within–between contrast |
| 7 | A PP.H4 for the 12 prior-dependent combinations; B prior × scenario heat map |
| 8 | A reverse-direction forest; B taxon leave-one-out; C endpoint leave-one-out |

## Run

```
python make_figs_v25.py            # all eight plates
python -c "import make_figs_v25 as m; m.fig7()"   # one plate
```