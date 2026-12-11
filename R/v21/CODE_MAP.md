# v21 code map — numerical and language-consistency audit

These scripts document the numerical corrections made during the v21 full-text
review. They add to the earlier pipeline; they do not replace the primary MR
scan or redistribute raw data. Input paths in the working scripts are absolute,
as in the earlier versioned figure scripts. Change `ROOT`/`root` and the figure
folders before rerunning on another machine.

| Script | Purpose | Required input | Output |
|---|---|---|---|
| `axis_null_v21.R` | Reproduces the one-sided axis-label permutation test with 10,000 draws and seed `20261209`. | `02_results/matrix_Z.csv` | `axis_null_seed20261209.csv`, `axis_permutation_v21.csv` |
| `liji_v21.py` | Applies the complete Li–Ji formula, `I(lambda >= 1) + lambda - floor(lambda)`, to eigenvalues of the 18-endpoint Spearman correlation matrix. | `02_results/matrix_Z.csv` | `liji_v21_components.csv`, `liji_v21_summary.csv` |
| `recompute_axis_v21.py` | Recomputes D and the axis/spectrum regressions for the full, 16-endpoint and 12-spectrum analyses. | `02_results/matrix_Z.csv` | Printed coefficients, standard errors, P values and R² |
| `make_fig3_v21.py` | Rebuilds the axis-structure source figure. Panel B reads the saved permutation null instead of generating a second random null or hard-coding its P value. Panel D uses the same verified P value. | `matrix_Z.csv`, `axis_null_seed20261209.csv` | `Figure3_axis_source_v21.png` |
| `compose6_v21.py` | Rebuilds the six composite figures with the corrected Figure 3 source and the unchanged v18 panel inventory. | Panel-level PNGs described in `R/v19/CODE_MAP.md` | `Figures6/Figure1.png` through `Figure6.png` |

## Checks represented in the v21 manuscript

* Primary instrument rule: `P < 1e-5`, 10 Mb physical pruning and `F >= 10`.
* Axis-label permutation: D = 0.09349421; 11 of 10,000 permuted values are at
  least as large as D; one-sided P = `(11 + 1) / (10000 + 1)` = 0.00119988.
* Li–Ji effective endpoint count: 16.0 of 18. This statistic describes endpoint
  dependence; it is not a conversion of genomic inflation and is not used to
  claim a familywise probability for the full 3,798-pair matrix.
* Primary 12-spectrum regression over all 153 endpoint pairs: same-axis
  coefficient 0.01000413 (P = 0.661528), same-spectrum coefficient 0.40557923
  (P = 1.26199051e-15), R² = 0.40081937.
* The 12- and 13-spectrum labels are indicator codings within the full matrix,
  not reduced datasets containing 12 or 13 endpoints.

Run order:

```text
Rscript R/v21/axis_null_v21.R
python R/v21/liji_v21.py
python R/v21/recompute_axis_v21.py
python R/v21/make_fig3_v21.py
python R/v21/compose6_v21.py
```

The figure steps require the earlier panel sources and the same Python packages
listed in `R/v19/CODE_MAP.md`.
