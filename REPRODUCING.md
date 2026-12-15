# Reproducing the v33 numbers

Run every command from the repository root (`gh_clone/`). R 4.4.2 and the
packages in `R/99_session_info.R` are required.

## Instrument set

```
Rscript R/01_prepare_exposure.R
```

Reads `data/raw/MBG.allHits.p1e4.txt` and writes
`02_results/exposure_clean.csv`. Expected: **14,575** records before pruning,
**2,804** variant–taxon records, **2,204** distinct positions (2,194 unique
rsIDs plus 10 position-only records), **211** taxa. The script reproduces the
archived `00_exposure/exposure_clean.csv` row for row.

## Primary matrix

```
Rscript R/03_run_mr.R
```

Writes `02_results/MR_long.csv`, `MR_primary.csv` and
`MR_primary_rucker.csv`. Expected: **3,798** pairs; **172 / 24 / 3** at
P < 0.05 / 0.01 / 0.001; **0** at FDR < 0.05; Q > df in **2,208** pairs.
Against the archived `MR_primary.csv`, the maximum absolute differences are
below 1e-12 for beta, SE and P.

## Instrument-threshold ladder

```
Rscript R/13_threshold_ladder.R
```

Writes `02_results/Table_S13_threshold_ladder.csv`. Expected: at
P < 1e-5, **211** taxa, **2,804** records, **3,798** pairs, **172 / 24** at
P < 0.05 / 0.01; at P < 1e-6, **175** taxa, **336** records, **3,150** possible
pairs, **2,862** estimable, **1,530** IVW, **179 / 46**; at P < 5e-8, **27**
taxa, **30** records, **486** possible pairs, **378** estimable, **54** IVW,
**52 / 26**. The ladder re-selects and re-prunes instruments at each threshold,
so these are not nested subsets of the primary 24 pairs.

## Axis statistic and its nulls

```
Rscript R/04_screen_axis.R      # D = 0.0935, P = 0.0012
Rscript R/04f_spectrum_combinations.R   # 48 combinations
Rscript R/04g_spectrum13_combinations.R # 24 combinations
Rscript R/04h_D_bootstrap.R     # CI 0.0577-0.1307
Rscript R/04i_D_sets.R          # 11 endpoint sets, incl. 0.0415 and 0.0509
```

Expected: 12-spectrum range **−0.0148 to +0.0113**, median **−0.0014**,
28/48 negative; 13-spectrum range **0.0071 to 0.0328**, median **0.0208**,
24/24 positive; within-family pair removal **0.0415** (P = 0.023); 16-endpoint set
**0.0509** (P = 0.017).

## Instrument clustering and adjusted Rand index

```
Rscript R/04j_instrument_clusters.R
```

Expected: **184** clusters across all 211 taxa at h = 0.2; the 24 nominal rows
cover **22** taxa in **17** clusters; average-linkage clustering of the 18 × 18
Spearman matrix at k = 4 gives ARI **−0.0574**.

## Reverse-direction MR

```
Rscript R/10_reverse_mr.R
```

Expected: **24** rows, **19** distinct estimates, **6** rows estimated by the
Wald ratio (4 distinct). With the full-precision FinnGen files this reproduces
Table S12. If only the cached six-digit p-values are available, re-pruning can
retain one extra variant and shift a point estimate in the third decimal; the
direction and the Wald/IVW split do not change.

## Outcome-only baseline

```
Rscript R/06e_outcome_only_baseline.R
```

Expected: 2,126 shared variants; 2,122 after MHC exclusion; 1,858 after
100 kb thinning; 1,500 sampled; **D = 0.1044** (95% CI 0.0922–0.1169;
P = 0.0001 with 10,000 permutations).

## Power and minimum detectable effect

```
Rscript R/06_robustness_power.R
```

Expected: median **mdes80 = 1.162** (range 1.032–2.140); **172** pairs
(4.53%) powered at 80% for their observed effect; median two-sided power at
OR 1.10 = **0.428**. The power calculation uses
`se_theo = sqrt((1 - r2) / (n_eff * r2))`, with `n_eff` from `00_config.R`
and `r2` from the exposure GWAS (`b^2 / (b^2 + se^2 * N)` per SNP, summed
per taxon). It is an approximation: it ignores winner's curse, residual LD
and the uncertainty of the exposure effect.

## Colocalisation

`R/12_coloc_eqtlcat.R` is the archived script that generated Table S11. It
needs GTEx v8 eQTL files in `EQTL_DIR` and FinnGen region files in
`04_regions/`, which are not redistributed. The script uses a ±500 kb window
around the exposure lead variant and models eQTL effects on the normalised
expression scale (`sdY = 1`); for FAM163B this returns 3,592 shared variants
and PP.H4 = 0.937916, matching Table S11. `R/05_coloc.R` is a reduced
reimplementation for the nominal pairs; it writes
`Table4_coloc_repro.csv` and `Table7_coloc_sensitivity_repro.csv` and does not
overwrite the archived tables or reproduce Table S11 line by line. Its window
is centred on the median eQTL position, whereas the archived Table 7 uses the
exposure lead variant; see `data/README.md`.

`R/06d_coloc_bf.R` reads the unrounded `02_results/v12/Table7b_coloc_BF.csv`.
The three-decimal `Table7_coloc_sensitivity.csv` gives 0.001221 instead of
0.001176 at p12 = 1e-3 and must not be used for BF43.

`R/12b_BF43.R` converts the archived posteriors to a prior-free BF43:
`BF43 = (PP.H4/PP.H3) * (p1*p2/p12)`. In `coloc::coloc.abf` the H3 prior is
`p1*p2` and the H4 prior is `p12`; dividing the posterior H4:H3 odds by
`p12/(p1*p2)` leaves a Bayes factor that does not depend on the prior. For
FAM163B (ENSG00000196990, ABO locus) this gives **0.0042**, which favours two
distinct signals (H3) over a shared variant by about **237:1**. Across all 588
gene-endpoint combinations the maximum BF43 is **0.034** and none exceeds 1;
the 12 posteriors above 0.5 at p12 = 1e-4 are therefore prior-driven, not
colocalisation evidence. The script expects
`02_results/coloc_results_archived.csv` from `12_coloc_eqtlcat.R`.

## Figures

```
python R/v25/make_figs_v25.py
```

The script finds the repository root by walking up to the directory that
contains `02_results/`; `CROSS_AXIS_ROOT` can be set explicitly if the
repository is mounted elsewhere. It writes the eight plates to
`03_figures/v25/` (git-ignored). Python 3.13 with `numpy`, `pandas`,
`scipy` and `matplotlib` is required; `R/v25/fig_style_v9.py` supplies the
palette and panel styling.

The inputs needed for the figures are archived under `02_results/`, including
`Table1_candidate_pairs_v12.csv`, `Table4_coloc.csv`,
`Table7_coloc_sensitivity.csv`, `reverse_MR_results_v15.csv`,
`Table28_power.csv`, `Table30_12spectrum_combinations.csv` and
`Table31_13spectrum_combinations.csv`; the small archived inputs for the
presso/radial screen, axis null, D sets and leave-one-out analyses are under
`200_revision_round4/`, `200_revision_round9/` and `200_revision_round10/`.
Expected output: `Figure1.png` to `Figure8.png`, with the v33 geometry
(180 mm width; eight plates, no flow diagram).
