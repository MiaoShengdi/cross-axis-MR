# Corrections

## BF43 in the colocalisation analysis (v33.6)

The current analysis computes the Bayes factor for H4 versus H3 as

```
BF43 = (PP.H4 / PP.H3) × (p1 p2 / p12)
```

In `coloc::coloc.abf`, the H3 prior is `p1 * p2` and the H4 prior is `p12`.
Dividing the posterior H4:H3 odds by the prior H4:H3 odds (`p12 / (p1 p2)`)
removes the prior and leaves a Bayes factor that can be compared across priors.

Earlier v17 documents and the first v22 supplement builder used

```
BF43 = (PP.H4 / PP.H3) / [p12 / (p1 p2 (nsnps - 1))]
```

which multiplies the correct BF43 by `nsnps - 1`. That factor is not the coloc
H3 prior. For FAM163B (ENSG00000196990, ABO locus) it turned the correct
**0.004227** into **15.2** and reversed the conclusion: the data favour two
distinct signals (H3) by about **237:1**, not a shared variant.

Current values at p12 = 1e-4:

| Quantity | Value |
|---|---|
| FAM163B BF43 | 0.004227 |
| FAM163B H3:H4 support | ~237:1 |
| Largest BF43 among 588 combinations | 0.03354 |
| Combinations with BF43 > 1 | 0 |
| Combinations with BF43 > 3 | 0 |

The v17 response letters, `R/v17/build_response.py` and the v17 manuscript
builders are archived pre-correction documents. They are kept for provenance
but their BF43 sentences are superseded by this note and by the v33 manuscript.

Authoritative code:

- `R/v12/410_coloc_bf_v12.R` — recomputes posteriors and BF43 from the
  GTEx/FinnGen regional files.
- `R/12b_BF43.R` — converts archived posteriors to BF43.
- `R/v22/rebuild_supp_v22.py` — writes the S11/S11b supplement tables.

## S11 column layout (v33.6)

The legacy `BF43_corrected` column was a duplicate of `BF43`. It has been
removed; `gene_name` is now column 26. The `prior_odds_H4_H3` column is
`p12 / (p1 p2)` and equals 10,000 for every row at p12 = 1e-4.

## Endpoint labels (v33.6)

The four removed pairs are IBD–UC, IBD–CD, UC–CD and psoriasis–psoriasis
vulgaris. UC and CD are siblings within IBD, not nested with each other. The
manuscript now calls these four **within-family pairs** and reserves "nested"
for the two pairs that are genuinely nested (IBD–UC/IBD–CD and
psoriasis–psoriasis vulgaris). The D values are unchanged.

## Presentation and supplement fixes (v33.7)

No result changed in this version.

- Figure 2C now labels the TOST margins as multiplicative OR boundaries
  (1.10, 1.15, 1.20); the bounds are 1/margin to margin, not 0.90–1.10 or
  0.80–1.20.
- Figure 3B is sorted by the within-minus-between difference, matching its
  caption and the ranking given in Section 3.3.
- S0 now states the Bonferroni threshold for the 3,798 pair tests
  (P < 0.05/3,798 = 1.32e-5) instead of an unused 54-test threshold.
- S2 now carries `p_fdr_global` and `p_fdr_within`, so the FDR statement in
  Section 3.1 can be checked directly.
- S1 labels the power columns as post hoc power at the observed OR.
- S6 no longer refers to a response letter.
- S7 points to `R/v12/415_robust_estimators_v12.R`, which regenerates the
  estimator table from the archived inputs.
- S11 explains that column N is BF43 and column Z is the gene symbol.
- STROBE-MR and Data Availability point to tag v33.7.