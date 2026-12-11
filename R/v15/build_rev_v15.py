# -*- coding: utf-8 -*-
"""Merge the reverse-MR table with single-instrument Wald ratios (v15).

Reads the pipeline output in 02_results/ and the Wald table produced by
calc_single_wald.py, fills the six single-variant pairs, and writes
02_results/v15/reverse_MR_results_v15.csv.
"""
import os
import numpy as np
import pandas as pd

base = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
main = pd.read_csv(os.path.join(base, "02_results", "MR_primary.csv"))
nom = main[main.pval < 0.01][["id.exposure", "exposure", "pheno"]].copy()
rev = pd.read_csv(os.path.join(base, "02_results", "reverse_MR_results.csv"))
m = nom.merge(rev, on=["exposure", "pheno"], how="left")
wald = pd.read_csv(os.path.join(base, "02_results", "v15", "reverse_wald_single.csv"))

w = wald.set_index(["exposure", "pheno"])
for i, r in m[m.beta.isna()].iterrows():
    key = (r.exposure, r.pheno)
    if key in w.index:
        for c in m.columns:
            if c in w.columns:
                m.at[i, c] = w.loc[key, c]

out = m[m.beta.notna()].copy()
outdir = os.path.join(base, "02_results", "v15")
os.makedirs(outdir, exist_ok=True)
out.to_csv(os.path.join(outdir, "reverse_MR_results_v15.csv"), index=False)
print(out.shape, out.method.value_counts(dropna=False).to_dict())
print(out[["exposure", "pheno", "method", "beta", "p"]].tail(8).to_string(index=False))
