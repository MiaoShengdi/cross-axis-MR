
"""v35 block bootstrap for the number of nominal pairs across 211 MiBioGen taxa.
Draws 10,000 taxon-level block resamples (seed 20261225) and reports 95% percentile CIs.
Input: 02_results/MR_primary.csv
Output: 02_results/Table32_binomial_dependence_v35.csv
"""
import pandas as pd, numpy as np
from pathlib import Path
root = Path(__file__).resolve().parents[2]
m = pd.read_csv(root / "02_results" / "MR_primary.csv")
p = m["pval"].to_numpy()
taxa = m["id.exposure"].to_numpy()
uniq = np.unique(taxa)
idx = [np.where(taxa == t)[0] for t in uniq]
rng = np.random.default_rng(20261225)
B = 10000
counts = np.zeros((B, 3), dtype=int)
for b in range(B):
    pick = rng.integers(0, len(uniq), len(uniq))
    pp = np.concatenate([p[idx[k]] for k in pick])
    counts[b] = [(pp < .05).sum(), (pp < .01).sum(), (pp < .001).sum()]
obs = [(p < .05).sum(), (p < .01).sum(), (p < .001).sum()]
rows = []
for j, th in enumerate(["p<0.05", "p<0.01", "p<0.001"]):
    lo, hi = np.percentile(counts[:, j], [2.5, 97.5])
    rows.append(dict(threshold=th, observed=int(obs[j]), boot_mean=round(float(counts[:, j].mean()), 4),
                     boot_sd=round(float(counts[:, j].std(ddof=1)), 4), boot_lo=float(lo), boot_hi=float(hi)))
out = root / "02_results" / "Table32_binomial_dependence_v35.csv"
pd.DataFrame(rows).to_csv(out, index=False)
print(pd.DataFrame(rows).to_string(index=False))
