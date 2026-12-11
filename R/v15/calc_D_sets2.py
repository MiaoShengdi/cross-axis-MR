# -*- coding: utf-8 -*-
"""Bootstrap and permutation tests for the v15 endpoint sets."""
import os
import numpy as np
import pandas as pd

rng = np.random.default_rng(20261211)
z = pd.read_csv("02_results/matrix_Z.csv").set_index("id.exposure")
PH = ["K11_IBS", "K11_IBD_STRICT", "K11_UC_STRICT2", "K11_CD_STRICT2", "K11_COELIAC",
      "L12_ATOPIC", "L12_PSORIASIS", "L12_PSORI_VULG", "L12_URTICARIA", "L12_ACNE",
      "L12_ROSACEANAS", "F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE", "G6_MIGRAINE",
      "NAFLD", "CIRRHOSIS_BROAD", "T2D", "E4_OBESITY"]
AX = {p: ("Gut" if i < 5 else "Skin" if i < 11 else "Brain" if i < 14 else "Metabolic")
      for i, p in enumerate(PH)}
RANKS = z[PH].rank(axis=0).values


def corr(rows, idx):
    return np.corrcoef(RANKS[np.ix_(rows, idx)].T)


def dstat(r, cols, drop=None):
    ax = np.array([AX[c] for c in cols])
    iu = np.triu_indices(len(cols), 1)
    vals = r[iu]
    sm = (ax[:, None] == ax[None, :])[iu]
    if drop:
        keep = np.array([not ((cols[i], cols[j]) in drop or (cols[j], cols[i]) in drop)
                         for i, j in zip(*iu)])
        vals, sm = vals[keep], sm[keep]
    return vals[sm].mean() - vals[~sm].mean()


def run(label, cols, drop=None, B=20000, P=20000):
    idx = [PH.index(c) for c in cols]
    n = len(z)
    r = corr(np.arange(n), idx)
    obs = dstat(r, cols, drop)
    boots = np.array([dstat(corr(rng.integers(0, n, n), idx), cols, drop) for _ in range(B)])
    lo, hi = np.percentile(boots, [2.5, 97.5])
    ax = np.array([AX[c] for c in cols])
    iu = np.triu_indices(len(cols), 1)
    vals = r[iu]
    keep = np.ones(len(iu[0]), dtype=bool)
    if drop:
        keep = np.array([not ((cols[i], cols[j]) in drop or (cols[j], cols[i]) in drop)
                         for i, j in zip(*iu)])
    cnt = 0
    for _ in range(P):
        av = rng.permutation(ax)
        sm = (av[:, None] == av[None, :])[iu]
        if vals[keep & sm].mean() - vals[keep & ~sm].mean() >= obs:
            cnt += 1
    p = (cnt + 1) / (P + 1)
    print(label, len(cols), int(keep.sum()), round(obs, 4), round(lo, 4), round(hi, 4), round(p, 4))
    return dict(set=label, n_outcomes=len(cols), n_pairs=int(keep.sum()),
                D=round(obs, 4), boot_lo=round(lo, 4), boot_hi=round(hi, 4), P=round(p, 4))


rows = []
rows.append(run("remove4", PH,
                {("K11_IBD_STRICT", "K11_UC_STRICT2"), ("K11_IBD_STRICT", "K11_CD_STRICT2"),
                 ("K11_UC_STRICT2", "K11_CD_STRICT2"), ("L12_PSORIASIS", "L12_PSORI_VULG")}))
rows.append(run("16 drop IBD+PSV", [p for p in PH if p not in ("K11_IBD_STRICT", "L12_PSORI_VULG")]))
fixed = [p for p in PH if p not in ("K11_IBD_STRICT", "K11_UC_STRICT2", "K11_CD_STRICT2",
                                    "L12_PSORIASIS", "L12_PSORI_VULG", "F5_DEPRESSIO",
                                    "KRA_PSY_ANXIETY_EXMORE", "NAFLD", "CIRRHOSIS_BROAD", "T2D", "E4_OBESITY")]
set12 = fixed + ["K11_IBD_STRICT", "L12_PSORIASIS", "F5_DEPRESSIO", "CIRRHOSIS_BROAD", "T2D"]
rows.append(run("12 spectrum", set12))

os.makedirs(os.path.join("02_results", "v15"), exist_ok=True)
pd.DataFrame(rows).to_csv(os.path.join("02_results", "v15", "D_sets_bootstrap.csv"),
                          index=False, encoding="utf-8-sig")
