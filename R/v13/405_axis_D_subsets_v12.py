## ============================================================
## 405_axis_D_subsets_v12.py
## 三.7：不同表型集下 D 的取值、自助法 95% CI 与轴标签置换 P
## 输出 02_results/v12/Table_S4I_D_by_phenotype_set.csv
## ============================================================
import os
import numpy as np
import pandas as pd

ROOT = r"E:\学弟的专刊投稿\cross_axis_MR"
OUT = os.path.join(ROOT, "02_results", "v12")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261209)

AX = {
    "K11_IBS": "Gut", "K11_IBD_STRICT": "Gut", "K11_UC_STRICT2": "Gut",
    "K11_CD_STRICT2": "Gut", "K11_COELIAC": "Gut",
    "L12_ATOPIC": "Skin", "L12_PSORIASIS": "Skin", "L12_PSORI_VULG": "Skin",
    "L12_URTICARIA": "Skin", "L12_ACNE": "Skin", "L12_ROSACEANAS": "Skin",
    "F5_DEPRESSIO": "Brain", "KRA_PSY_ANXIETY_EXMORE": "Brain", "G6_MIGRAINE": "Brain",
    "NAFLD": "Metabolic", "CIRRHOSIS_BROAD": "Metabolic", "T2D": "Metabolic",
    "E4_OBESITY": "Metabolic",
}
ORDER = list(AX)

z = pd.read_csv(os.path.join(ROOT, "02_results", "matrix_Z.csv"))
z = z.set_index("id.exposure")[ORDER]
Z = z.values  # taxa x outcomes
Zr = pd.DataFrame(Z).rank(axis=0).values  # ranks → Pearson on ranks = Spearman


def d_stat(r, same):
    return r[same].mean() - r[~same].mean()


def analyse(cols, label, n_boot=5000, n_perm=10000):
    idx = [ORDER.index(c) for c in cols]
    Zs = Zr[:, idx]
    r = np.corrcoef(Zs.T)[np.triu_indices(len(cols), 1)]

    ax = np.array([AX[c] for c in cols])
    same = (ax[:, None] == ax[None, :])[np.triu_indices(len(cols), 1)]
    d = d_stat(r, same)

    # bootstrap over taxa: resample rows, recompute all pairwise r
    boots = np.empty(n_boot)
    n_taxa = Zs.shape[0]
    for b in range(n_boot):
        rows = rng.integers(0, n_taxa, n_taxa)
        rb = np.corrcoef(Zs[rows].T)[np.triu_indices(len(cols), 1)]
        boots[b] = d_stat(rb, same)
    lo, hi = np.percentile(boots, [2.5, 97.5])

    # permutation of axis labels on endpoints
    perm = np.empty(n_perm)
    for b in range(n_perm):
        av = rng.permutation(ax)
        perm[b] = d_stat(r, (av[:, None] == av[None, :])[np.triu_indices(len(cols), 1)])
    p = (1 + (perm >= d).sum()) / (n_perm + 1)

    return dict(phenotype_set=label, n_outcomes=len(cols), n_pairs=len(r),
                D=round(float(d), 4), boot_lo=round(float(lo), 4),
                boot_hi=round(float(hi), 4), P_axis_label=round(float(p), 4),
                mean_r_within=round(float(r[same].mean()), 4),
                mean_r_between=round(float(r[~same].mean()), 4),
                share_pairs_pos=round(float((r > 0).mean()), 3))


sets = [
    (ORDER, "all 18 endpoints"),
    ([c for c in ORDER if c not in ("F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE")],
     "exclude depression + anxiety (16)"),
    ([c for c in ORDER if c not in ("NAFLD", "CIRRHOSIS_BROAD")],
     "exclude NAFLD + cirrhosis (16)"),
    ([c for c in ORDER if c not in ("F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE",
                                    "NAFLD", "CIRRHOSIS_BROAD")],
     "exclude both families (15)"),
    ([c for c in ORDER if AX[c] != "Brain"], "exclude Brain axis (15)"),
    ([c for c in ORDER if AX[c] != "Gut"], "exclude Gut axis (13)"),
    ([c for c in ORDER if AX[c] != "Skin"], "exclude Skin axis (12)"),
    ([c for c in ORDER if AX[c] != "Metabolic"], "exclude Metabolic axis (14)"),
]
rows = [analyse(c, l) for c, l in sets]
tab = pd.DataFrame(rows)
tab.to_csv(os.path.join(OUT, "Table_S4I_D_by_phenotype_set.csv"),
           index=False, encoding="utf-8-sig")
print(tab.to_string(index=False))
