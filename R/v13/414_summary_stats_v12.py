## ============================================================
## 414_summary_stats_v12.py
## 重算稿件需要的描述统计（v12 主表口径）
## 输出 02_results/v12/414_summary_stats.txt
## ============================================================
import os
import math
import numpy as np
import pandas as pd

ROOT = r"E:\学弟的专刊投稿\cross_axis_MR"
OUT = os.path.join(ROOT, "02_results", "v12")
p = pd.read_csv(os.path.join(ROOT, "02_results", "MR_primary.csv"))

p["se_fixed"] = pd.to_numeric(p.get("se_fixed"), errors="coerce")
p["Q"] = pd.to_numeric(p["Q"], errors="coerce")
p["Q_df"] = pd.to_numeric(p["Q_df"], errors="coerce")
p["pval"] = pd.to_numeric(p["pval"], errors="coerce")

n = len(p)
infl = (p.se / p.se_fixed).replace([np.inf, -np.inf], np.nan).dropna()
i2 = ((p.Q - p.Q_df) / p.Q).where(p.Q > 0)
i2 = i2.clip(lower=0)

lam = float(np.median([0.0]))  # placeholder
chi2 = np.array([float(x) for x in p.pval])
# λGC = median(chi2_1) / 0.4549
from math import erf, sqrt


def chi2_isf(pv):
    # inverse survival of chi-square df=1 = (z)^2 where z = Phi^-1(1-p/2)
    # use bisection on normal quantile via erf
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = (lo + hi) / 2
        cdf = 0.5 * (1 + erf(mid / sqrt(2)))
        sf = 2 * (1 - cdf)
        if sf > pv:
            lo = mid
        else:
            hi = mid
    return ((lo + hi) / 2) ** 2


chi2v = np.array([chi2_isf(v) for v in chi2 if v > 0])
lam = float(np.median(chi2v) / 0.4549364231195736)

q20 = int((p.p_fdr_within < 0.20).sum())
q05 = int((p.p_fdr_within < 0.05).sum())
g05 = int((p.p_fdr_global < 0.05).sum()) if "p_fdr_global" in p else 0

# 有效独立终点数（Li & Ji 2005，基于 18×18 相关矩阵的特征值）
Z = p.pivot_table(index="id.exposure", columns="pheno", values="b").notna().astype(int)
# 用 Z 值矩阵（b/se）计算
Zv = p.assign(z=p.b / p.se).pivot_table(index="id.exposure", columns="pheno", values="z")
C = np.corrcoef(Zv.values.T)
ev = np.sort(np.linalg.eigvalsh(C))[::-1]
ev = ev[ev > 0]
eff = float(np.sum(1 - (1 - ev) ** 1) if False else 1 + (len(ev) - 1) * (1 - ev[-1] / len(ev)))
# Li-Ji: Meff = sum_i [I(λ_i>=1) + (λ_i - floor(λ_i))]
meff = float(np.sum((ev >= 1).astype(int) + (ev - np.floor(ev)) * (ev < 1)))

# π0（Storey）
t = 0.5
pi0 = float((p.pval > t).sum() / (n * (1 - t)))

lines = [
    "=== v12 描述统计 ===",
    f"配对数: {n}",
    f"λGC: {lam:.4f}",
    f"名义 P<0.05: {int((p.pval<0.05).sum())}；P<0.01: {int((p.pval<0.01).sum())}；P<0.001: {int((p.pval<0.001).sum())}",
    f"终点内 FDR<0.05: {q05}；<0.20: {q20}；全局 FDR<0.05: {g05}",
    f"最小 P: {p.pval.min():.3e}（{p.loc[p.pval.idxmin(),'exposure']} – {p.loc[p.pval.idxmin(),'pheno']}）",
    f"Cochran Q>df 的配对: {int((p.Q>p.Q_df).sum())}；Q<df: {int((p.Q<=p.Q_df).sum())}",
    f"SE 膨胀倍数: 中位 {infl.median():.4f}；99 分位 {infl.quantile(0.99):.3f}；最大 {infl.max():.2f}",
    f"I²: 中位 {i2.median():.3f}；>0.5 的配对 {int((i2>0.5).sum())}",
    f"OR: 中位 {p.OR.median():.3f}，IQR {p.OR.quantile(0.25):.3f}–{p.OR.quantile(0.75):.3f}；"
    f"log OR 中位 {p.b.median():.4f}",
    f"Li–Ji 有效终点数: {meff:.2f} / 18",
    f"π0（Storey, λ=0.5）: {pi0:.3f}",
]
open(os.path.join(OUT, "414_summary_stats.txt"), "w", encoding="utf-8").write("\n".join(lines))
print("\n".join(lines))
