# -*- coding: utf-8 -*-
"""Figure 1 v12
A  observed vs expected counts at three thresholds
B  QQ of the 3,798 pairs
C  minimum detectable OR by endpoint
D  F-statistic distribution of the instrument records
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize
import fig_style_v9 as fs
from fig_style_v9 import (INK, SLATE, MUTED, CORAL, CRIMSON, NAVY, AXC, AX_MARKER, AX_GLYPH, PH_LAB,
                          bar2p5d, badge, panel, style_axes, lighten, cmap_from, save, BASE)

OUTDIR = os.path.join(BASE, "03_figures", "v12")
os.makedirs(OUTDIR, exist_ok=True)
fs.OUT = OUTDIR

pr = pd.read_csv(os.path.join(BASE, "02_results", "MR_primary.csv"))
qq = pd.read_csv(os.path.join(BASE, "02_results", "qq_data.csv"))
pw = pd.read_csv(os.path.join(BASE, "02_results", "Table28_power.csv"))
ex = pd.read_csv(os.path.join(BASE, "00_exposure", "exposure_clean.csv"))

W, H = 180 / 25.4, 206 / 25.4
fig = plt.figure(figsize=(W, H))

# ---------------- A ----------------
axA = fig.add_axes([0.085, 0.615, 0.385, 0.335])
groups = ["P < 0.05", "P < 0.01", "P < 0.001"]
obs = [172, 24, 3]; exp = [190, 38, 3.8]
x = np.arange(3)
for i in range(3):
    bar2p5d(axA, x[i] - 0.19, obs[i], 0.30, ["#0B4F6C", "#0E7490", "#00A6A6"][i], z=5)
    bar2p5d(axA, x[i] + 0.19, exp[i], 0.30, "#E8F5F2", z=4, shadow=False, cap=True,
            hatch="///", ec="#64748B", lw=0.5)
axA.set_yscale("log")
axA.set_ylim(1, 720)
axA.set_yticks([1, 10, 100]); axA.set_yticklabels(["1", "10", "100"])
axA.set_xticks(x); axA.set_xticklabels(groups)
axA.set_ylabel("Pairs (log scale)")
axA.set_xlim(-0.55, 2.55)
style_axes(axA, grid="y")
for i in range(3):
    axA.text(x[i] - 0.19, obs[i] * 1.16, f"{obs[i]:g}", ha="center", va="bottom",
             fontsize=7.2, color=INK, fontweight="bold", zorder=10)
    axA.text(x[i] + 0.19, exp[i] * 1.16, f"{exp[i]:g}", ha="center", va="bottom",
             fontsize=6.8, color=SLATE, zorder=10)
handles = [Rectangle((0, 0), 1, 1, fc="#0E7490", ec="none"),
           Rectangle((0, 0), 1, 1, fc="#E8F5F2", ec="#64748B", lw=0.6, hatch="///")]
axA.legend(handles, ["Observed", "Expected"], loc="upper left", bbox_to_anchor=(0.0, 1.06),
           frameon=False, ncol=2, handlelength=0.9, handleheight=0.9, columnspacing=0.7,
           handletextpad=0.4, borderpad=0)
panel(axA, "A")

# ---------------- B ----------------
axB = fig.add_axes([0.585, 0.615, 0.385, 0.335])
q = qq.replace([np.inf, -np.inf], np.nan).dropna(subset=["exp", "obs", "clower", "cupper"])
q = q[(q.exp >= 0) & (q.exp <= 4.05)]
axB.fill_between(q.exp, q.clower, q.cupper, color="#DDF3EF", alpha=0.55, lw=0, zorder=1)
axB.fill_between(q.exp, q.exp - (q.cupper - q.clower) * 0.42, q.exp + (q.cupper - q.clower) * 0.42,
                 color="#BFE8E1", alpha=0.55, lw=0, zorder=2)
axB.plot([0, 4.1], [0, 4.1], color=INK, lw=1.0, ls=(0, (4, 3)), zorder=3)
axB.scatter(q.exp, -np.log10(q.obs), s=5.5, color=NAVY, alpha=0.50, lw=0, zorder=4)
axB.set_xlim(0, 4.05); axB.set_ylim(0, 5.15)
axB.set_xlabel("Expected $-\\log_{10}P$"); axB.set_ylabel("Observed $-\\log_{10}P$")
axB.set_xticks([0, 1, 2, 3, 4]); axB.set_yticks([0, 1, 2, 3, 4, 5])
style_axes(axB, grid="both")
badge(axB, 0.15, 4.55, "$\\lambda_{GC}$ = 0.737", color=INK, fs=7.2, weight="bold")
badge(axB, 3.96, 1.72, "3,798 pairs", color=SLATE, fs=6.6, ha="right", va="center")
panel(axB, "B")

# ---------------- C ----------------
axC = fig.add_axes([0.085, 0.055, 0.385, 0.485])
p = pw.copy()
p["axis"] = p["axis"].replace({"Metabolic": "Metab", "Metabolic-liver": "Metab"})
p = p[p.axis.isin(["Gut", "Skin", "Brain", "Metab"])]
g = p.groupby(["axis", "pheno"])["mdes80"].agg(["median", "min", "max", "count"]).reset_index()
order = ["Gut", "Skin", "Brain", "Metab"]
records = []
y = 0.0
for a in order[::-1]:
    sub = g[g.axis == a].sort_values("median")
    for _, r in sub.iterrows():
        records.append((y, PH_LAB.get(r.pheno, r.pheno), a, r["median"], r["min"], r["max"]))
        y += 1.0
    y += 1.25
for yy, lab, a, med, lo, hi in records:
    axC.plot([lo, hi], [yy, yy], color=lighten(AXC[a], 0.55), lw=2.0, solid_capstyle="round", zorder=2)
    axC.scatter([med], [yy], s=30, color=AXC[a], marker=AX_MARKER[a],
                edgecolor="white", linewidth=0.7, zorder=4)
om = np.median(np.exp(np.abs(pr.b)))
axC.axvline(om, color=MUTED, ls=(0, (3, 3)), lw=0.9, zorder=1)
axC.set_yticks([r[0] for r in records])
axC.set_yticklabels([r[1] for r in records])
axC.set_xscale("log")
axC.set_xlim(0.96, 2.30)
axC.set_xticks([1.0, 1.25, 1.5, 2.0]); axC.set_xticklabels(["1.00", "1.25", "1.50", "2.00"])
axC.set_xlabel("Minimum detectable OR (80% power)")
axC.set_ylim(-1.0, y - 0.4)
style_axes(axC, grid="x")
handles = [Line2D([0], [0], marker=AX_MARKER[a], color="none", markerfacecolor=AXC[a],
                  markeredgecolor="white", markersize=5, label=("Metabolic-liver" if a == "Metab" else a))
           for a in order]
axC.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.01, 1.075), frameon=False,
           ncol=4, handletextpad=0.25, columnspacing=0.9, borderpad=0)
panel(axC, "C")

# ---------------- D ----------------
axD = fig.add_axes([0.585, 0.055, 0.385, 0.485])
e = ex.copy()
e["F"] = e["beta.exposure"] ** 2 / e["se.exposure"] ** 2
F = e.loc[np.isfinite(e.F) & (e.F > 0), "F"].values
bins = np.arange(10, 92.0, 1.5)
cnt, edges = np.histogram(F, bins=bins)
centers = (edges[:-1] + edges[1:]) / 2
norm = Normalize(vmin=0, vmax=cnt.max())
cmap = cmap_from(["#EAF2F8", "#9CC3E5", "#3B82C4", "#0B4F6C"])
for c, h in zip(centers, cnt):
    axD.bar(c, h, width=1.40, color=cmap(norm(h)), edgecolor="white", lw=0.35, zorder=3)
axD.axvline(10, color=INK, lw=1.2, ls=(0, (4, 3)), zorder=5)
axD.set_xlim(9, 70); axD.set_ylim(0, 1680)
axD.set_xlabel("F statistic per variant\u2013taxon record"); axD.set_ylabel("Variant\u2013taxon records")
axD.set_xticks([10, 20, 30, 40, 50, 60, 70])
axD.set_yticks([0, 500, 1000, 1500])
style_axes(axD, grid="y")
badge(axD, 11.9, 1600, "F = 10\nminimum 14.6", color=INK, fs=6.4, weight="bold", va="top")
badge(axD, 66.5, 1600, "4 records > 70\nmax 88.4 (one SNP)", color=SLATE, fs=6.2, va="top", ha="right")
panel(axD, "D")

save(fig, "Figure1", 180, 206)
print("obs", obs)
