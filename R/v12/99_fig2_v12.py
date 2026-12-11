# -*- coding: utf-8 -*-
"""Figure 2 v12
A  volcano of all 3,798 pairs
B  forest of the 24 nominal pairs (flat markers, axis colour)
C  flat grouped bars of risk/protective direction by axis (no 3D prism)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import fig_style_v9 as fs
from fig_style_v9 import (INK, SLATE, MUTED, CORAL, CRIMSON, NAVY, AXC, AX_MARKER, AX_GLYPH, AX_HATCH, AX_OF, PH_LAB,
                          style_axes, panel, badge, glow, lighten, darken, cmap_from,
                          tax_short, save, BASE)

OUTDIR = os.path.join(BASE, "03_figures", "v12")
os.makedirs(OUTDIR, exist_ok=True)
fs.OUT = OUTDIR

pr = pd.read_csv(os.path.join(BASE, "02_results", "MR_primary.csv"))
c1 = pd.read_csv(os.path.join(BASE, "03_figures", "Table1_candidate_pairs_v12.csv"))

W, H = 180 / 25.4, 214 / 25.4
fig = plt.figure(figsize=(W, H))

# ---------------- A ----------------
axA = fig.add_axes([0.060, 0.405, 0.380, 0.545])
x = pr.b.values; y = -np.log10(pr.pval.values)
hb = axA.hexbin(x, y, gridsize=(58, 46), extent=(-0.55, 0.55, 0, 5.3),
                cmap=cmap_from(["#FFFFFF", "#E6F6F3", "#BDECE4"]),
                mincnt=1, linewidths=0, alpha=0.75, zorder=1)
axA.scatter(x, y, s=3.2, c="#8FA3B8", alpha=0.22, lw=0, zorder=2, rasterized=True)
axA.axvline(0, color=MUTED, lw=0.8, ls=(0, (3, 3)), zorder=1)
bonf = -np.log10(0.05 / len(pr))
axA.axhline(bonf, color=INK, lw=0.9, ls=(0, (4, 3)), zorder=4)

nom = pr[pr.pval < 0.01].copy()
for _, r in nom.iterrows():
    glow(axA, r.b, -np.log10(r.pval), CRIMSON, s=80, n=2, alpha0=0.16, z=3)
axA.scatter(nom.b, -np.log10(nom.pval), s=34, color=CRIMSON, edgecolor="white",
            linewidth=0.7, zorder=6)
top = pr.nsmallest(2, "pval")
axA.scatter(top.b, -np.log10(top.pval), s=95, marker="*", color=CORAL,
            edgecolor=INK, linewidth=0.6, zorder=8)
for i, (_, r) in enumerate(top.iterrows()):
    lab = f"{tax_short(r.exposure)} | {PH_LAB.get(r.pheno, r.pheno)}"
    dx = 0.13 if r.b > 0 else -0.13
    axA.annotate(lab, xy=(r.b, -np.log10(r.pval)), xytext=(r.b + dx, -np.log10(r.pval) + 0.30),
                 ha="left" if dx > 0 else "right", va="bottom", fontsize=6.0, color=INK,
                 arrowprops=dict(arrowstyle="-", color=INK, lw=0.6,
                                 shrinkA=1, shrinkB=4), zorder=9)
axA.set_xlim(-0.55, 0.55); axA.set_ylim(0, 5.3)
axA.set_xlabel("log OR per SD of abundance"); axA.set_ylabel("$-\\log_{10}P$")
axA.set_xticks([-0.4, -0.2, 0, 0.2, 0.4]); axA.set_yticks([0, 1, 2, 3, 4, 5])
style_axes(axA, grid="y")
leg = [Line2D([0], [0], marker="o", color="none", markerfacecolor=CRIMSON,
              markeredgecolor="white", markersize=4.5, label="P < 0.01 (24)"),
       Line2D([0], [0], marker="*", color="none", markerfacecolor=CORAL,
              markeredgecolor=INK, markersize=7, label="two smallest P")]
axA.legend(handles=leg, loc="upper left", bbox_to_anchor=(0.0, 1.0), frameon=False,
           fontsize=5.8, handletextpad=0.3, labelspacing=0.25, borderpad=0)
badge(axA, 0.50, 4.94, "Bonferroni\nP = 1.3 \u00d7 10$^{-5}$", color=INK, fs=6.2, ha="right", va="bottom")
badge(axA, -0.50, 0.55, "3,798 pairs\n0 pass FDR", color=SLATE, fs=6.4, va="top")
panel(axA, "A")

# ---------------- B ----------------
axB = fig.add_axes([0.665, 0.345, 0.315, 0.605])
d = c1.copy()
d["lab"] = [f"{tax_short(e)} | {PH_LAB.get(p, p)}" for e, p in zip(d.exposure, d.pheno)]
d["axis2"] = d["axis"].replace({"Metabolic-liver": "Metab"})
d = d.sort_values("OR").reset_index(drop=True)
yy = np.arange(len(d))
for i, r in d.iterrows():
    col = AXC[r.axis2]
    axB.plot([r.OR_lci, r.OR_uci], [i, i], color=lighten(col, 0.45), lw=2.2,
             solid_capstyle="round", zorder=2)
    axB.scatter([r.OR], [i], s=32, color="white", edgecolor=col, linewidth=1.0,
                marker=AX_MARKER[r.axis2], zorder=4)
axB.axvline(1, color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=1)
axB.set_yticks(yy); axB.set_yticklabels(d.lab, fontsize=5.4)
for tick in axB.get_yticklabels():
    tick.set_color(INK)
axB.set_xscale("log"); axB.set_xlim(0.32, 2.35)
axB.set_xticks([0.4, 0.6, 1.0, 1.5, 2.0]); axB.set_xticklabels(["0.4", "0.6", "1.0", "1.5", "2.0"])
axB.set_xlabel("OR (95% CI); 24 nominal pairs"); axB.set_ylim(-0.8, len(d) - 0.2)
style_axes(axB, grid="x")
axB.tick_params(axis="y", length=0, pad=3)
panel(axB, "B", x=-0.42)

# ---------------- C ----------------
axC = fig.add_axes([0.095, 0.045, 0.86, 0.235])
axes_order = ["Gut", "Skin", "Brain", "Metab"]
cnt = (c1.assign(axis=c1.axis.replace({"Metabolic-liver": "Metab"}),
                 dir=np.where(c1.OR >= 1, "Risk", "Protective"))
       .groupby(["axis", "dir"]).size().unstack(fill_value=0)
       .reindex(axes_order).fillna(0))
xpos = np.arange(4)
w = 0.30
colors = {"Risk": {a: darken(AXC[a], 0.02) for a in axes_order},
          "Protective": {a: lighten(AXC[a], 0.55) for a in axes_order}}
for i, a in enumerate(axes_order):
    hp = cnt.loc[a, "Protective"]; hr = cnt.loc[a, "Risk"]
    axC.bar(xpos[i] - 0.17, hp, width=w, color=colors["Protective"][a], edgecolor=INK,
            linewidth=0.35, hatch="///", zorder=3)
    axC.bar(xpos[i] + 0.17, hr, width=w, color=colors["Risk"][a], edgecolor="none", zorder=3)
    axC.text(xpos[i] - 0.17, hp + 0.12, f"{int(hp)}", ha="center", va="bottom", fontsize=7.0, color=SLATE)
    axC.text(xpos[i] + 0.17, hr + 0.12, f"{int(hr)}", ha="center", va="bottom", fontsize=7.0,
             color=INK, fontweight="bold")
axC.set_xlim(-0.6, 3.6); axC.set_ylim(0, 7.2)
axC.set_xticks(xpos); axC.set_xticklabels(["Gut", "Skin", "Brain", "Metabolic\u2013liver"])
axC.set_yticks([0, 2, 4, 6]); axC.set_ylabel("Pairs")
style_axes(axC, grid="y")
axC.tick_params(axis="x", length=0, pad=4)
h = [Rectangle((0, 0), 1, 1, fc=darken(AXC["Gut"], 0.02), ec="none", label="Risk"),
     Rectangle((0, 0), 1, 1, fc=lighten(AXC["Gut"], 0.55), ec=INK, lw=0.35, hatch="///",
               label="Protective")]
axC.legend(handles=h, loc="upper right", bbox_to_anchor=(1.0, 1.0), frameon=False, ncol=2,
           handlelength=0.9, handleheight=0.9, columnspacing=1.0)
panel(axC, "C", x=-0.055, y=1.04)

save(fig, "Figure2", 180, 214)
print(cnt)
