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

OUTDIR = os.path.join(BASE, "03_figures", "v15")
os.makedirs(OUTDIR, exist_ok=True)
fs.OUT = OUTDIR

pr = pd.read_csv(os.path.join(BASE, "02_results", "MR_primary.csv"))
c1 = pd.read_csv(os.path.join(BASE, "03_figures", "Table1_candidate_pairs_v12.csv"))
tost = pd.read_csv(os.path.join(BASE, "02_results", "v12", "Table29b_tost_summary.csv"))
toste = pd.read_csv(os.path.join(BASE, "02_results", "v12", "Table29c_tost_by_endpoint.csv"))

W, H = 180 / 25.4, 224 / 25.4
fig = plt.figure(figsize=(W, H))

# ---------------- A ----------------
axA = fig.add_axes([0.060, 0.450, 0.380, 0.510])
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
axA.set_xlim(-0.55, 0.55); axA.set_ylim(0, 5.35)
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
panel(axA, "A", y=1.00)

# ---------------- B ----------------
axB = fig.add_axes([0.665, 0.420, 0.315, 0.540])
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
panel(axB, "B", x=-0.42, y=0.99)

# ---------------- C  equivalence testing ----------------
axC = fig.add_axes([0.085, 0.055, 0.385, 0.275])
margins = [1.10, 1.15, 1.20]
labels = ["\u00b110%", "\u00b115%", "\u00b120%"]
xpos = np.arange(3)
shares = [float(tost.loc[np.isclose(tost.margin, m), "share_equiv"].iloc[0]) for m in margins]
axC.bar(xpos, shares, width=0.56, color="#9CC3E5", edgecolor=INK, linewidth=0.6, zorder=2)
rng = np.random.default_rng(17)
for i, m in enumerate(margins):
    sub = toste[np.isclose(toste.margin, m)]
    jit = rng.uniform(-0.15, 0.15, size=len(sub))
    axC.scatter(i + jit, sub.share_equiv, s=10, facecolors="none", edgecolors=SLATE,
                linewidth=0.5, alpha=0.65, zorder=4)
    axC.text(i, shares[i] + 0.018, f"{shares[i]*100:.1f}%", ha="center", va="bottom",
             fontsize=7.0, color=INK, fontweight="bold")
axC.set_xlim(-0.55, 2.55); axC.set_ylim(0, 0.62)
axC.set_xticks(xpos); axC.set_xticklabels(labels)
axC.set_yticks([0, 0.2, 0.4, 0.6]); axC.set_yticklabels(["0", "20", "40", "60"])
axC.set_xlabel("TOST margin (OR)"); axC.set_ylabel("Pairs equivalent to null (%)")
style_axes(axC, grid="y"); axC.tick_params(axis="x", length=0, pad=3)
axC.text(0.0, 1.02, "bars: all 3,798 pairs; dots: 18 endpoints", transform=axC.transAxes,
         fontsize=5.7, color=SLATE, va="bottom", ha="left")
panel(axC, "C", x=-0.14, y=1.04)

# ---------------- D  MHC-region sensitivity ----------------
axD = fig.add_axes([0.590, 0.050, 0.380, 0.270])
a = pd.read_csv(os.path.join(BASE, "02_results", "MR_primary.csv"))
b = pd.read_csv(os.path.join(BASE, "02_results", "v12", "MR_MHCexcl_v12.csv"))
m = a[["id.exposure", "pheno", "exposure", "OR"]].merge(
    b[["id.exposure", "pheno", "OR"]], on=["id.exposure", "pheno"], suffixes=("_a", "_b")).dropna()
m["la"] = np.log(m.OR_a); m["lb"] = np.log(m.OR_b); m["d"] = m.lb - m.la
chg = m[np.abs(m.d) >= 0.10].copy()
chg["ad"] = chg.d.abs(); chg = chg.sort_values("ad").reset_index(drop=True)
for i, r in chg.iterrows():
    pos = r.d > 0
    axD.barh(i, r.d, height=0.52, color=CRIMSON if pos else NAVY,
             edgecolor="white", linewidth=0.7, hatch="" if pos else "////", zorder=3)
    axD.text(r.d + (0.055 if pos else -0.055), i, f"{r.d:+.2f}",
             va="center", ha="left" if pos else "right", fontsize=6.2,
             color=INK, fontweight="bold", zorder=5)
axD.axvline(0, color=INK, lw=0.8, zorder=4)
for xx in (-0.10, 0.10):
    axD.axvline(xx, color=MUTED, lw=0.7, ls=(0, (2, 2)), zorder=2)
axD.set_yticks(range(len(chg)))
axD.set_yticklabels([f"{tax_short(e)}\n\u2192 {PH_LAB.get(p, p)}" for e, p in zip(chg.exposure, chg.pheno)],
                    fontsize=5.5, linespacing=1.0)
axD.set_xlim(-0.42, 2.58); axD.set_xticks([0, 0.5, 1.0, 1.5, 2.0, 2.5])
axD.set_xlabel("\u0394 log OR (MHC excluded \u2212 primary)")
axD.set_ylim(-0.55, len(chg) - 0.45)
style_axes(axD, grid="x"); axD.tick_params(axis="y", length=0)
axD.text(0.0, 1.015, "4/3,798 pairs shift >0.10 log OR", transform=axD.transAxes,
         fontsize=5.6, color=SLATE, va="bottom", ha="left")
panel(axD, "D", x=-0.48, y=1.04)

save(fig, "Figure2", 180, 224)
print(chg[["exposure", "pheno", "OR_a", "OR_b"]].to_string())
