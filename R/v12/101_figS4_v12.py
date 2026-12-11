# -*- coding: utf-8 -*-
"""Figure S4 v12: reverse IVW for the 17 estimable pairs of the 24-pair nominal set."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import fig_style_v9 as fs
from fig_style_v9 import (AXC, AX_OF, PH_LAB, SLATE, MUTED, INK, style_axes, panel,
                          lighten, tax_short, PAPER)

OUT = os.path.join(fs.BASE, "03_figures", "v12")
os.makedirs(OUT, exist_ok=True)

r = pd.read_csv(os.path.join(fs.BASE, "02_results", "reverse_MR_results.csv"))
c = pd.read_csv(os.path.join(fs.BASE, "03_figures", "Table1_candidate_pairs_v12.csv"))
m = r.merge(c[["exposure", "pheno"]], on=["exposure", "pheno"], how="inner")
m = m[m.method.notna() & m.beta.notna()].copy()
m["lci"] = m.beta - 1.96 * m.se; m["uci"] = m.beta + 1.96 * m.se
m["axis"] = m.pheno.map(AX_OF).replace({"Metabolic-liver": "Metab"})
m["lab"] = [f"{PH_LAB.get(p, p)} \u2192 {tax_short(e)}" for p, e in zip(m.pheno, m.exposure)]
m = m.sort_values("beta").reset_index(drop=True)

fig = plt.figure(figsize=(180 / 25.4, 112 / 25.4))
ax = fig.add_axes([0.345, 0.115, 0.585, 0.805])
for i, row in m.iterrows():
    col = AXC[row.axis]
    ax.plot([row.lci, row.uci], [i, i], color=lighten(col, 0.55), lw=2.0, solid_capstyle="round", zorder=2)
    ax.scatter([row.beta], [i], s=28, color=col, edgecolor="white", linewidth=0.7, zorder=5)
    plab = f"{row.p:.1e}" if row.p < 0.01 else (f"{row.p:.3f}" if row.p < 0.1 else f"{row.p:.2f}")
    ax.text(0.215, i, plab, va="center", ha="left", fontsize=5.9, color=SLATE)
ax.axvline(0, color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=1)
ax.set_yticks(range(len(m))); ax.set_yticklabels(m.lab, fontsize=6.2)
ax.set_xlim(-0.32, 0.26); ax.set_xticks([-0.3, -0.2, -0.1, 0, 0.1, 0.2])
ax.set_xlabel("Reverse IVW estimate (SD taxon per log-odds of disease)")
ax.set_ylim(-0.7, len(m) - 0.3)
style_axes(ax, grid="x")
ax.tick_params(axis="y", length=0)

png = os.path.join(OUT, "FigureS4.png"); pdf = os.path.join(OUT, "FigureS4.pdf")
fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.10, facecolor=PAPER)
fig.savefig(pdf, bbox_inches="tight", pad_inches=0.10, facecolor=PAPER, format="pdf")
plt.close(fig)
print("saved", png, len(m))
