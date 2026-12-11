# -*- coding: utf-8 -*-
"""Figure 3 v12
A  4x4 within/between-axis correlation matrix
B  permutation null for D
C  pair-level correlations by group
D  D across phenotype sets, with the outcome-only (random-SNP) baseline
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, FancyBboxPatch
from matplotlib.colors import Normalize
import fig_style_v9 as fs
from fig_style_v9 import (INK, SLATE, MUTED, GRID, CORAL, CRIMSON, NAVY, BRAIN, METAB, SKIN,
                          AXC, AX_OF, AX_MARKER, AX_GLYPH, style_axes, panel, badge, lighten, cmap_from,
                          text_on, save, BASE)

OUTDIR = os.path.join(BASE, "03_figures", "v12")
os.makedirs(OUTDIR, exist_ok=True)
fs.OUT = OUTDIR

Z = pd.read_csv(os.path.join(BASE, "02_results", "matrix_Z.csv"))
ph = list(Z.columns[1:])
R = Z.iloc[:, 1:].corr(method="spearman").values
ax_of = np.array([AX_OF[p] for p in ph])
spec_of = {
 "K11_IBD_STRICT": "IBD", "K11_UC_STRICT2": "IBD", "K11_CD_STRICT2": "IBD",
 "L12_PSORIASIS": "PSO", "L12_PSORI_VULG": "PSO", "NAFLD": "LIVER", "CIRRHOSIS_BROAD": "LIVER",
 "F5_DEPRESSIO": "MOOD", "KRA_PSY_ANXIETY_EXMORE": "MOOD", "K11_IBS": "IBS", "K11_COELIAC": "COELIAC",
 "L12_ATOPIC": "ATOPIC", "L12_URTICARIA": "URTICARIA", "L12_ACNE": "ACNE", "L12_ROSACEANAS": "ROSACEA",
 "G6_MIGRAINE": "MIGRAINE", "T2D": "T2D", "E4_OBESITY": "T2D"}
sp_of = np.array([spec_of[p] for p in ph])

W, H = 180 / 25.4, 232 / 25.4
fig = plt.figure(figsize=(W, H))

# ---------------- A ----------------
axA = fig.add_axes([0.075, 0.635, 0.365, 0.315])
AX4 = ["Gut", "Skin", "Brain", "Metab"]
M = np.full((4, 4), np.nan)
for i, a in enumerate(AX4):
    for j, b in enumerate(AX4):
        ia = np.where(ax_of == a)[0]; ib = np.where(ax_of == b)[0]
        if i == j:
            vals = [R[x, y] for k, x in enumerate(ia) for y in ia[k + 1:]]
        else:
            vals = [R[x, y] for x in ia for y in ib]
        M[i, j] = np.mean(vals)
vmax = float(np.nanmax(M))
cmap = cmap_from(["#F7FBFF", "#D0E1F2", "#7FB2D1", "#2E6DA4", "#0B3D66"])
norm = Normalize(0, 0.36)
for i in range(4):
    for j in range(4):
        v = M[i, j]
        col = cmap(norm(v))
        axA.add_patch(FancyBboxPatch((j - 0.47 + 0.025, (3 - i) - 0.47 - 0.025), 0.94, 0.94,
                                     boxstyle="round,pad=0,rounding_size=0.06",
                                     fc=INK, ec="none", alpha=0.07, zorder=1))
        axA.add_patch(FancyBboxPatch((j - 0.47, (3 - i) - 0.47), 0.94, 0.94,
                                     boxstyle="round,pad=0,rounding_size=0.06",
                                     fc=col, ec="white", lw=2.0, zorder=2))
        tc = text_on(col)
        axA.text(j, 3 - i, f"{v:.2f}", ha="center", va="center", fontsize=8.8,
                 color=tc, fontweight="bold", zorder=4)
for j, a in enumerate(AX4):
    axA.add_patch(Rectangle((j - 0.47, -0.62), 0.94, 0.055, color=AXC[a], lw=0, clip_on=False))
    axA.add_patch(Rectangle((-0.62, 3 - j - 0.47), 0.055, 0.94, color=AXC[a], lw=0, clip_on=False))
axA.set_xlim(-0.95, 3.55); axA.set_ylim(-0.55, 3.55)
axA.set_xticks(range(4)); axA.set_xticklabels(AX4, fontsize=7.2, rotation=30, ha="right")
axA.set_yticks(range(4)); axA.set_yticklabels(AX4[::-1], fontsize=7.2)
for s in axA.spines.values():
    s.set_visible(False)
axA.tick_params(length=0, pad=3)
axA.set_aspect("equal")
panel(axA, "A", x=-0.12, y=1.05)
cax = fig.add_axes([0.470, 0.705, 0.012, 0.155])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, ticks=[0, 0.1, 0.2, 0.3])
cb.outline.set_visible(False)
cb.ax.tick_params(length=2, width=0.5, labelsize=6.4, pad=2)

# ---------------- B ----------------
axB = fig.add_axes([0.605, 0.635, 0.345, 0.315])
nh = pd.read_csv(os.path.join(BASE, "02_results", "null_H2.csv"))["D_null"].values
bins = np.linspace(min(-0.06, nh.min()), max(0.12, nh.max()), 48)
cnt, edges = np.histogram(nh, bins=bins)
centers = (edges[:-1] + edges[1:]) / 2
norm2 = Normalize(0, cnt.max())
cmap2 = cmap_from(["#EEE9FF", "#C4B5FD", BRAIN, "#3B2A8C"])
for c, h in zip(centers, cnt):
    axB.bar(c, h, width=(edges[1] - edges[0]) * 0.94, color=cmap2(norm2(h)),
            edgecolor="white", lw=0.3, zorder=2)
axB.axvline(0.0935, color=INK, lw=1.3, ls=(0, (4, 2)), zorder=4)
axB.annotate("observed $D$", xy=(0.0935, cnt.max() * 0.55),
             xytext=(0.0935 - 0.004, cnt.max() * 0.72), ha="right", va="bottom",
             fontsize=6.0, color=INK,
             arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=1, shrinkB=3))
axB.set_xlim(bins[0], bins[-1]); axB.set_ylim(0, cnt.max() * 1.25)
axB.set_xlabel("D under permuted axis labels"); axB.set_ylabel("Count")
style_axes(axB, grid="y")
badge(axB, bins[0] + 0.004, cnt.max() * 1.18, "$D$ = 0.0935\n$P_{perm}$ = 0.0007",
      color=INK, fs=7.0, weight="bold", va="top")
badge(axB, 0.0855, cnt.max() * 1.22, "10,000 label\npermutations",
      color=SLATE, fs=6.2, va="top", ha="right")
panel(axB, "B", x=-0.12, y=1.05)

# ---------------- C ----------------
axC = fig.add_axes([0.075, 0.300, 0.405, 0.270])
pairs = []
for i in range(len(ph)):
    for j in range(i + 1, len(ph)):
        if ax_of[i] == ax_of[j] and sp_of[i] == sp_of[j]:
            g = "Same axis,\nsame spectrum"
        elif ax_of[i] == ax_of[j]:
            g = "Same axis,\ndiff. spectrum"
        else:
            g = "Different\naxes"
        pairs.append((g, R[i, j]))
pj = pd.DataFrame(pairs, columns=["grp", "r"])
grp_order = ["Same axis,\nsame spectrum", "Same axis,\ndiff. spectrum", "Different\naxes"]
cols = [SKIN, METAB, "#64748B"]
marks = ["o", "s", "^"]
rng = np.random.default_rng(20261210)
for k, g in enumerate(grp_order):
    vals = pj.loc[pj.grp == g, "r"].values
    jitter = rng.uniform(-0.16, 0.16, size=len(vals))
    axC.scatter(np.full(len(vals), k) + jitter, vals, s=26, color=cols[k], alpha=0.55,
                marker=marks[k], edgecolor="white", linewidth=0.35, zorder=3)
    med = np.median(vals)
    axC.plot([k - 0.25, k + 0.25], [med, med], color=INK, lw=3.0, solid_capstyle="round", zorder=5)
    axC.text(k, 0.93, f"n = {len(vals)}", ha="center", va="bottom", fontsize=6.8,
             color=INK, fontweight="bold")
axC.axhline(np.mean([R[i, j] for i in range(len(ph)) for j in range(i + 1, len(ph)) if ax_of[i] != ax_of[j]]),
            color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=1)
axC.set_xticks([0, 1, 2]); axC.set_xticklabels(grp_order, fontsize=6.9, linespacing=1.05)
axC.set_ylim(-0.16, 1.02); axC.set_yticks([-0.1, 0, 0.25, 0.5, 0.75])
axC.set_ylabel("Correlation of MR Z scores"); axC.set_xlim(-0.55, 2.55)
style_axes(axC, grid="y")
badge(axC, 2.52, 0.80, "axis (spectrum-adjusted)  β = 0.031 (P = 0.20)\nspectrum (axis-adjusted)  β = 0.352 (P = 2.9e-10)",
      color=INK, fs=5.9, ha="right", va="top")
panel(axC, "C", x=-0.115, y=1.05)

# ---------------- D forest of D across phenotype sets ----------------
axD = fig.add_axes([0.610, 0.300, 0.340, 0.270])
s4 = pd.read_csv(os.path.join(BASE, "02_results", "v12", "Table_S4I_D_by_phenotype_set.csv"))
lab_map = {"all 18 endpoints": "All 18 endpoints",
           "exclude depression + anxiety (16)": "− mood (16)",
           "exclude NAFLD + cirrhosis (16)": "− liver (16)",
           "exclude both families (15)": "− mood, liver (14)",
           "exclude Brain axis (15)": "− brain (15)",
           "exclude Gut axis (13)": "− gut (13)",
           "exclude Skin axis (12)": "− skin (12)",
           "exclude Metabolic axis (14)": "− metabolic (14)"}
rows = []
for _, r in s4.iterrows():
    rows.append((lab_map.get(r.phenotype_set, r.phenotype_set), r.D, r.boot_lo, r.boot_hi, r.P_axis_label))
rows.append(("One per spectrum (12)", -0.0148, -0.0148, 0.0113, 0.707))
rl = pd.DataFrame(rows, columns=["lab", "D", "lo", "hi", "P"])
rl = rl.iloc[::-1].reset_index(drop=True)
base = 0.1029
axD.axvspan(0.0897, 0.1149, facecolor="#E2E8F0", edgecolor="none", alpha=0.55, lw=0, zorder=1)
axD.axvline(base, color=INK, lw=1.1, ls=(0, (4, 3)), zorder=2)
axD.axvline(0, color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=1)
for i, r in rl.iterrows():
    one = r.lab.startswith("One per")
    col = CRIMSON if one else NAVY
    axD.plot([max(r.lo, -0.05), r.hi], [i, i], color=lighten(col, 0.55), lw=2.2, solid_capstyle="round", zorder=3)
    axD.scatter([r.D], [i], s=36, facecolor=("white" if one else col),
                edgecolor=col, marker=("D" if one else "o"), linewidth=(1.1 if one else 0.7), zorder=5)
    axD.text(0.218, i, f"{r.P:.4g}" if r.P >= 0.001 else "<0.001", va="center", ha="left",
             fontsize=5.9, color=SLATE)
axD.text(0.218, len(rl) - 0.15, "$P_{perm}$", va="bottom", ha="left", fontsize=6.0, color=SLATE)
axD.set_yticks(range(len(rl))); axD.set_yticklabels(rl.lab, fontsize=6.6)
axD.set_xlim(-0.05, 0.255); axD.set_xticks([0, 0.05, 0.10])
axD.set_xlabel("D (95% bootstrap CI)")
axD.set_ylim(-0.95, len(rl) - 0.2)
style_axes(axD, grid="x"); axD.tick_params(axis="y", length=0)
axD.text(base, len(rl) - 0.45, "outcome-only\nbaseline 0.103", ha="center", va="bottom",
         fontsize=5.6, color=INK, linespacing=1.2)
panel(axD, "D", x=-0.22, y=1.05)

# ---------------- E  per-endpoint direction ----------------
axE = fig.add_axes([0.075, 0.045, 0.860, 0.175])
d = pd.read_csv(os.path.join(BASE, "02_results", "Table11_axis_consistency.csv"))
d["axis"] = d["axis"].replace({"Metabolic-liver": "Metab"})
d = d[d.axis.isin(["Gut", "Skin", "Brain", "Metab"])].copy()
rng = np.random.default_rng(23)
for k, a in enumerate(["Gut", "Skin", "Brain", "Metab"]):
    sub = d[d.axis == a]
    y = 3 - k
    jit = rng.uniform(-0.16, 0.16, size=len(sub))
    axE.scatter(sub["diff"], np.full(len(sub), y) + jit, s=24, color=AXC[a],
                marker=AX_MARKER[a], edgecolor="white", linewidth=0.6, zorder=3)
    pos = int((sub["diff"] > 0).sum())
    axE.text(0.392, y, f"{pos}/{len(sub)}", ha="right", va="center", fontsize=6.4, color=SLATE)
axE.axvline(0, color=INK, lw=0.9, ls=(0, (3, 3)), zorder=1)
axE.set_yticks([3, 2, 1, 0]); axE.set_yticklabels(["Gut", "Skin", "Brain", "Metab"], fontsize=6.6)
axE.set_xlim(-0.12, 0.40); axE.set_ylim(-0.65, 3.55)
axE.set_xticks([-0.1, 0, 0.1, 0.2, 0.3, 0.4])
axE.set_xlabel("Within \u2212 between mean correlation")
style_axes(axE, grid="x"); axE.tick_params(axis="y", length=0, pad=3)
axE.text(0.392, 3.36, "15/18 > 0", ha="right", va="bottom", fontsize=6.2,
         color=INK, fontweight="bold")
panel(axE, "E", x=-0.055, y=1.05)

save(fig, "Figure3", 180, 232)
print(np.round(M, 3))
print(rl.to_string())
