# -*- coding: utf-8 -*-
"""Figure 4 v12
A  Q/df distribution under the v12 (Cochran-Q) primary analysis
B  fixed-effect vs Q-inflated counts, flat bars (no 3D prism)
C  PP.H4 at the coloc default prior (p12 = 1e-5), not 1e-4
D  prior-sensitivity heat map: four priors + two robustness scenarios, all at p12 = 1e-5
"""
import os, sys, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Rectangle
import fig_style_v9 as fs
from fig_style_v9 import (INK, SLATE, MUTED, GRID, CORAL, CRIMSON, NAVY, BRAIN, GUT,
                          style_axes, panel, badge, glow, lighten, text_on, save, BASE)

OUTDIR = os.path.join(BASE, "03_figures", "v12")
os.makedirs(OUTDIR, exist_ok=True)
fs.OUT = OUTDIR

pr = pd.read_csv(os.path.join(BASE, "02_results", "MR_primary.csv"))
t4 = pd.read_csv(os.path.join(BASE, "02_results", "Table4_coloc.csv"))
t7 = pd.read_csv(os.path.join(BASE, "02_results", "v12", "Table7b_coloc_BF.csv"))
scen_path = os.path.join(BASE, "02_results", "v12", "Table7d_coloc_scenarios_p12e5.csv")
t7d = pd.read_csv(scen_path) if os.path.exists(scen_path) else None

def norm_sf(z):
    return 0.5 * math.erfc(abs(z) / math.sqrt(2))

W, H = 180 / 25.4, 235 / 25.4
fig = plt.figure(figsize=(W, H))

# ---------------- A ----------------
axA = fig.add_axes([0.075, 0.660, 0.385, 0.290])
q = pr.loc[np.isfinite(pr.Q) & np.isfinite(pr.Q_df) & (pr.Q_df > 0) & (pr.Q > 0), :].copy()
q["qdf"] = q.Q / q.Q_df
up, dn = q[q.qdf > 1], q[q.qdf <= 1]
bins = np.logspace(np.log10(0.05), np.log10(300), 62)
axA.hist(dn.qdf, bins=bins, color="#9CC3E5", edgecolor="white", lw=0.35, zorder=3)
axA.hist(up.qdf, bins=bins, color="#1D4ED8", edgecolor="white", lw=0.35, hatch="///", zorder=4)
axA.axvline(1, color=INK, lw=1.0, ls=(0, (4, 3)), zorder=5)
axA.set_xscale("log"); axA.set_xlim(0.05, 300); axA.set_ylim(0, 520)
axA.set_xticks([0.05, 0.2, 1, 5, 20, 100]); axA.set_xticklabels(["0.05", "0.2", "1", "5", "20", "100"])
axA.set_yticks([0, 100, 200, 300, 400, 500])
axA.set_xlabel("$Q$ / $df$"); axA.set_ylabel("Pairs")
style_axes(axA, grid="y")
h = [Rectangle((0, 0), 1, 1, fc="#9CC3E5", ec="none", label=f"Q \u2264 df: {len(dn):,}"),
     Rectangle((0, 0), 1, 1, fc="#1D4ED8", ec="white", lw=0.5, hatch="///",
               label=f"Q > df: {len(up):,}")]
axA.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, 1.02), frameon=False,
           handlelength=0.8, handleheight=0.8, handletextpad=0.35, labelspacing=0.25)
badge(axA, 1.4, 470, f"max Q/df = {q.qdf.max():.1f}\n(SE inflated {math.sqrt(q.qdf.max()):.1f}-fold)",
      color=INK, fs=6.0, va="top")
panel(axA, "A")

# ---------------- B ----------------
axB = fig.add_axes([0.575, 0.660, 0.390, 0.290])
pr["z_fixed"] = pr.b / pr.se_fixed
pr["p_fixed"] = [2 * norm_sf(z) for z in pr.z_fixed]
n_fixed = int((pr.p_fixed < 0.05).sum())
n_q = int((pr.pval < 0.05).sum())
rows = [("Fixed effect", n_fixed, "#D8E6F3", "#2E6DA4", None),
        ("Q-inflated RE", n_q, "#F6D5C0", "#C2410C", "///")]
for i, (lab, n, fc, ec, ht) in enumerate(rows):
    y = 1 - i
    axB.barh(y, n, height=0.52, color=fc, edgecolor=(ec if ht else "none"),
             linewidth=(0.6 if ht else 0), hatch=ht, zorder=3)
    axB.plot([n, n], [y - 0.26, y + 0.26], color=ec, lw=1.2, zorder=4)
    axB.text(n + 10, y, f"{n}", ha="left", va="center", fontsize=8.6, color=INK, fontweight="bold")
axB.set_yticks([0, 1]); axB.set_yticklabels(["Q-inflated RE", "Fixed effect"], fontsize=7.6)
axB.set_xlim(0, 285); axB.set_ylim(-0.6, 1.6)
axB.set_xticks([0, 100, 200]); axB.set_xlabel("Pairs, nominal P < 0.05")
style_axes(axB, grid="x"); axB.tick_params(axis="y", length=0)
badge(axB, 282, 1.50, "FDR < 0.05 in both: 0", color=CRIMSON, fs=6.6, ha="right", va="top", weight="bold")
panel(axB, "B")

# ---------------- C ----------------
axC = fig.add_axes([0.100, 0.325, 0.395, 0.245])
gmap = t4.dropna(subset=["gene_name"]).drop_duplicates("gene")[["gene", "gene_name"]]
gmap = gmap[gmap.gene_name != ""]

def label_frame(df):
    d = df.copy()
    d["pp"] = pd.to_numeric(d["PP.H4"], errors="coerce")
    d = d.merge(gmap, on="gene", how="left")
    d["gname"] = d.gene_name.fillna(d.gene)
    d["key"] = d.exposure.astype(str) + "|" + d.pheno.astype(str) + "|" + d.gene.astype(str)
    return d

full = label_frame(t7)
sfx = full.pheno.str.replace("K11_", "", regex=False).str.replace("L12_", "", regex=False)
sfx = sfx.replace({"PSORI_VULG": "PV", "PSORIASIS": "PSO"})
dupname = full.drop_duplicates("key").gname
dupname = set(dupname[dupname.duplicated(keep=False)].tolist())
full["lab"] = [g if g not in dupname else f"{g} ({s})" for g, s in zip(full.gname, sfx)]
full["short"] = [("ENSG\u2026" + g[-4:]) if g.startswith("ENSG") else g for g in full.lab]

c = full[np.isclose(full.p12, 1e-5)].sort_values("pp").reset_index(drop=True)
c = c.tail(12).reset_index(drop=True)
for i, r in c.iterrows():
    col = "#1D4ED8" if r.pp > 0.5 else "#64748B"
    axC.plot([0, r.pp], [i, i], color=lighten(col, 0.55), lw=2.4, solid_capstyle="round", zorder=2)
    if r.pp > 0.5:
        glow(axC, r.pp, i, col, s=55, n=2, alpha0=0.18, z=3)
    axC.scatter([r.pp], [i], s=36, facecolor=("#1D4ED8" if r.pp > 0.5 else "white"),
                edgecolor=col, marker=("o" if r.pp > 0.5 else "s"), linewidth=1.0, zorder=5)
    axC.text(r.pp + 0.022, i, f"{r.pp:.2f}", va="center", ha="left", fontsize=6.0, color=INK)
axC.axvline(0.5, color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=1)
axC.set_yticks(range(len(c))); axC.set_yticklabels(c.short, fontsize=6.8)
axC.set_xlim(0, 1.14); axC.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
axC.set_xlabel("PP.H4 (p12 = 1e-5)")
axC.set_ylim(-0.7, len(c) - 0.3)
style_axes(axC, grid="x"); axC.tick_params(axis="y", length=0)
axC.text(0.0, 1.015, "BF43 = 2e-4 to 4e-3 for all 12", transform=axC.transAxes,
         fontsize=5.8, color=INK, va="bottom", ha="left")
panel(axC, "C", x=-0.13, y=1.04)

# ---------------- D  prior + scenario heat map ----------------
axD = fig.add_axes([0.560, 0.325, 0.320, 0.245])
top5_keys = c.sort_values("pp", ascending=False).key.head(5).tolist()
priors = [1e-6, 1e-5, 1e-4, 1e-3]
rows_lab = []
mat = np.full((len(top5_keys), 6), np.nan)
for i, k in enumerate(top5_keys):
    sub = full[full.key == k]
    rows_lab.append(sub.short.iloc[0])
    for j, p in enumerate(priors):
        v = sub[np.isclose(sub.p12, p)].pp
        if len(v):
            mat[i, j] = float(v.iloc[0])
    if t7d is not None:
        ex, ph, ge = k.split("|")
        for j, sc in [(4, "drop_top_snp"), (5, "window_250kb")]:
            v = t7d[(t7d.exposure.astype(str) == ex) & (t7d.pheno.astype(str) == ph) &
                    (t7d.gene.astype(str) == ge) & (t7d.scenario == sc)]["PP.H4"]
            if len(v):
                mat[i, j] = float(v.iloc[0])

cmap = mpl.colors.LinearSegmentedColormap.from_list("pp", ["#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"])
norm = mpl.colors.Normalize(0, 1)
axD.imshow(np.ma.masked_invalid(mat), cmap=cmap, norm=norm, aspect="auto", zorder=1)
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        if np.isfinite(mat[i, j]):
            axD.text(j, i, f"{mat[i,j]:.2f}", ha="center", va="center", fontsize=6.0,
                     color=text_on(cmap(norm(mat[i, j]))), zorder=3)
axD.set_xticks(range(6))
axD.set_xticklabels(["1e-6", "1e-5", "1e-4", "1e-3", "drop\nSNP", "\u00b1250\nkb"], fontsize=6.4)
axD.set_yticks(range(len(rows_lab))); axD.set_yticklabels(rows_lab, fontsize=6.8)
axD.set_xlim(-0.5, 5.5); axD.set_ylim(len(rows_lab) - 0.5, -1.05)
axD.tick_params(length=0)
for s in axD.spines.values():
    s.set_visible(False)
axD.axvline(2.5, color=INK, lw=1.1, zorder=4)
axD.text(1.5, -0.76, "prior p12", ha="center", va="center", fontsize=6.3, color=SLATE)
axD.text(4.5, -0.76, "robustness\n(p12 = 1e-5)", ha="center", va="center", fontsize=6.0,
         color=SLATE, linespacing=1.25)
axD.set_xlabel("Prior p12 / sensitivity scenario", labelpad=6)
panel(axD, "D", x=-0.20, y=1.055)
cax = fig.add_axes([0.893, 0.435, 0.013, 0.090])
mpl.colorbar.ColorbarBase(cax, cmap=cmap, norm=norm, orientation="vertical", ticks=[0, 0.5, 1.0])
cax.tick_params(labelsize=5.6, length=1.8, pad=1.2)
cax.set_ylabel("PP.H4", fontsize=5.8, labelpad=4)
for s in cax.spines.values():
    s.set_linewidth(0.5); s.set_color(MUTED)

# ---------------- E  outlier screen ----------------
axE = fig.add_axes([0.135, 0.045, 0.795, 0.175])
counts = [("Q P < 0.05", 529), ("MR-PRESSO", 120),
          ("Radial", 478), ("Re-estimated", 119)]
for i, (lab, n) in enumerate(counts[::-1]):
    axE.plot([0, n], [i, i], color="#CBD5E1", lw=2.6, solid_capstyle="round", zorder=2)
    axE.scatter([n], [i], s=40, color=GUT, edgecolor="white", linewidth=0.8, zorder=5)
    axE.text(n + 8, i, f"{n}", va="center", ha="left", fontsize=6.6, color=INK, fontweight="bold")
axE.set_yticks(range(4)); axE.set_yticklabels([c[0] for c in counts[::-1]], fontsize=6.0, linespacing=1.05)
axE.set_xlim(0, 610); axE.set_xticks([0, 200, 400, 600])
axE.set_xlabel("Pairs (of 3,798)"); axE.set_ylim(-0.6, 3.6)
style_axes(axE, grid="x"); axE.tick_params(axis="y", length=0, pad=4)
panel(axE, "E", x=-0.11, y=1.05)

save(fig, "Figure4", 180, 235)
print("fixed", n_fixed, "q", n_q)
print(rows_lab)
print(np.round(mat, 3))
