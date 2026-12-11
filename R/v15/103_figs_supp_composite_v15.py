# -*- coding: utf-8 -*-
"""v15: merge six supplementary figures into three composite supplementary figures."""
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from fig_style_v9 import *

OUT = os.path.join(BASE, "03_figures", "v15")
os.makedirs(OUT, exist_ok=True)


def save_supp(fig, name, w_mm, h_mm):
    png = os.path.join(OUT, f"{name}.png")
    pdf = os.path.join(OUT, f"{name}.pdf")
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.10, facecolor=PAPER)
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.10, facecolor=PAPER, format="pdf")
    plt.close(fig)
    print("saved", png)


# ================= S1: correlation matrix + endpoint dumbbells =================
Z = pd.read_csv(os.path.join(BASE, "02_results", "matrix_Z.csv"))
ph_all = list(Z.columns[1:])
order = ["K11_IBS", "K11_IBD_STRICT", "K11_UC_STRICT2", "K11_CD_STRICT2", "K11_COELIAC",
         "L12_ATOPIC", "L12_PSORIASIS", "L12_PSORI_VULG", "L12_URTICARIA", "L12_ACNE", "L12_ROSACEANAS",
         "F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE", "G6_MIGRAINE", "NAFLD", "CIRRHOSIS_BROAD", "T2D", "E4_OBESITY"]
order = [p for p in order if p in ph_all]
R = Z[order].corr(method="spearman").values
labs = [PH_LAB[p] for p in order]

fig = plt.figure(figsize=(180 / 25.4, 210 / 25.4))
axA = fig.add_axes([0.185, 0.476, 0.665, 0.500])
cmap = cmap_from(["#2E5E8C", "#7FB2D1", "#FFFFFF", "#F7B7A8", "#C0392B"])
mask = np.eye(len(order), dtype=bool)
data = np.ma.array(R, mask=mask)
im = axA.imshow(data, cmap=cmap, vmin=-0.35, vmax=0.75, interpolation="nearest", aspect="equal")
for b in [4.5, 10.5, 13.5]:
    axA.axhline(b, color="white", lw=3.0)
    axA.axvline(b, color="white", lw=3.0)
axA.set_xticks(range(len(order))); axA.set_xticklabels(labs, rotation=58, ha="right", fontsize=6.3)
axA.set_yticks(range(len(order))); axA.set_yticklabels(labs, fontsize=6.3)
axA.tick_params(length=0, pad=2)
for s in axA.spines.values():
    s.set_visible(False)
cols = [AXC[AX_OF[p]] for p in order]
for i, c in enumerate(cols):
    axA.add_patch(Rectangle((-0.62, i - 0.5), 0.10, 1, color=c, lw=0, clip_on=False))
cax = fig.add_axes([0.225, 0.395, 0.583, 0.012])
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-0.2, 0, 0.2, 0.4, 0.6])
cb.outline.set_visible(False)
cb.ax.tick_params(length=2.5, width=0.5, labelsize=6.2, pad=2)
cax.set_title("Spearman r", fontsize=6.2, pad=3)
fig.text(0.13, 0.958, "A", fontsize=11.5, fontweight="bold", color=INK, ha="left", va="bottom", zorder=30)

d = pd.read_csv(os.path.join(BASE, "02_results", "Table11_axis_consistency.csv"))
d["axis"] = d.axis.replace({"Metabolic-liver": "Metab"})
d["pheno"] = d["pheno"].replace({"MASLD": "NAFLD"})
d = d[d.axis.isin(["Gut", "Skin", "Brain", "Metab"])].copy()
d["ord"] = d.axis.map({"Gut": 0, "Skin": 1, "Brain": 2, "Metab": 3})
d = d.sort_values(["ord", "within"], ascending=[True, True]).reset_index(drop=True)
axB = fig.add_axes([0.225, 0.071, 0.580, 0.262])
y = np.arange(len(d))
for i, r in d.iterrows():
    c = AXC[r.axis]
    axB.plot([r["between"], r["within"]], [i, i], color=lighten(c, 0.55), lw=1.8, solid_capstyle="round", zorder=2)
    axB.scatter([r["between"]], [i], s=26, facecolor="white", edgecolor=SLATE, linewidth=0.8, zorder=4)
    axB.scatter([r["within"]], [i], s=32, color=c, edgecolor="white", linewidth=0.7, zorder=5)
axB.axvline(0, color=MUTED, lw=0.9, zorder=1)
axB.set_yticks(y); axB.set_yticklabels(d.pheno, fontsize=6.1)
for tick, r in zip(axB.get_yticklabels(), d.itertuples()):
    tick.set_color(AXC[r.axis])
axB.set_xlim(-0.06, 0.48); axB.set_xticks([0, 0.1, 0.2, 0.3, 0.4])
axB.set_xlabel("Mean MR Z correlation", fontsize=7.0)
axB.set_ylim(-0.7, len(d) - 0.3)
style_axes(axB, grid="x")
axB.tick_params(axis="y", length=0, pad=2)
h = [Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor=SLATE,
            markersize=5.0, label="Between axes"),
     Line2D([0], [0], marker="o", color="none", markerfacecolor=GUT, markeredgecolor="white",
            markersize=5.0, label="Within axis")]
axB.legend(handles=h, loc="upper right", bbox_to_anchor=(1.0, 1.0), frameon=False, ncol=2,
           handletextpad=0.3, columnspacing=0.8, fontsize=5.6)
fig.text(0.13, 0.345, "B", fontsize=11.5, fontweight="bold", color=INK, ha="left", va="bottom", zorder=30)
save_supp(fig, "FigureS1", 180, 210)

# ================= S2: power + reverse MR =================
pw = pd.read_csv(os.path.join(BASE, "02_results", "Table28_power.csv"))
pw["axis"] = pw.axis.replace({"Metabolic": "Metab", "Metabolic-liver": "Metab"})
pw = pw[pw.axis.isin(["Gut", "Skin", "Brain", "Metab"])]

fig = plt.figure(figsize=(180 / 25.4, 210 / 25.4))
axA = fig.add_axes([0.075, 0.600, 0.380, 0.300])
axB = fig.add_axes([0.555, 0.600, 0.380, 0.300])
rng = np.random.default_rng(7)
for i, a in enumerate(["Gut", "Skin", "Brain", "Metab"]):
    v = pw.loc[pw.axis == a, "mdes80"].values
    axA.boxplot([v], positions=[i], widths=0.48, patch_artist=True, showfliers=False,
                medianprops=dict(color=INK, lw=1.4), whiskerprops=dict(color=SLATE, lw=0.7),
                capprops=dict(color=SLATE, lw=0.7),
                boxprops=dict(facecolor=lighten(AXC[a], 0.55), edgecolor=AXC[a], lw=0.8))
    axA.scatter(i + rng.uniform(-0.13, 0.13, len(v)), v, s=2.8, color=AXC[a], alpha=0.20, lw=0, zorder=3)
axA.axhline(1, color=CORAL, lw=0.9, ls=(0, (3, 3)))
axA.set_xticks(range(4)); axA.set_xticklabels(["Gut", "Skin", "Brain", "Metab"])
axA.set_ylim(1.0, 1.44); axA.set_yticks([1.0, 1.1, 1.2, 1.3, 1.4])
axA.set_ylabel("Minimum detectable OR\nat 80% power", fontsize=7.0)
style_axes(axA, grid="y")
panel(axA, "A", x=-0.16, y=1.04, size=11.5)

for a in ["Gut", "Skin", "Brain", "Metab"]:
    v = np.sort(pw.loc[pw.axis == a, "power"].values)
    axB.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=AXC[a], lw=2.0,
             label=("Metabolic-liver" if a == "Metab" else a))
axB.set_xlim(0, 0.35); axB.set_ylim(0, 1.03)
axB.set_xticks([0, 0.1, 0.2, 0.3]); axB.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
axB.set_xlabel("Power (α = 0.05, two-sided)", fontsize=7.0)
axB.set_ylabel("Cumulative fraction of pairs", fontsize=7.0)
style_axes(axB, grid="both")
axB.legend(loc="lower right", bbox_to_anchor=(1.0, 0.02), frameon=False, ncol=1, fontsize=5.8)
panel(axB, "B", x=-0.22, y=1.04, size=11.5)

rv = pd.read_csv(os.path.join(BASE, "02_results", "reverse_MR_results_v15.csv"))
rv = rv[rv.beta.notna()].copy()
rv["lci"] = rv.beta - 1.96 * rv.se; rv["uci"] = rv.beta + 1.96 * rv.se
rv["axis"] = rv.pheno.map(AX_OF).replace({"Metabolic-liver": "Metab"})
rv["lab"] = [f"{PH_LAB.get(p, p)} → {tax_short(e)}" for p, e in zip(rv.pheno, rv.exposure)]
rv = rv.sort_values("beta").reset_index(drop=True)
markers = {"Gut": "o", "Skin": "s", "Brain": "^", "Metab": "D"}
axC = fig.add_axes([0.335, 0.055, 0.600, 0.470])
for i, r in rv.iterrows():
    c = AXC[r.axis]
    mk = markers.get(r.axis, "o")
    is_wald = str(r.method).lower().startswith("wald")
    axC.plot([r.lci, r.uci], [i, i], color=lighten(c, 0.55), lw=1.8, solid_capstyle="round", zorder=2)
    axC.scatter([r.beta], [i], s=26, marker=mk, facecolor=("white" if is_wald else c),
                edgecolor=(c if is_wald else "white"), linewidth=(0.9 if is_wald else 0.7), zorder=5)
    plab = f"{r.p:.1e}" if r.p < 0.01 else (f"{r.p:.3f}" if r.p < 0.1 else f"{r.p:.2f}")
    axC.text(0.285, i, plab, va="center", ha="left", fontsize=5.6, color=SLATE)
axC.axvline(0, color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=1)
axC.set_yticks(range(len(rv))); axC.set_yticklabels(rv.lab, fontsize=5.9)
axC.set_xlim(-0.34, 0.38); axC.set_xticks([-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3])
axC.set_xlabel("Reverse IVW or Wald estimate (SD taxon per log-odds of disease)", fontsize=6.6)
axC.set_ylim(-0.7, len(rv) - 0.3)
style_axes(axC, grid="x")
axC.tick_params(axis="y", length=0, pad=2)
h = [Line2D([0], [0], marker="o", color="none", markerfacecolor=GUT, markeredgecolor="white",
            markersize=4.8, label="IVW"),
     Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor=GUT,
            markersize=4.8, label="Wald ratio")]
axC.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.075), ncol=2, frameon=False,
           fontsize=5.2, handletextpad=0.3, columnspacing=1.0)
panel(axC, "C", x=-0.55, y=1.04, size=11.5)
save_supp(fig, "FigureS2", 180, 210)

# ================= S3: MHC sensitivity + heterogeneity =================
a = pd.read_csv(os.path.join(BASE, "02_results", "MR_primary.csv"))
b = pd.read_csv(os.path.join(BASE, "02_results", "v12", "MR_MHCexcl_v12.csv"))
m = a[["id.exposure", "pheno", "exposure", "OR"]].merge(
    b[["id.exposure", "pheno", "OR"]], on=["id.exposure", "pheno"], suffixes=("_a", "_b")).dropna()
m["la"] = np.log(m.OR_a); m["lb"] = np.log(m.OR_b); m["d"] = m.lb - m.la
hit = m.iloc[np.argmax(np.abs(m.d.values))]

fig = plt.figure(figsize=(180 / 25.4, 200 / 25.4))
axA = fig.add_axes([0.070, 0.575, 0.380, 0.345])
axB = fig.add_axes([0.550, 0.575, 0.380, 0.345])
axC = fig.add_axes([0.070, 0.060, 0.380, 0.400])
axD = fig.add_axes([0.550, 0.060, 0.380, 0.400])

axA.scatter(m.la, m.lb, s=3.5, color=GUT, alpha=0.30, lw=0, zorder=2, rasterized=True)
axA.plot([-2.5, 0.7], [-2.5, 0.7], color=MUTED, lw=0.8, ls=(0, (3, 3)), zorder=1)
glow(axA, hit.la, hit.lb, CORAL, s=80, n=2, alpha0=0.20, z=4)
axA.scatter([hit.la], [hit.lb], s=42, color=CORAL, edgecolor="white", linewidth=0.8, zorder=6)
axA.annotate("Family XIII AD3011\n→ coeliac", xy=(hit.la, hit.lb), xytext=(-2.35, 0.42),
             fontsize=5.6, color=CORAL, ha="left", va="bottom",
             arrowprops=dict(arrowstyle="-", color=CORAL, lw=0.6, shrinkA=2, shrinkB=4))
axA.set_xlim(-2.5, 0.68); axA.set_ylim(-0.68, 0.58)
axA.set_xticks([-2, -1.5, -1, -0.5, 0, 0.5]); axA.set_yticks([-0.6, -0.4, -0.2, 0, 0.2, 0.4])
axA.set_xlabel("log OR, all instruments", fontsize=6.6); axA.set_ylabel("log OR, MHC removed", fontsize=6.6)
style_axes(axA, grid="both")
panel(axA, "A", x=-0.20, y=1.04, size=11.5)

chg = m[np.abs(m.d) >= 0.1].sort_values("d")
chg["lab"] = [f"{tax_short(e)}\n→ {PH_LAB.get(p, p)}".replace("Family XIII AD3011", "Fam. XIII AD3011")
              for e, p in zip(chg.exposure, chg.pheno)]
for i, (_, r) in enumerate(chg.iterrows()):
    axB.plot([r.la, r.lb], [i, i], color="#CBD5E1", lw=2.0, solid_capstyle="round", zorder=2)
    axB.scatter([r.la], [i], s=28, facecolor="white", edgecolor=SLATE, linewidth=0.8, zorder=4)
    axB.scatter([r.lb], [i], s=32, color=CORAL, edgecolor="white", linewidth=0.7, zorder=5)
axB.axvline(0, color=MUTED, lw=0.8, ls=(0, (3, 3)), zorder=1)
axB.set_yticks(range(len(chg))); axB.set_yticklabels(chg.lab, fontsize=5.9, linespacing=1.05)
axB.set_xlim(-2.5, 0.18); axB.set_xticks([-2, -1, 0])
axB.set_xlabel("log OR", fontsize=6.6); axB.set_ylim(-0.6, len(chg) - 0.4)
style_axes(axB, grid="x")
axB.tick_params(axis="y", length=0)
h = [Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor=SLATE,
            markersize=5, label="All instruments"),
     Line2D([0], [0], marker="o", color="none", markerfacecolor=CORAL, markeredgecolor="white",
            markersize=5, label="MHC removed")]
axB.legend(handles=h, loc="lower right", bbox_to_anchor=(1.0, 0.0), frameon=False, fontsize=5.2)
panel(axB, "B", x=-0.24, y=1.04, size=11.5)

pr = pd.read_csv(os.path.join(BASE, "200_revision_round4", "S13_presso_radial_full.csv"))
q = pr.Q_p.dropna().values
axC.hist(q, bins=np.arange(0, 1.02, 0.02), density=True, color="#B9E6E0", edgecolor="white", lw=0.3, zorder=3)
axC.axhline(1, color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=2)
axC.axvline(0.05, color=CORAL, lw=1.0, ls=(0, (3, 3)), zorder=4)
axC.set_xlim(0, 1.0); axC.set_ylim(0, 4.55)
axC.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); axC.set_yticks([0, 1, 2, 3, 4])
axC.set_xlabel("Cochran Q P value", fontsize=6.6); axC.set_ylabel("Density", fontsize=6.6)
style_axes(axC, grid="y")
badge(axC, 0.22, 4.35, "529 of 3,798 pairs\n(13.9%) with Q P < 0.05", color=INK, fs=5.2, va="top")
panel(axC, "C", x=-0.20, y=1.04, size=11.5)

counts = [("Q P < 0.05", 529), ("≥ 1 MR-PRESSO", 120), ("≥ 1 radial", 478), ("Re-estimated", 119)]
for i, (lab, n) in enumerate(counts[::-1]):
    axD.plot([0, n], [i, i], color="#CBD5E1", lw=2.4, solid_capstyle="round", zorder=2)
    axD.scatter([n], [i], s=36, color=GUT, edgecolor="white", linewidth=0.8, zorder=5)
    axD.text(n + 8, i, f"{n}", va="center", ha="left", fontsize=6.0, color=INK, fontweight="bold")
axD.set_yticks(range(4)); axD.set_yticklabels([c[0] for c in counts[::-1]], fontsize=5.9, linespacing=1.05)
axD.set_xlim(0, 610); axD.set_xticks([0, 200, 400, 600])
axD.set_xlabel("Pairs (of 3,798)", fontsize=6.6); axD.set_ylim(-0.6, 3.6)
style_axes(axD, grid="x")
axD.tick_params(axis="y", length=0, pad=3)
panel(axD, "D", x=-0.22, y=1.04, size=11.5)
save_supp(fig, "FigureS3", 180, 200)

print("done")
