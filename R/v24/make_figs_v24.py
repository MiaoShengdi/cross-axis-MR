# -*- coding: utf-8 -*-
"""v23 main figures: v15 visual system, six figures, no design flowchart.
Redrawn panel-by-panel at physical size (no crop-and-scale composition).
"""
import os, sys, math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Patch
from matplotlib.colors import LinearSegmentedColormap

BASE = r"E:\学弟的专刊投稿\cross_axis_MR"
sys.path.insert(0, BASE)
import fig_style_v9 as fs
from fig_style_v9 import (INK, SLATE, MUTED, MIST, GRID, CORAL, CRIMSON, NAVY, TEAL_D,
                          GUT, SKIN, BRAIN, METAB, AXC, AX_MARKER, AX_OF, PH_LAB,
                          style_axes, panel, badge, glow, lighten, darken, cmap_from, tax_short)

OUT = os.path.join(BASE, "v23_OriginalResearch", "Figures")
os.makedirs(OUT, exist_ok=True)

AX_ORDER = ["Gut", "Skin", "Brain", "Metab"]
PH_ORDER = ["K11_IBS", "K11_IBD_STRICT", "K11_UC_STRICT2", "K11_CD_STRICT2", "K11_COELIAC",
            "L12_ATOPIC", "L12_PSORIASIS", "L12_PSORI_VULG", "L12_URTICARIA", "L12_ACNE", "L12_ROSACEANAS",
            "F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE", "G6_MIGRAINE",
            "NAFLD", "CIRRHOSIS_BROAD", "T2D", "E4_OBESITY"]
PH_SHORT = dict(PH_LAB)
PH_SHORT.update({"L12_ATOPIC": "Atopic", "L12_PSORIASIS": "Psoriasis", "L12_PSORI_VULG": "Psor. vulg.",
                 "L12_URTICARIA": "Urticaria", "L12_ACNE": "Acne", "L12_ROSACEANAS": "Rosacea",
                 "F5_DEPRESSIO": "Depression", "KRA_PSY_ANXIETY_EXMORE": "Anxiety",
                 "NAFLD": "NAFLD", "CIRRHOSIS_BROAD": "Cirrhosis", "T2D": "T2D", "E4_OBESITY": "Obesity",
                 "K11_IBS": "IBS", "K11_IBD_STRICT": "IBD", "K11_UC_STRICT2": "UC",
                 "K11_CD_STRICT2": "CD", "K11_COELIAC": "Coeliac", "G6_MIGRAINE": "Migraine"})

TEAL = "#0E7490"
TEAL_L = "#67C3CE"
CM_HM = cmap_from(["#FFFFFF", "#E7F5F6", "#B7E3E7", "#4FB3BE", "#0E7490", "#0B4F6C"])
plt.rcParams.update({"axes.facecolor": "none", "savefig.facecolor": "white", "figure.facecolor": "white"})


def save(fig, name):
    png = os.path.join(OUT, name + ".png")
    fig.savefig(png, dpi=300, facecolor="white")
    fig.savefig(os.path.join(OUT, name + ".pdf"), facecolor="white", format="pdf")
    plt.close(fig)
    print("saved", png)


def mm(x):
    return x / 25.4


SHORT = [("unknowngenus", "Unk. gen."), ("unknownfamily", "Unk. fam."),
         ("FamilyXIIIAD3011group", "Fam. XIII AD3011"), ("FamilyXIII", "Fam. XIII"),
         ("Ruminococcusgauvreauiigroup", "R. gauvreauii"), ("Ruminococcus gauvreauii group", "R. gauvreauii"),
         ("Ruminococcustorquesgroup", "R. torques"), ("Ruminococcus torques group", "R. torques"),
         ("LachnospiraceaeNC2004group", "Lachno. NC2004"), ("Eubacteriumfissicatenagroup", "Eub. fissi."),
         ("Eubacterium fissicatena group", "Eub. fissi."), ("CandidatusSoleaferrea", "Cand. Solea."),
         ("MollicutesRF9", "Molli. RF9"), ("RuminococcaceaeUCG010", "R.UCG010"),
         ("RuminococcaceaeUCG011", "R.UCG011"), ("RuminococcaceaeUCG013", "R.UCG013"),
         ("Veillonellaceae", "Veillonell."), ("Negativicutes", "Negativic."),
         ("Selenomonadales", "Selenom."), ("Enterobacteriaceae", "Enterobact."),
         ("Enterobacteriales", "Enterobactales"), ("Butyricimonas", "Butyricim."),
         ("Ruminococcaceae", "Ruminococc.")]


def st(x):
    s = str(x).lstrip(".")
    for a, b in SHORT:
        s = s.replace(a, b)
    s = tax_short(s) if len(s) > 22 else s
    return s


def dumbbell_axis(ax, y, orv, lo, hi, color, marker="o", size=18):
    ax.plot([lo, hi], [y, y], color=color, lw=1.1, solid_capstyle="round", zorder=3, alpha=0.9)
    ax.scatter([orv], [y], s=size, color=color, edgecolor="white", linewidth=0.5, zorder=4, marker=marker)


# ---------------- data ----------------
pr = pd.read_csv(os.path.join(BASE, "02_results", "MR_primary.csv"))
pw = pd.read_csv(os.path.join(BASE, "02_results", "Table28_power.csv"))
rob = pd.read_csv(os.path.join(BASE, "02_results", "Table5_robustness.csv"))
qq = pd.read_csv(os.path.join(BASE, "02_results", "qq_data.csv"))
tostb = pd.read_csv(os.path.join(BASE, "02_results", "v12", "Table29b_tost_summary.csv"))
toste = pd.read_csv(os.path.join(BASE, "02_results", "v12", "Table29c_tost_by_endpoint.csv"))
dsets = pd.read_csv(os.path.join(BASE, "200_revision_round10", "D_sets_v22_R.csv"))
MZ = pd.read_csv(os.path.join(BASE, "02_results", "matrix_Z.csv")).set_index("id.exposure")
MZ.columns = [c for c in MZ.columns]
coloc = pd.read_csv(os.path.join(BASE, "02_results", "Table4_coloc.csv"))
sens = pd.read_csv(os.path.join(BASE, "02_results", "Table7_coloc_sensitivity.csv"))
loo = pd.read_csv(os.path.join(BASE, "200_revision_round9", "leave_one_out_D.csv"))
rev = pd.read_csv(os.path.join(BASE, "02_results", "reverse_MR_results_v15.csv"))
nullD = pd.read_csv(os.path.join(BASE, "200_revision_round9", "axis_null_seed20261209.csv"))["D_null"].values

pr["axis"] = pr.pheno.map(AX_OF)
pr["nsnp"] = pr["nsnp"].astype(int)
pr["ph"] = pr.pheno.map(PH_SHORT)
pr["tax"] = pr.exposure.map(tax_short)
pr["or_lci"] = pr["OR_lci"]
pr["or_uci"] = pr["OR_uci"]
NOM = pr[pr.pval < 0.01].copy().sort_values("pval")

# =====================================================================
# Figure 1
# =+
W, H = mm(180), mm(158)
fig = plt.figure(figsize=(W, H))

axA = fig.add_axes([0.062, 0.600, 0.185, 0.330])
obs = [172, 24, 3]
exp = [189.9, 38.0, 3.8]
xs = np.arange(3)
axA.bar(xs, exp, width=0.56, facecolor="white", edgecolor="#94A3B8", lw=0.8,
        hatch="////", zorder=2, label="Expected")
axA.bar(xs, obs, width=0.56, facecolor=[TEAL, "#1189A0", "#19A2B0"], edgecolor="white", lw=0.8,
        zorder=3, label="Observed")
for x, (o, e) in enumerate(zip(obs, exp)):
    axA.text(x - 0.13, max(o, e) * 1.22, f"{e:g}", ha="right", va="bottom", fontsize=5.8, color=MUTED)
    axA.text(x + 0.13, max(o, e) * 1.22, f"{o:g}", ha="left", va="bottom", fontsize=6.4,
             color=INK, fontweight="bold")
axA.set_yscale("log")
axA.set_ylim(1, 2600)
axA.set_xticks(xs)
axA.set_xticklabels(["$P<0.05$", "$P<0.01$", "$P<0.001$"], fontsize=6.6)
axA.set_yticks([1, 10, 100])
axA.set_ylabel("Pairs (log scale)", fontsize=7.6)
axA.set_xlim(-0.55, 2.55)
style_axes(axA, grid="y")
axA.legend(loc="upper right", frameon=False, fontsize=6.0, handlelength=1.0,
           handleheight=0.9, borderpad=0.1, labelspacing=0.25, handletextpad=0.4)
panel(axA, "A", x=-0.245, y=1.075)

axB = fig.add_axes([0.292, 0.600, 0.215, 0.330])
o = -np.log10(qq["obs"].values)
e = -np.log10(qq["exp"].values)
lo = qq["clower"].values
hi = qq["cupper"].values
axB.fill_between(e[np.argsort(e)], np.sort(lo), np.sort(hi), color="#DDF1F2", alpha=0.75, lw=0, zorder=1)
axB.plot([0, 4.2], [0, 4.2], color=MUTED, lw=0.9, ls=(0, (4, 3)), zorder=2)
axB.plot(np.sort(e), np.sort(o), color=TEAL, lw=1.3, zorder=4, solid_joinstyle="round")
axB.set_xlim(0, 4.2); axB.set_ylim(0, 4.7)
axB.set_xticks([0, 1, 2, 3, 4]); axB.set_yticks([0, 1, 2, 3, 4])
axB.set_xlabel("Expected $-\log_{10}P$", fontsize=7.6); axB.set_ylabel("Observed $-\log_{10}P$", fontsize=7.6)
style_axes(axB, grid="both")
badge(axB, 0.07, 1.28, "$\\lambda_{GC}$ = 0.737", fs=6.4, weight="bold")
badge(axB, 2.00, 0.52, "3,798 pairs", fs=6.0, color=MUTED)
panel(axB, "B", x=-0.235, y=1.075)

# --- C mdes forest (24 nominal) ---
axC = fig.add_axes([0.590, 0.085, 0.310, 0.845])
m24 = pw.merge(NOM[["exposure", "pheno", "pval"]], on=["exposure", "pheno"], how="inner").copy()
m24["lab"] = m24.exposure.map(st) + " | " + m24.pheno.map(lambda p: PH_SHORT[p])
m24["axr"] = m24.axis.map({"Gut": 0, "Skin": 1, "Brain": 2, "Metab": 3})
m24 = m24.sort_values(["axr", "mdes80"], ascending=[True, False]).reset_index(drop=True)
ys = np.arange(len(m24))[::-1]
for yv, (_, r) in zip(ys, m24.iterrows()):
    c = AXC[r.axis]
    axC.plot([1.0, r.mdes80], [yv, yv], color=c, lw=1.0, alpha=0.55, solid_capstyle="round", zorder=3)
    axC.scatter([r.mdes80], [yv], s=18, color=c, edgecolor="white", lw=0.45, zorder=4, marker=AX_MARKER[r.axis])
axC.axvline(1.157, color=INK, lw=0.75, ls=(0, (3, 2)), zorder=2)
axC.set_xlim(0.98, 2.02)
axC.set_ylim(-0.9, len(m24) - 0.1)
axC.set_yticks(ys)
axC.set_yticklabels(m24.lab.values, fontsize=5.5)
axC.tick_params(axis="y", pad=1.2, length=2)
axC.set_xlabel("Minimum detectable OR (80% power)", fontsize=7.6)
axC.set_xticks([1.0, 1.25, 1.5, 1.75, 2.0])
axC.set_xticklabels(["1.0", "1.25", "1.5", "1.75", "2.0"])
style_axes(axC, grid="x")
axC.text(1.175, len(m24) - 0.75, "median 1.16", fontsize=6.0, color=INK, ha="left", va="top")
handles = [Line2D([0], [0], marker=AX_MARKER[a], color="none", markerfacecolor=AXC[a],
                  markeredgecolor="white", markersize=4.0, label=a) for a in AX_ORDER]
fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.735, 0.006), ncol=4,
           frameon=False, fontsize=6.4, handletextpad=0.3, columnspacing=1.4)
panel(axC, "C", x=-0.125, y=1.020)

# --- D F distribution ---
axD = fig.add_axes([0.062, 0.085, 0.452, 0.395])
fmean = rob["F_mean"].values
bins = np.arange(13, 31, 1)
axD.hist(np.clip(fmean, 13.001, 29.999), bins=bins, color="#BFE3E7", edgecolor="white", lw=0.5, zorder=3)
axD.axvline(10, color=CRIMSON, lw=1.0, ls=(0, (4, 2)), zorder=5)
axD.set_xlim(9.0, 31.0)
axD.set_ylim(0, 2220)
axD.text(10.25, 70, "F = 10", color=CRIMSON, fontsize=6.2, rotation=90, va="bottom", ha="left")
med = np.median(fmean)
axD.axvline(med, color=INK, lw=0.9, ls=(0, (3, 2)), zorder=5)
axD.text(med + 0.35, 2160, f"median {med:.1f}", fontsize=6.6, fontweight="bold", va="top")
axD.text(med + 0.35, 1880, "no pair below 10", fontsize=6.0, color=MUTED, va="top")
n_hi = int((fmean >= 30).sum())
if n_hi:
    axD.text(30.8, 300, f"$\geq$30: {n_hi}", fontsize=5.8, color=MUTED, ha="right", rotation=90, va="bottom")
axD.set_xlabel("Mean F statistic per pair", fontsize=7.6)
axD.set_ylabel("Pairs", fontsize=7.6, labelpad=1.5)
axD.set_xticks([10, 15, 20, 25, 30])
style_axes(axD, grid="y")
panel(axD, "D", x=-0.115, y=1.075)
save(fig, "Figure1")

fig = plt.figure(figsize=(mm(180), mm(168)))
axA = fig.add_axes([0.055, 0.560, 0.205, 0.375])
bv = pr.b.values
yv = -np.log10(pr.pval.values)
axA.hexbin(np.clip(bv, -0.45, 0.45), yv, gridsize=(40, 38), extent=(-0.45, 0.45, 0, 4.3),
           cmap=cmap_from(["#FFFFFF", "#EAF6F7", "#C9E9ED"]), mincnt=1, linewidths=0,
           alpha=0.8, zorder=1)
axA.scatter(bv, yv, s=1.8, c="#8FA3B8", alpha=0.18, lw=0, zorder=2, rasterized=True)
axA.axvline(0, color=MUTED, lw=0.8, ls=(0, (3, 3)), zorder=1)
bonf = -np.log10(0.05 / len(pr))
axA.axhline(bonf, color=INK, lw=0.9, ls=(0, (4, 3)), zorder=4)
axA.text(-0.42, 4.26, "Bonferroni $P=1.3\\times10^{-5}$", ha="left", va="bottom", fontsize=5.2,
         color=INK)
for _, r in NOM.iterrows():
    glow(axA, r.b, -np.log10(r.pval), CRIMSON, s=70, n=2, alpha0=0.15, z=3)
axA.scatter(NOM.b, -np.log10(NOM.pval), s=22, color=CRIMSON, edgecolor="white", lw=0.5, zorder=6)
top = pr.nsmallest(2, "pval")
axA.scatter(top.b, -np.log10(top.pval), s=68, marker="*", color=CORAL, edgecolor=INK, lw=0.45, zorder=8)
axA.set_xlim(-0.45, 0.45); axA.set_ylim(0, 4.55)
axA.set_xticks([-0.4, -0.2, 0, 0.2, 0.4]); axA.set_yticks([0, 1, 2, 3, 4])
axA.set_xlabel("log OR per SD", fontsize=7.4); axA.set_ylabel("$-\\log_{10}P$", fontsize=7.4)
style_axes(axA, grid="y")
axA.legend(handles=[Line2D([0], [0], marker="o", color="none", markerfacecolor=CRIMSON,
                            markeredgecolor="white", markersize=3.8, label="$P<0.01$ (24)"),
                    Line2D([0], [0], marker="*", color="none", markerfacecolor=CORAL,
                            markeredgecolor=INK, markersize=6.0, label="smallest $P$")],
           loc="lower right", frameon=False, fontsize=5.6, handletextpad=0.2, borderpad=0.0,
           labelspacing=0.15)
panel(axA, "A", x=-0.285, y=1.055)

# --- B TOST ---
axC = fig.add_axes([0.350, 0.560, 0.170, 0.375])
margins = [1.10, 1.15, 1.20]
shares = []
for m in margins:
    row = tostb[np.isclose(tostb.margin, m)]
    shares.append(float(row.share_equiv.values[0]) * 100 if len(row) else np.nan)
cols = ["#CFE9EC", "#8ACBD3", TEAL]
rng = np.random.default_rng(7)
for i, (m, s) in enumerate(zip(margins, shares)):
    axC.bar(i, s, width=0.62, color=cols[i], edgecolor="white", lw=0.7, zorder=3)
    sub = toste[np.isclose(toste.margin, m)]
    vals = sub.share_equiv.values * 100
    axC.scatter(i + rng.uniform(-0.11, 0.11, len(vals)), vals, s=7, color="#334155", alpha=0.45, lw=0, zorder=5)
    axC.plot([i - 0.24, i + 0.24], [np.median(vals)] * 2, color=INK, lw=1.2, zorder=6, solid_capstyle="butt")
    axC.text(i, s - 4.2, f"{s:.1f}%", ha="center", va="top", fontsize=6.4, fontweight="bold",
             color="white" if s > 45 else INK, zorder=7)
axC.set_xticks(range(3))
axC.set_xticklabels(["1.10", "1.15", "1.20"], fontsize=6.6)
axC.set_xlabel("Equivalence margin (OR)", fontsize=7.2)
axC.set_ylabel("Equivalent endpoints (%)", fontsize=7.2)
axC.set_ylim(0, 66)
axC.set_xlim(-0.6, 2.6)
style_axes(axC, grid="y")
panel(axC, "B", x=-0.240, y=1.055)

# --- C forest 24 ---
axB = fig.add_axes([0.700, 0.075, 0.255, 0.885])
m24 = NOM.merge(pw[["exposure", "pheno", "mdes80"]], on=["exposure", "pheno"], how="left")
m24["axr"] = m24.axis.map({"Gut": 0, "Skin": 1, "Brain": 2, "Metab": 3})
m24 = m24.sort_values(["axr", "OR"]).reset_index(drop=True)
ys = np.arange(len(m24))[::-1] + 1
for yv2, (_, r) in zip(ys, m24.iterrows()):
    c = AXC[r.axis]
    axB.plot([r.or_lci, r.or_uci], [yv2, yv2], color=c, lw=1.0, alpha=0.9, solid_capstyle="round", zorder=3)
    axB.scatter([r.OR], [yv2], s=16, color=c, edgecolor="white", lw=0.45, zorder=4, marker=AX_MARKER[r.axis])
axB.axvline(1.0, color=INK, lw=0.8, ls=(0, (3, 3)), zorder=2)
axB.set_xscale("log")
axB.set_xlim(0.33, 2.15)
axB.set_ylim(0.2, len(m24) + 1.3)
axB.set_yticks(ys)
axB.set_yticklabels([f"{t} | {p}" for t, p in zip(m24.exposure.map(st), m24.ph)], fontsize=5.6)
axB.tick_params(axis="y", pad=1.5, length=2)
for tick, (_, r) in zip(axB.get_yticklabels(), m24.iterrows()):
    tick.set_color(AXC[r.axis])
axB.set_xticks([0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0])
axB.set_xticklabels(["0.4", "0.6", "0.8", "1.0", "1.25", "1.5", "2.0"])
axB.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
axB.set_xlabel("OR (95% CI), IVW", fontsize=7.4)
style_axes(axB, grid="x")
for xv in [0.4, 0.6, 0.8, 1.25, 1.5, 2.0]:
    axB.axvline(xv, color=GRID, lw=0.55, zorder=0)
panel(axB, "C", x=-0.055, y=0.985)

# --- D instrument count ---
axD = fig.add_axes([0.055, 0.080, 0.390, 0.395])
ns = pr.nsnp.values
bins = np.arange(3.0, 25.0, 1.5)
axD.hist(np.clip(ns, 3.0, 24.4), bins=bins, color="#CFE9EC", edgecolor="white", lw=0.5, zorder=3)
axD.axvspan(2.5, 9.5, color="#FDE8D8", alpha=0.62, zorder=1, lw=0)
axD.axvline(9.5, color=CORAL, lw=1.0, ls=(0, (4, 2)), zorder=5)
n_low = int((ns < 10).sum())
share_low = n_low / len(ns) * 100
axD.text(12.2, 1075, f"{share_low:.1f}% used <10", fontsize=5.8, fontweight="bold",
         color=CORAL, va="top")

axD.axvline(11, color=INK, lw=0.9, ls=(0, (3, 2)), zorder=5)
axD.text(11.7, 520, "median 11", fontsize=6.2, fontweight="bold", va="bottom")
axD.set_xlabel("Instruments per pair", fontsize=7.4)
axD.set_ylabel("Pairs", fontsize=7.4, labelpad=1.5)
axD.set_xlim(2.5, 23.5)
axD.set_ylim(0, 1120)
axD.set_xticks([5, 10, 15, 20])
style_axes(axD, grid="y")
panel(axD, "D", x=-0.135, y=1.055)

save(fig, "Figure2")



# =====================================================================
# =====================================================================
# Figure 3  axis structure
# =====================================================================
fig = plt.figure(figsize=(mm(180), mm(118)))
R = MZ.corr(method="spearman")
block = {}
for a in AX_ORDER:
    pa = [p for p in PH_ORDER if AX_OF[p] == a]
    for b in AX_ORDER:
        pb = [p for p in PH_ORDER if AX_OF[p] == b]
        sub = R.loc[pa, pb].values
        if a == b:
            vals = sub[~np.eye(len(pa), dtype=bool)]
        else:
            vals = sub.ravel()
        block[(a, b)] = float(np.mean(vals))
M = np.array([[block[(a, b)] for b in AX_ORDER] for a in AX_ORDER])

axA = fig.add_axes([0.075, 0.150, 0.245, 0.700])
im = axA.imshow(M, cmap=CM_HM, vmin=0, vmax=0.55, aspect="auto")
for i in range(4):
    for j in range(4):
        v = M[i, j]
        axA.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.4,
                 color="white" if v > 0.34 else INK, fontweight="bold")
axA.set_xticks(range(4)); axA.set_yticks(range(4))
axA.set_xticklabels(AX_ORDER, fontsize=6.8, rotation=0)
axA.set_yticklabels(AX_ORDER, fontsize=6.8)
for i, a in enumerate(AX_ORDER):
    axA.add_patch(Rectangle((i - 0.5, -0.58), 1.0, 0.13, color=AXC[a], clip_on=False, lw=0))
    axA.add_patch(Rectangle((-0.62, i - 0.5), 0.13, 1.0, color=AXC[a], clip_on=False, lw=0))
axA.set_xlim(-0.5, 3.5); axA.set_ylim(3.5, -0.5)
for s in axA.spines.values():
    s.set_visible(False)
axA.tick_params(length=0, pad=3)
caxA = fig.add_axes([0.082, 0.060, 0.140, 0.012])
cb = fig.colorbar(im, cax=caxA, orientation="horizontal")
cb.set_label("mean Spearman $r$", fontsize=6.0, labelpad=1.2)
cb.ax.tick_params(labelsize=6.0, length=2, width=0.6, pad=1.5)
cb.outline.set_linewidth(0.5)
panel(axA, "A", x=-0.26, y=1.12, size=13)

# --- B null ---
axB = fig.add_axes([0.385, 0.180, 0.265, 0.670])
axB.hist(nullD, bins=40, color="#D6ECEE", edgecolor="white", lw=0.4, zorder=3)
dobs = 0.093494
axB.axvline(dobs, color=CRIMSON, lw=1.2, zorder=5)
p_perm = (1 + np.sum(nullD >= dobs)) / (1 + len(nullD))
axB.text(0.0895, 700, "observed\nD = 0.094", ha="right", va="top", fontsize=6.6, color=CRIMSON,
         fontweight="bold", zorder=10)
axB.text(0.018, 545, f"P = {p_perm:.4f}", fontsize=7.0, fontweight="bold", va="top")
axB.text(0.018, 492, "10,000 permutations", fontsize=6.0, color=MUTED, va="top")
axB.set_xlabel("D under axis-label permutation")
axB.set_ylabel("Density")
axB.set_xlim(0, 0.12)
style_axes(axB, grid="y")
panel(axB, "B", x=-0.17, y=1.06)

# --- C shared axis and shared spectrum ---
axC = fig.add_axes([0.700, 0.150, 0.285, 0.700])
dup = [("K11_IBD_STRICT", "K11_UC_STRICT2"), ("K11_IBD_STRICT", "K11_CD_STRICT2"),
       ("K11_UC_STRICT2", "K11_CD_STRICT2"), ("L12_PSORIASIS", "L12_PSORI_VULG"),
       ("F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE"), ("T2D", "E4_OBESITY"),
       ("NAFLD", "CIRRHOSIS_BROAD")]
dup_set = set()
for a, b in dup:
    dup_set.add(frozenset((a, b)))
both, axis_only, cross = [], [], []
for i, p in enumerate(PH_ORDER):
    for j in range(i + 1, len(PH_ORDER)):
        q = PH_ORDER[j]
        v = float(R.loc[p, q])
        if AX_OF[p] == AX_OF[q]:
            if frozenset((p, q)) in dup_set:
                both.append(v)
            else:
                axis_only.append(v)
        else:
            cross.append(v)
groups = [("Axis + spectrum\n(n = 7)", both, "#0B4F6C"),
          ("Axis only\n(n = 27)", axis_only, "#4FB3BE"),
          ("Neither\n(n = 119)", cross, "#94A3B8")]
rng = np.random.default_rng(7)
for gi, (lab, vals, col) in enumerate(groups):
    axC.scatter(gi + rng.uniform(-0.22, 0.22, len(vals)), vals, s=13, color=col, alpha=0.55, lw=0, zorder=3)
    axC.plot([gi - 0.28, gi + 0.28], [np.median(vals)] * 2, color=INK, lw=1.5, zorder=6)
    axC.text(gi, 1.00, f"{np.median(vals):.2f}", ha="center", va="bottom", fontsize=6.4,
             color=col, fontweight="bold")
axC.set_xticks(range(3))
axC.set_xticklabels([g[0] for g in groups], fontsize=6.8)
axC.set_ylabel("Pairwise Spearman $r$")
axC.set_xlim(-0.55, 2.55)
axC.set_ylim(-0.35, 1.12)
axC.axhline(0, color=GRID, lw=0.8, zorder=1)
style_axes(axC, grid="y")
panel(axC, "C", x=-0.135, y=1.06)
save(fig, "Figure3")

# =====================================================================
# Figure 4  dependence structure and matrix-wide heterogeneity
# =====================================================================
fig = plt.figure(figsize=(mm(180), mm(142)))

# --- A 18 x 18 correlation ---
axA = fig.add_axes([0.135, 0.205, 0.335, 0.715])
Rm = R.iloc[[PH_ORDER.index(p) for p in PH_ORDER], [PH_ORDER.index(p) for p in PH_ORDER]].values
imA = axA.imshow(Rm, cmap=CM_HM, vmin=-0.2, vmax=0.55, aspect="auto", interpolation="nearest")
for b in [4.5, 10.5, 13.5]:
    axA.axhline(b, color="white", lw=1.2, zorder=3)
    axA.axvline(b, color="white", lw=1.2, zorder=3)
axA.set_xticks(range(len(PH_ORDER))); axA.set_yticks(range(len(PH_ORDER)))
axA.set_xticklabels([PH_SHORT[p] for p in PH_ORDER], rotation=90, fontsize=5.8)
axA.set_yticklabels([PH_SHORT[p] for p in PH_ORDER], fontsize=5.8)
for a in AX_ORDER:
    idx = [i for i, p in enumerate(PH_ORDER) if AX_OF[p] == a]
    axA.add_patch(Rectangle((min(idx) - 0.5, -0.58), len(idx), 0.13, color=AXC[a], clip_on=False, lw=0))
    axA.add_patch(Rectangle((-0.62, min(idx) - 0.5), 0.13, len(idx), color=AXC[a], clip_on=False, lw=0))
axA.set_xlim(-0.5, len(PH_ORDER) - 0.5); axA.set_ylim(len(PH_ORDER) - 0.5, -0.5)
for s in axA.spines.values():
    s.set_visible(False)
axA.tick_params(length=0, pad=2.0)
caxA = fig.add_axes([0.140, 0.048, 0.150, 0.012])
cbA = fig.colorbar(imA, cax=caxA, orientation="horizontal")
cbA.set_label("Spearman $r$", fontsize=5.8, labelpad=1.2)
cbA.ax.tick_params(labelsize=5.4, length=2, width=0.6, pad=1.2)
cbA.outline.set_linewidth(0.5)
panel(axA, "A", x=-0.115, y=1.035, size=13)

# --- B variance decomposition ---
axB = fig.add_axes([0.590, 0.635, 0.280, 0.290])
mods = [("Axis only", 0.0809, "#0B7F8C"), ("Spectrum only", 0.4000, "#2563EB"),
        ("Axis + spectrum", 0.4008, "#6D28D9")]
ys = np.arange(len(mods))[::-1]
for yv, (lab, v, c) in zip(ys, mods):
    axB.barh(yv, v, height=0.42, color=c, alpha=0.85, edgecolor="white", lw=0.7, zorder=3)
    axB.text(v + 0.012, yv, f"{v:.3f}", va="center", ha="left", fontsize=6.8, fontweight="bold", color=INK)
axB.set_yticks(ys)
axB.set_yticklabels([m[0] for m in mods], fontsize=6.6)
axB.set_xlim(0, 0.52)
axB.set_ylim(-0.55, len(mods) - 0.45)
axB.set_xticks([0, 0.2, 0.4])
axB.set_xlabel("$R^2$ of pair correlation", fontsize=7.4)
style_axes(axB, grid="x")
axB.text(0.002, 2.66, "axis term $P$ = 0.66 after spectrum adjustment", fontsize=5.6, color=MUTED, va="top")
panel(axB, "B", x=-0.200, y=1.075)

# --- C Q density ---
axC = fig.add_axes([0.590, 0.125, 0.280, 0.330])
qp = pr["Q_p_ivw"].values
axC.hist(qp, bins=np.arange(0, 1.01, 0.02), color="#BFE3E7", edgecolor="white", lw=0.4, density=True, zorder=3)
axC.axhline(1.0, color=INK, lw=0.9, ls=(0, (4, 3)), zorder=4)
axC.axvline(0.05, color=CRIMSON, lw=1.1, ls=(0, (4, 2)), zorder=5)
axC.text(0.075, 3.95, "529 of 3,798\n(13.9%) $Q$ $P<0.05$", fontsize=6.2, fontweight="bold", va="top", ha="left")
axC.text(0.075, 2.75, "flat under the null", fontsize=5.8, color=MUTED, va="top")
axC.set_xlabel("Cochran $Q$ $P$ value", fontsize=7.2)
axC.set_ylabel("Density", fontsize=7.2, labelpad=1.5)
axC.set_xlim(0, 1.0); axC.set_ylim(0, 4.3)
axC.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
style_axes(axC, grid="y")
panel(axC, "C", x=-0.200, y=1.060)
save(fig, "Figure4")

# =====================================================================
# Figure 5  heterogeneity and MHC
# =====================================================================
fig = plt.figure(figsize=(mm(180), mm(152)))
axA = fig.add_axes([0.235, 0.590, 0.700, 0.320])
items = [("Q $P<0.05$", 529, TEAL), ("MR-PRESSO", 120, "#1189A0"), ("Radial", 478, "#0E7490"),
         ("Re-estimated", 119, "#4FB3BE")]
ys = np.arange(len(items))[::-1]
for yv, (lab, v, c) in zip(ys, items):
    axA.plot([0, v], [yv, yv], color="#DCE7EF", lw=5.5, solid_capstyle="round", zorder=2)
    axA.scatter([v], [yv], s=46, color=c, edgecolor="white", lw=0.7, zorder=4)
    axA.text(v + 12, yv, f"{v}", va="center", ha="left", fontsize=7.4, fontweight="bold", color=INK)
axA.set_yticks(ys)
axA.set_yticklabels([i[0] for i in items], fontsize=7.0)
axA.set_xlim(0, 660)
axA.set_ylim(-0.55, len(items) - 0.45)
axA.set_xticks([0, 200, 400, 600])
axA.set_xlabel("Pairs flagged (of 3,798)", fontsize=7.4)
style_axes(axA, grid="x")
panel(axA, "A", x=-0.010, y=1.040)

axB = fig.add_axes([0.075, 0.080, 0.275, 0.395])
qd = (pr["Q_ivw"] / pr["Q_df_ivw"]).values
qd = qd[np.isfinite(qd)]
bins = np.concatenate([np.arange(0.05, 1.0, 0.04), np.arange(1.0, 6, 0.15), np.arange(6, 40, 1.2)])
axB.hist(np.clip(qd, 0.05, 39), bins=bins, color="#9EC9E8", edgecolor="white", lw=0.35, zorder=3)
axB.hist(np.clip(qd[qd > 1], 0.05, 39), bins=bins, color="#1D4ED8", edgecolor="white", lw=0.3,
         hatch="////", zorder=4)
axB.set_xscale("log")
axB.axvline(1.0, color=INK, lw=1.0, ls=(0, (4, 2)), zorder=5)
axB.set_xlabel("$Q$ / df", fontsize=7.4); axB.set_ylabel("Pairs", fontsize=7.4, labelpad=1.5)
axB.set_xlim(0.06, 40)
axB.set_ylim(0, 560)
axB.set_xticks([0.1, 0.25, 0.5, 1, 2, 5, 10, 20])
axB.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "5", "10", "20"])
axB.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
style_axes(axB, grid="y")
axB.text(0.068, 520, "2,208 pairs (58.1%)\nexceed df", fontsize=5.9, color=INK, va="top")
leg = [Patch(facecolor="#9EC9E8", edgecolor="white", label="Q $\\leq$ df"),
       Patch(facecolor="#1D4ED8", edgecolor="white", hatch="////", label="Q > df")]
axB.legend(handles=leg, loc="upper right", frameon=False, fontsize=5.8, handlelength=1.1,
           handleheight=0.9, borderpad=0.1, labelspacing=0.2, handletextpad=0.35)
panel(axB, "B", x=-0.185, y=1.06)

axC = fig.add_axes([0.465, 0.095, 0.165, 0.330])
axC.barh([1, 0], [206, 172], height=0.44, color=["#BFD7EC", "#F6C6A8"],
         edgecolor=["#2563EB", CORAL], lw=0.9, hatch=["", "////"], zorder=3)
axC.text(214, 1, "206", va="center", fontsize=6.6, fontweight="bold")
axC.text(180, 0, "172", va="center", fontsize=6.6, fontweight="bold")
axC.set_yticks([1, 0])
axC.set_yticklabels(["Fixed", "Q-infl."], fontsize=6.2)
axC.set_xlim(0, 320)
axC.set_ylim(-0.55, 1.55)
axC.set_xlabel("Pairs, nominal $P<0.05$", fontsize=6.8)
axC.set_xticks([0, 100, 200, 300])
style_axes(axC, grid="x")
axC.text(4, 1.42, "FDR < 0.05 in both: 0", fontsize=5.6, color=CRIMSON)
panel(axC, "C", x=-0.20, y=1.06)

axD = fig.add_axes([0.735, 0.075, 0.240, 0.395])
pairs_mhc = [("Fam. XIII\nCoeliac", "FamilyXIIIAD3011group", "K11_COELIAC", 0.01929),
             ("Oscillib.\nCoeliac", "Oscillibacter", "K11_COELIAC", -0.05233),
             ("Dorea\nCoeliac", "Dorea", "K11_COELIAC", 0.04576),
             ("Fam. XIII\nP. vulg.", "FamilyXIIIAD3011group", "L12_PSORI_VULG", -0.01129)]
vals, labels = [], []
for lab, tax, ph, b_m in pairs_mhc:
    r = pr[(pr.exposure.str.strip(".") == tax) & (pr.pheno == ph)]
    b_all = float(r.b.values[0]) if len(r) else np.nan
    vals.append(b_m - b_all)
    labels.append(lab)
xs = np.arange(len(vals))
for x, v in zip(xs, vals):
    c = "#0B7F8C" if v > 0 else "#94A3B8"
    axD.plot([x, x], [0, v], color=c, lw=1.6, solid_capstyle="butt", zorder=3)
    axD.scatter([x], [v], s=42, color=c, edgecolor="white", lw=0.6, zorder=5)
    axD.text(x + 0.10, v + (0.02 if v > 0 else -0.04), f"{v:+.2f}", ha="left",
             va="bottom" if v > 0 else "top", fontsize=6.4, fontweight="bold", color=INK)
axD.axhline(0, color=INK, lw=0.9, zorder=2)
axD.set_xticks(xs)
axD.set_xticklabels(labels, fontsize=4.9)
axD.set_xlim(-0.65, len(vals) - 0.15)
axD.set_ylim(-0.55, 2.75)
axD.set_yticks([0, 0.5, 1.0, 1.5, 2.0, 2.5])
axD.set_ylabel("$\\Delta$ log OR, MHC removed", fontsize=7.0, labelpad=1.5)
axD.text(-0.55, 2.62, "largest: OR 0.099 $\\rightarrow$ 1.019", fontsize=5.6, color=MUTED, va="top")
style_axes(axD, grid="y")
panel(axD, "D", x=-0.215, y=1.06)
save(fig, "Figure5")



# =====================================================================
# Figure 6  reverse and influence
# =====================================================================
fig = plt.figure(figsize=(mm(180), mm(170)))
axA = fig.add_axes([0.055, 0.070, 0.190, 0.865])
rv = rev.copy()
rv["axis"] = rv.pheno.map(AX_OF)
rv["lab"] = rv.exposure.map(st) + " | " + rv.pheno.map(PH_SHORT)
rv["axr"] = rv.axis.map({"Gut": 0, "Skin": 1, "Brain": 2, "Metab": 3})
rv = rv.sort_values(["axr", "beta"]).reset_index(drop=True)
ys = np.arange(len(rv))[::-1] + 0.5
for yv, (_, r) in zip(ys, rv.iterrows()):
    c = AXC[r.axis]
    lo = r.beta - 1.96 * r.se; hi = r.beta + 1.96 * r.se
    axA.plot([lo, hi], [yv, yv], color=c, lw=0.95, alpha=0.9, solid_capstyle="round", zorder=3)
    axA.scatter([r.beta], [yv], s=14, color=c, edgecolor="white", lw=0.4, zorder=4, marker=AX_MARKER[r.axis])
axA.axvline(0, color=INK, lw=0.9, ls=(0, (3, 3)), zorder=2)
axA.set_yticks(ys); axA.set_yticklabels(rv.lab.values, fontsize=5.2)
axA.yaxis.tick_right()
axA.tick_params(axis="y", pad=2.0, length=1.8)
for tick, (_, r) in zip(axA.get_yticklabels(), rv.iterrows()):
    tick.set_color(AXC[r.axis])
axA.set_ylim(0, len(rv) + 0.4)
axA.set_xlim(-0.42, 0.34)
axA.set_xticks([-0.4, -0.2, 0, 0.2])
axA.set_xlabel("Reverse $\\beta$ (95% CI)", fontsize=7.2)
style_axes(axA, grid="x", spines=("left", "bottom"))
axA.text(-0.41, len(rv) + 0.05, "all reverse $P \\geq$ 0.053", fontsize=5.8, color=MUTED, va="bottom")
panel(axA, "A", x=-0.245, y=1.025)

axB = fig.add_axes([0.655, 0.570, 0.330, 0.380])
lt = loo[loo.analysis.str.startswith("leave_taxon")].copy()
lt["tax"] = lt.label.str.replace("class.", "", regex=False).str.replace("order.", "", regex=False) \
    .str.replace("family.", "", regex=False).str.replace("genus.", "", regex=False) \
    .str.split(".id.").str[0]
lt = lt.sort_values("value").reset_index(drop=True)
axB.hist(lt.value.values, bins=np.arange(0.086, 0.0963, 0.0004), color="#BFE3E7",
         edgecolor="white", lw=0.4, zorder=3)
axB.axvline(0.093494, color=CRIMSON, lw=1.1, zorder=5)
axB.set_xlabel("D with one taxon removed", fontsize=7.2)
axB.set_ylabel("Taxa", fontsize=7.2, labelpad=1.5)
axB.set_xlim(0.0858, 0.0959)
axB.set_ylim(0, 42)
axB.set_xticks([0.086, 0.088, 0.090, 0.092, 0.094])
axB.set_xticklabels(["0.086", "0.088", "0.090", "0.092", "0.094"])
style_axes(axB, grid="y")
axB.text(0.0861, 40, "211 taxa; full matrix D = 0.0935 (line)", fontsize=5.8, color=MUTED, va="top")
axB.text(0.0861, 16.5, f"min {lt.value.iloc[0]:.4f}", fontsize=5.6, color=INK, va="top")
axB.text(0.0955, 16.5, f"max {lt.value.iloc[-1]:.4f}", fontsize=5.6, color=INK, va="top", ha="right")
panel(axB, "B", x=-0.205, y=1.07)

axC = fig.add_axes([0.655, 0.070, 0.330, 0.385])
ep = loo[loo.analysis.str.startswith("leave_endpoint")].copy()
ep["pheno"] = ep.analysis.str.replace("leave_endpoint_", "", regex=False)
ep["axis"] = ep.pheno.map(AX_OF)
ep = ep.sort_values("value").reset_index(drop=True)
ys = np.arange(len(ep))
for yv, (_, r) in zip(ys, ep.iterrows()):
    c = AXC[r.axis]
    axC.plot([0.093494, r.value], [yv, yv], color=c, lw=1.0, alpha=0.85, solid_capstyle="butt", zorder=3)
    axC.scatter([r.value], [yv], s=14, color=c, edgecolor="white", lw=0.4, zorder=4, marker=AX_MARKER[r.axis])
axC.axvline(0.093494, color=CRIMSON, lw=1.1, zorder=5)
axC.set_yticks(ys)
axC.set_yticklabels([PH_SHORT[p] for p in ep.pheno], fontsize=5.4)
axC.tick_params(axis="y", pad=1.6, length=2)
for tick, (_, r) in zip(axC.get_yticklabels(), ep.iterrows()):
    tick.set_color(AXC[r.axis])
axC.set_ylim(-0.7, len(ep) - 0.3)
axC.set_xlim(0.058, 0.132)
axC.set_xlabel("D with one endpoint removed", fontsize=7.2)
axC.set_xticks([0.06, 0.08, 0.10, 0.12])
style_axes(axC, grid="x")
axC.text(0.0685, 0.25, f"{ep.value.iloc[0]:.3f}", fontsize=5.6, color=INK)
axC.text(0.1255, len(ep) - 1, f"{ep.value.iloc[-1]:.3f}", fontsize=5.6, color=INK, ha="left", va="center")
panel(axC, "C", x=-0.205, y=1.06)
save(fig, "Figure6")

# =====================================================================
# Figure 7  robustness of the axis statistic and endpoint influence
# =====================================================================
fig = plt.figure(figsize=(mm(180), mm(150)))

# --- A D across models ---
axA = fig.add_axes([0.105, 0.110, 0.380, 0.800])
order = [("Full matrix", "all 18"), ("No nested", "remove 4 nested pairs"),
         ("16 endpts", "16 remove IBD + psoriasis vulgaris"),
         ("12-spectrum", "12-spectrum reference combination"),
         ("$-$Brain", "exclude Brain axis"), ("$-$Gut", "exclude Gut axis"),
         ("$-$Skin", "exclude Skin axis"), ("$-$Metabolic", "exclude Metabolic-liver axis"),
         ("$-$Mood", "exclude depression + anxiety")]
lab_map = {}
for _, r in dsets.iterrows():
    lab_map[r["set"]] = r
rows = []
for lab, key in order:
    if key in lab_map:
        rows.append((lab, float(lab_map[key]["D"]), float(lab_map[key]["boot_lo"]),
                     float(lab_map[key]["boot_hi"]), float(lab_map[key]["P_perm"])))
ys = np.arange(len(rows))[::-1]
for yv, (lab, d, lo, hi, p) in zip(ys, rows):
    c = CRIMSON if p >= 0.05 else TEAL
    axA.plot([lo, hi], [yv, yv], color=c, lw=1.4, alpha=0.85, solid_capstyle="round", zorder=3)
    axA.scatter([d], [yv], s=26, color=c, edgecolor="white", lw=0.5, zorder=4)
axA.axvline(0, color=INK, lw=0.9, ls=(0, (3, 3)), zorder=2)
axA.set_yticks(ys)
axA.set_yticklabels([r[0] for r in rows], fontsize=7.0)
axA.set_xlim(-0.085, 0.195)
axA.set_xticks([-0.05, 0, 0.05, 0.10, 0.15])
axA.set_xlabel("Axis statistic D (95% bootstrap CI)", fontsize=7.6)
style_axes(axA, grid="x")
panel(axA, "A", x=-0.115, y=1.030, size=13)

# --- B endpoint difference ---
axB = fig.add_axes([0.560, 0.110, 0.410, 0.800])
diffs = []
for p in PH_ORDER:
    a = AX_OF[p]
    pa = [q for q in PH_ORDER if AX_OF[q] == a and q != p]
    pc = [q for q in PH_ORDER if AX_OF[q] != a]
    diffs.append((PH_SHORT[p], a, R.loc[pa, p].mean() - R.loc[pc, p].mean()))
df_e = pd.DataFrame(diffs, columns=["ph", "axis", "d"]).sort_values("d").reset_index(drop=True)
ys = np.arange(len(df_e))
for yv, (_, r) in zip(ys, df_e.iterrows()):
    c = AXC[r.axis]
    axB.plot([0, r.d], [yv, yv], color=c, lw=1.5, alpha=0.9, solid_capstyle="butt", zorder=3)
    axB.scatter([r.d], [yv], s=20, color=c, edgecolor="white", lw=0.5, zorder=4, marker=AX_MARKER[r.axis])
axB.axvline(0, color=INK, lw=0.9, ls=(0, (3, 3)), zorder=2)
axB.set_yticks(ys)
axB.set_yticklabels(df_e.ph.values, fontsize=6.4)
axB.set_ylim(-0.9, len(df_e) - 0.1)
axB.set_xlim(-0.10, 0.40)
axB.set_xticks([-0.05, 0, 0.1, 0.2, 0.3, 0.4])
axB.set_xlabel("Within-axis $-$ cross-axis mean $r$", fontsize=7.6)
style_axes(axB, grid="x")
handles = [Line2D([0], [0], marker=AX_MARKER[a], color="none", markerfacecolor=AXC[a],
                  markeredgecolor="white", markersize=4.4, label=a) for a in AX_ORDER]
axB.legend(handles=handles, loc="lower right", frameon=False, fontsize=6.4, ncol=2,
           handletextpad=0.25, columnspacing=0.7, borderpad=0.1, labelspacing=0.25)
panel(axB, "B", x=-0.120, y=1.030, size=13)
save(fig, "Figure7")

# =====================================================================
# Figure 8  colocalisation priors and sensitivity
# =====================================================================
fig = plt.figure(figsize=(mm(180), mm(150)))

# --- A PP.H4 lollipop ---
axA = fig.add_axes([0.145, 0.115, 0.310, 0.775])
gmap = coloc[["gene", "gene_name"]].drop_duplicates().set_index("gene")["gene_name"].to_dict()
cg = sens[sens.scenario == "p12=1e-05"].copy()
cg["sym"] = cg.gene.map(gmap).fillna(cg.gene)
cg = cg.groupby(["sym", "gene"], as_index=False)["PP.H4"].max().sort_values("PP.H4")
ys = np.arange(len(cg))
for yv, (_, r) in zip(ys, cg.iterrows()):
    hot = r["PP.H4"] >= 0.5
    axA.plot([0, r["PP.H4"]], [yv, yv], color="#1E3A8A" if hot else "#BFD3E6", lw=2.6,
             solid_capstyle="butt", zorder=2)
    axA.scatter([r["PP.H4"]], [yv], s=16, color="#1E3A8A" if hot else "#64748B",
                edgecolor="white", lw=0.4, zorder=4)
    axA.text(r["PP.H4"] + 0.05, yv, f"{r['PP.H4']:.2f}", va="center", fontsize=6.0, color=INK)
axA.axvline(0.5, color=CRIMSON, lw=0.9, ls=(0, (4, 2)), zorder=5)
axA.set_yticks(ys); axA.set_yticklabels(cg.sym.values, fontsize=6.0)
axA.set_ylim(-0.9, len(cg) - 0.1)
axA.set_xlim(0, 1.18)
axA.set_xticks([0, 0.5, 1.0])
axA.set_xlabel("PP.H4, $p_{12}$=1e-5", fontsize=7.4)
style_axes(axA, grid="x")
panel(axA, "A", x=-0.190, y=1.035, size=13)

# --- B prior heat ---
axB = fig.add_axes([0.560, 0.115, 0.350, 0.775])
scen = ["p12=1e-06", "p12=1e-05", "p12=1e-04", "p12=0.001", "drop_top_snp", "window_250kb"]
genes = list(cg.sym.values)
HM = np.full((len(genes), len(scen)), np.nan)
for i, g in enumerate(genes):
    gid = cg[cg.sym == g].gene.values[0]
    for j, s in enumerate(scen):
        sub = sens[(sens.gene == gid) & (sens.scenario == s)]
        if len(sub):
            HM[i, j] = sub["PP.H4"].max()
imB = axB.imshow(HM, cmap=CM_HM, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
axB.set_xticks(range(len(scen)))
axB.set_xticklabels(["1e-6", "1e-5", "1e-4", "1e-3", "drop\nSNP", "250kb\nwindow"], fontsize=5.6)
axB.set_yticks(range(len(genes))); axB.set_yticklabels(genes, fontsize=5.6)
for i in range(len(genes)):
    for j in range(len(scen)):
        if not np.isnan(HM[i, j]):
            axB.text(j, i, f"{HM[i, j]:.2f}", ha="center", va="center", fontsize=5.4,
                     color="white" if HM[i, j] > 0.62 else INK)
axB.set_xlim(-0.5, len(scen) - 0.5); axB.set_ylim(len(genes) - 0.5, -0.5)
for s in axB.spines.values():
    s.set_visible(False)
axB.tick_params(length=0, pad=1.4)
axB.set_title("prior $p_{12}$          sensitivity", fontsize=6.2, pad=5)
caxB = fig.add_axes([0.925, 0.420, 0.010, 0.180])
cbB = fig.colorbar(imB, cax=caxB)
cbB.set_label("PP.H4", fontsize=6.0)
cbB.ax.tick_params(labelsize=5.8, length=2, width=0.6, pad=1.2)
cbB.outline.set_linewidth(0.5)
panel(axB, "B", x=-0.220, y=1.035, size=13)
save(fig, "Figure8")


print("done")
