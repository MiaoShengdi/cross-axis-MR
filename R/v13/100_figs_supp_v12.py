# -*- coding: utf-8 -*-
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, Polygon
from matplotlib.colors import Normalize
from fig_style_v9 import *

OUT = os.path.join(BASE, "03_figures", "v12")
os.makedirs(OUT, exist_ok=True)

def save_supp(fig, name, w_mm, h_mm):
    """Trim surplus white margins and keep a small uniform breathing edge."""
    png = os.path.join(OUT, f"{name}.png")
    pdf = os.path.join(OUT, f"{name}.pdf")
    fig.savefig(png, dpi=300, bbox_inches="tight", pad_inches=0.10, facecolor=PAPER)
    fig.savefig(pdf, bbox_inches="tight", pad_inches=0.10, facecolor=PAPER, format="pdf")
    plt.close(fig)
    print("saved", png)

# ---------------- S1 correlation matrix ----------------
Z = pd.read_csv(os.path.join(BASE, "02_results", "matrix_Z.csv"))
ph_all = list(Z.columns[1:])
order = ["K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC",
         "L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS",
         "F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE","NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY"]
order = [p for p in order if p in ph_all]
R = Z[order].corr(method="spearman").values
labs = [PH_LAB[p] for p in order]
fig = plt.figure(figsize=(180/25.4, 165/25.4))
ax = fig.add_axes([0.205, 0.145, 0.625, 0.735])
cmap = cmap_from(["#08519C", "#6BAED6", "#FFFFFF", "#FDBE85", "#B45309"])
mask = np.eye(len(order), dtype=bool)
data = np.ma.array(R, mask=mask)
im = ax.imshow(data, cmap=cmap, vmin=-0.35, vmax=0.75, interpolation="nearest", aspect="equal")
for i in range(len(order)):
    for j in range(len(order)):
        if i == j:
            continue
        v = R[i, j]
        col = cmap(np.clip((v + 0.35) / 1.10, 0, 1))
        sign = "+" if v >= 0 else "\u2212"
        ax.text(j, i, sign, ha="center", va="center", fontsize=6.0,
                color=text_on(col), fontweight="bold", zorder=4)
for b in [4.5,10.5,13.5]:
    ax.axhline(b, color="white", lw=3.0)
    ax.axvline(b, color="white", lw=3.0)
ax.set_xticks(range(len(order))); ax.set_xticklabels(labs, rotation=58, ha="right", fontsize=6.4)
ax.set_yticks(range(len(order))); ax.set_yticklabels(labs, fontsize=6.4)
ax.tick_params(length=0, pad=2)
for s in ax.spines.values(): s.set_visible(False)
# axis colour strips
cols = [AXC[AX_OF[p]] for p in order]
for i,c in enumerate(cols):
    ax.add_patch(Rectangle((-0.62,i-0.5),0.10,1,color=c,lw=0,clip_on=False))
cax = fig.add_axes([0.265,0.065,0.47,0.014])
cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-0.2,0,0.2,0.4,0.6])
cb.outline.set_visible(False)
cb.ax.tick_params(length=2.5, width=0.5, labelsize=6.4, pad=2)
cax.set_title("Spearman r (sign shown in each cell)", fontsize=6.6, pad=3)
save_supp(fig, "FigureS1", 180, 165)

# ---------------- S2 within vs between ----------------
d = pd.read_csv(os.path.join(BASE, "02_results", "Table11_axis_consistency.csv"))
d["axis"] = d.axis.replace({"Metabolic-liver":"Metab"})
d["pheno"] = d["pheno"].replace({"MASLD":"NAFLD"})
d = d[d.axis.isin(["Gut","Skin","Brain","Metab"])].copy()
d["ord"] = d.axis.map({"Gut":0,"Skin":1,"Brain":2,"Metab":3})
d = d.sort_values(["ord","within"], ascending=[True,True]).reset_index(drop=True)
fig = plt.figure(figsize=(180/25.4, 150/25.4))
ax = fig.add_axes([0.285, 0.075, 0.675, 0.845])
y = np.arange(len(d))
for i,r in d.iterrows():
    c = AXC[r.axis]
    ax.plot([r["between"],r["within"]],[i,i], color=lighten(c,0.55), lw=2.2, solid_capstyle="round", zorder=2)
    ax.scatter([r["between"]],[i], s=30, facecolor="white", edgecolor=SLATE,
               marker=AX_MARKER[r.axis], linewidth=0.8, zorder=4)
    ax.scatter([r["within"]],[i], s=36, color=c, marker=AX_MARKER[r.axis],
               edgecolor="white", linewidth=0.7, zorder=5)
ax.axvline(0, color=MUTED, lw=0.9, zorder=1)
ax.set_yticks(y); ax.set_yticklabels(d.pheno, fontsize=6.7)
for tick in ax.get_yticklabels():
    tick.set_color(INK)
ax.set_xlim(-0.06,0.48); ax.set_xticks([0,0.1,0.2,0.3,0.4])
ax.set_xlabel("Mean MR Z correlation")
ax.set_ylim(-0.7,len(d)-0.3)
style_axes(ax, grid="x")
ax.tick_params(axis="y", length=0)
h = [Line2D([0],[0], marker="o", color="none", markerfacecolor="white", markeredgecolor=SLATE,
            markersize=5.5, label="Between axes"),
     Line2D([0],[0], marker="o", color="none", markerfacecolor=GUT, markeredgecolor="white",
            markersize=5.5, label="Within axis")]
ax.legend(handles=h, loc="upper left", bbox_to_anchor=(0,1.06), frameon=False, ncol=2,
          handletextpad=0.35, columnspacing=1.2)
save_supp(fig, "FigureS2", 180, 150)

# ---------------- S3 power ----------------
pw = pd.read_csv(os.path.join(BASE, "02_results", "Table28_power.csv"))
pw["axis"] = pw.axis.replace({"Metabolic":"Metab","Metabolic-liver":"Metab"})
pw = pw[pw.axis.isin(["Gut","Skin","Brain","Metab"])]
fig = plt.figure(figsize=(180/25.4, 96/25.4))
axA = fig.add_axes([0.08,0.13,0.39,0.80])
axB = fig.add_axes([0.57,0.13,0.39,0.80])
rng = np.random.default_rng(7)
for i,a in enumerate(["Gut","Skin","Brain","Metab"]):
    v = pw.loc[pw.axis==a,"mdes80"].values
    bp = axA.boxplot([v], positions=[i], widths=0.48, patch_artist=True, showfliers=False,
                     medianprops=dict(color=INK,lw=1.4), whiskerprops=dict(color=SLATE,lw=0.7),
                     capprops=dict(color=SLATE,lw=0.7),
                     boxprops=dict(facecolor=lighten(AXC[a],0.55),edgecolor=AXC[a],lw=0.8,
                                   hatch=AX_HATCH[a]))
    axA.scatter(i+rng.uniform(-0.13,0.13,len(v)), v, s=3.2, color=AXC[a], alpha=0.20,
                marker=AX_MARKER[a], lw=0, zorder=3)
axA.axhline(1, color=INK, lw=0.9, ls=(0,(3,3)))
axA.set_xticks(range(4)); axA.set_xticklabels(["Gut","Skin","Brain","Metab"])
axA.set_ylim(1.0,1.44); axA.set_yticks([1.0,1.1,1.2,1.3,1.4])
axA.set_ylabel("Minimum detectable OR\nat 80% power")
style_axes(axA, grid="y")
panel(axA, "A", x=-0.16, y=1.04, size=11.5)

styles = {"Gut": "-", "Skin": (0, (5, 2)), "Brain": (0, (1, 1)), "Metab": (0, (4, 1, 1, 1))}
for a in ["Gut","Skin","Brain","Metab"]:
    v = np.sort(pw.loc[pw.axis==a,"power"].values)
    axB.step(v, np.arange(1,len(v)+1)/len(v), where="post", color=AXC[a], lw=2.0,
             ls=styles[a], label=("Metabolic-liver" if a=="Metab" else a))
axB.set_xlim(0,0.35); axB.set_ylim(0,1.03)
axB.set_xticks([0,0.1,0.2,0.3]); axB.set_yticks([0,0.25,0.5,0.75,1.0])
axB.set_xlabel("Power (α = 0.05, two-sided)"); axB.set_ylabel("Cumulative fraction of pairs")
style_axes(axB, grid="both")
axB.legend(loc="lower right", bbox_to_anchor=(1.0,0.02), frameon=False, ncol=1, fontsize=5.8)
panel(axB, "B", x=-0.22, y=1.04, size=11.5)
save_supp(fig, "FigureS3", 180, 96)

# ---------------- S4 reverse MR ----------------
rv = pd.read_csv(os.path.join(BASE, "02_results", "reverse_MR_results.csv"))
rv = rv[rv.beta.notna()].copy()
rv["lci"] = rv.beta - 1.96*rv.se; rv["uci"] = rv.beta + 1.96*rv.se
rv["axis"] = rv.pheno.map(AX_OF).replace({"Metabolic-liver":"Metab"})
rv["lab"] = [f"{PH_LAB.get(p,p)} → {tax_short(e)}" for p,e in zip(rv.pheno,rv.exposure)]
rv = rv.sort_values("beta").reset_index(drop=True)
fig = plt.figure(figsize=(180/25.4, 124/25.4))
ax = fig.add_axes([0.335,0.11,0.60,0.82])
for i,r in rv.iterrows():
    c = AXC[r.axis]
    ax.plot([r.lci,r.uci],[i,i], color=lighten(c,0.55), lw=2.0, solid_capstyle="round", zorder=2)
    ax.scatter([r.beta],[i], s=28, color=c, marker=AX_MARKER[r.axis],
               edgecolor="white", linewidth=0.7, zorder=5)
    plab = f"{r.p:.1e}" if r.p<0.01 else (f"{r.p:.3f}" if r.p<0.1 else f"{r.p:.2f}")
    ax.text(0.215, i, plab, va="center", ha="left", fontsize=5.8, color=SLATE)
ax.axvline(0, color=MUTED, lw=0.9, ls=(0,(3,3)), zorder=1)
ax.set_yticks(range(len(rv))); ax.set_yticklabels(rv.lab, fontsize=6.2)
ax.set_xlim(-0.32,0.26); ax.set_xticks([-0.3,-0.2,-0.1,0,0.1,0.2])
ax.set_xlabel("Reverse IVW estimate (SD taxon per log-odds of disease)")
ax.set_ylim(-0.7,len(rv)-0.3)
style_axes(ax, grid="x")
ax.tick_params(axis="y", length=0)
save_supp(fig, "FigureS4", 180, 124)

# ---------------- S5 MHC exclusion ----------------
a = pd.read_csv(os.path.join(BASE, "200_revision_round4", "MR_primary_v8.csv"))
b = pd.read_csv(os.path.join(BASE, "200_revision_round4", "MR_MHCexcl.csv"))
m = a[["id.exposure","pheno","exposure","OR"]].merge(b[["id.exposure","pheno","OR"]],
                                                     on=["id.exposure","pheno"], suffixes=("_a","_b")).dropna()
m["la"] = np.log(m.OR_a); m["lb"] = np.log(m.OR_b); m["d"] = m.lb - m.la
hit = m.iloc[np.argmax(np.abs(m.d.values))]
fig = plt.figure(figsize=(180/25.4, 110/25.4))
axA = fig.add_axes([0.070,0.15,0.365,0.77])
axB = fig.add_axes([0.625,0.15,0.345,0.77])
axA.scatter(m.la, m.lb, s=4, color=GUT, alpha=0.30, lw=0, zorder=2, rasterized=True)
axA.plot([-2.5,0.7],[-2.5,0.7], color=MUTED, lw=0.8, ls=(0,(3,3)), zorder=1)
glow(axA, hit.la, hit.lb, CRIMSON, s=90, n=2, alpha0=0.20, z=4)
axA.scatter([hit.la],[hit.lb], s=52, color=CRIMSON, marker="*", edgecolor="white", linewidth=0.8, zorder=6)
axA.annotate("Family XIII AD3011\n→ coeliac", xy=(hit.la,hit.lb), xytext=(-2.35,0.42),
             fontsize=5.9, color=INK, ha="left", va="bottom",
             arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=2, shrinkB=4))
axA.set_xlim(-2.5,0.68); axA.set_ylim(-0.68,0.58)
axA.set_xticks([-2,-1.5,-1,-0.5,0,0.5]); axA.set_yticks([-0.6,-0.4,-0.2,0,0.2,0.4])
axA.set_xlabel("log OR, all instruments"); axA.set_ylabel("log OR, MHC removed")
style_axes(axA, grid="both")
panel(axA, "A", x=-0.20, y=1.04, size=11.5)

chg = m[np.abs(m.d)>=0.1].sort_values("d")
chg["lab"] = [f"{tax_short(e)}\n→ {PH_LAB.get(p,p)}".replace("Family XIII AD3011","Fam. XIII AD3011") for e,p in zip(chg.exposure,chg.pheno)]
for i,(_,r) in enumerate(chg.iterrows()):
    axB.plot([r.la,r.lb],[i,i], color="#CBD5E1", lw=2.0, solid_capstyle="round", zorder=2)
    axB.scatter([r.la],[i], s=30, facecolor="white", edgecolor=SLATE, marker="o", linewidth=0.8, zorder=4)
    axB.scatter([r.lb],[i], s=38, color=CRIMSON, marker="s", edgecolor="white", linewidth=0.7, zorder=5)
axB.axvline(0, color=MUTED, lw=0.8, ls=(0,(3,3)), zorder=1)
axB.set_yticks(range(len(chg))); axB.set_yticklabels(chg.lab, fontsize=5.7, linespacing=1.05)
axB.set_xlim(-2.5,0.18); axB.set_xticks([-2,-1,0])
axB.set_xlabel("log OR"); axB.set_ylim(-0.6,len(chg)-0.4)
style_axes(axB, grid="x")
axB.tick_params(axis="y", length=0)
h = [Line2D([0],[0], marker="o", color="none", markerfacecolor="white", markeredgecolor=SLATE,
            markersize=5, label="All instruments"),
     Line2D([0],[0], marker="s", color="none", markerfacecolor=CRIMSON, markeredgecolor="white",
            markersize=5, label="MHC removed")]
axB.legend(handles=h, loc="lower right", bbox_to_anchor=(1.0,0.0), frameon=False, fontsize=5.6)
panel(axB, "B", x=-0.26, y=1.04, size=11.5)
save_supp(fig, "FigureS5", 180, 110)

# ---------------- S6 outlier screening ----------------
pr = pd.read_csv(os.path.join(BASE, "200_revision_round4", "S13_presso_radial_full.csv"))
fig = plt.figure(figsize=(180/25.4, 110/25.4))
axA = fig.add_axes([0.075,0.15,0.385,0.77])
axB = fig.add_axes([0.625,0.15,0.345,0.77])
q = pr.Q_p.dropna().values
axA.hist(q, bins=np.arange(0,1.02,0.02), density=True, color="#9CC3E5", edgecolor="white", lw=0.3, zorder=3)
axA.axhline(1, color=MUTED, lw=0.9, ls=(0,(3,3)), zorder=2)
axA.axvline(0.05, color=INK, lw=1.0, ls=(0,(3,3)), zorder=4)
axA.set_xlim(0,1.0); axA.set_ylim(0,4.55)
axA.set_xticks([0,0.25,0.5,0.75,1.0]); axA.set_yticks([0,1,2,3,4])
axA.set_xlabel("Cochran Q P value"); axA.set_ylabel("Density")
style_axes(axA, grid="y")
badge(axA, 0.22, 4.35, "529 of 3,798 pairs\n(13.9%) with Q P < 0.05", color=INK, fs=5.9, va="top")
panel(axA, "A", x=-0.20, y=1.04, size=11.5)

counts = [("Q P < 0.05",529),("≥ 1 MR-PRESSO\noutlier",120),("≥ 1 radial\noutlier",478),("Re-estimated",119)]
for i,(lab,n) in enumerate(counts[::-1]):
    axB.plot([0,n],[i,i], color="#CBD5E1", lw=2.6, solid_capstyle="round", zorder=2)
    axB.scatter([n],[i], s=40, color=GUT, edgecolor="white", linewidth=0.8, zorder=5)
    axB.text(n+8, i, f"{n}", va="center", ha="left", fontsize=6.6, color=INK, fontweight="bold")
axB.set_yticks(range(4)); axB.set_yticklabels([c[0] for c in counts[::-1]], fontsize=5.9, linespacing=1.05)
axB.set_xlim(0,610); axB.set_xticks([0,200,400,600])
axB.set_xlabel("Pairs (of 3,798)"); axB.set_ylim(-0.6,3.6)
style_axes(axB, grid="x")
axB.tick_params(axis="y", length=0, pad=4)
panel(axB, "B", x=-0.25, y=1.04, size=11.5)
save_supp(fig, "FigureS6", 180, 110)

