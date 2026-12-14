# -*- coding: utf-8 -*-
"""v25 figure set: eight plates, v17 geometry, one palette, no duplicated panels.

Figure 1  calibration            A thresholds B QQ C mdes80 D F per record
Figure 2  screening              A volcano B 24-pair OR C TOST D MHC shift
Figure 3  endpoint architecture  A 18x18 Spearman B within vs between
Figure 4  heterogeneity          A Q/df B fixed vs Q-inflated C Q P density D outlier screen
Figure 5  axis statistic         A 4x4 B axis-label null C R2 decomposition D 7/27/119 strata
Figure 6  axis robustness        A D across 11 sets B 12- vs 13-spectrum combinations
Figure 7  colocalisation         A PP.H4 B prior x scenario heat map
Figure 8  direction and stability A reverse forest B taxon LOO C endpoint LOO
"""
import os, sys, math

def _find_root(start):
    """Locate the analysis root by walking up until 02_results/ is found."""
    p = os.path.abspath(start)
    for _ in range(6):
        if os.path.isdir(os.path.join(p, "02_results")):
            return p
        parent = os.path.dirname(p)
        if parent == p:
            break
        p = parent
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

BASE = os.environ.get("CROSS_AXIS_ROOT") or _find_root(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, BASE)
import numpy as np, pandas as pd
from scipy import stats
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize
import fig_style_v9 as fs
from fig_style_v9 import (INK, SLATE, MUTED, GRID, PAPER, CORAL, CRIMSON, NAVY, TEAL_D,
                          GUT, SKIN, BRAIN, METAB, AXC, AX_MARKER, AX_OF, PH_LAB,
                          style_axes, panel, badge, glow, lighten, darken, cmap_from,
                          text_on, tax_short, save)

OUT = os.path.join(BASE, "03_figures", "v25")
os.makedirs(OUT, exist_ok=True)
fs.OUT = OUT
RES = os.path.join(BASE, "02_results")

# one label size across all panels: several set_xlabel calls carry no explicit size
mpl.rcParams["axes.labelsize"] = 6.8

AXLAB = {"Gut": "Gut", "Skin": "Skin", "Brain": "Brain",
         "Metab": "Metabolic", "Metabolic": "Metabolic", "Metabolic-liver": "Metabolic"}
AXORDER = ["Gut", "Skin", "Brain", "Metab"]


def axkey(ax, y=1.015, x=0.0, ncol=4, size=5.8):
    h = [Line2D([0], [0], marker=AX_MARKER[a], color="none", markerfacecolor=AXC[a],
                markeredgecolor="white", markersize=4.6, label=AXLAB[a])
         for a in AXORDER]
    ax.legend(handles=h, loc="lower left", bbox_to_anchor=(x, y), frameon=False, ncol=ncol,
              handletextpad=0.25, columnspacing=0.85, borderpad=0, fontsize=size)


# =====================================================================  FIGURE 1
def fig1():
    pr = pd.read_csv(os.path.join(RES, "MR_primary.csv"))
    qq = pd.read_csv(os.path.join(RES, "qq_data.csv"))
    pw = pd.read_csv(os.path.join(RES, "Table28_power.csv"))
    ex = pd.read_csv(os.path.join(BASE, "00_exposure", "exposure_clean.csv"))

    fig = plt.figure(figsize=(180 / 25.4, 206 / 25.4))

    # A
    axA = fig.add_axes([0.085, 0.615, 0.385, 0.335])
    groups = ["P < 0.05", "P < 0.01", "P < 0.001"]
    obs = [172, 24, 3]; exp = [189.9, 38.0, 3.8]
    x = np.arange(3)
    for i in range(3):
        axA.bar(x[i] - 0.19, obs[i], 0.30, color=["#0B4F6C", "#0E7490", "#57AAB4"][i],
                linewidth=0, zorder=4)
        axA.bar(x[i] + 0.19, exp[i], 0.30, color="#E8F5F2", edgecolor="#64748B",
                linewidth=0.5, hatch="///", zorder=3)
    axA.set_yscale("log"); axA.set_ylim(1, 720)
    axA.set_yticks([1, 10, 100]); axA.set_yticklabels(["1", "10", "100"])
    axA.set_xticks(x); axA.set_xticklabels(groups)
    axA.set_ylabel("Pairs (log scale)"); axA.set_xlim(-0.55, 2.55)
    style_axes(axA, grid="y")
    for i in range(3):
        axA.text(x[i] - 0.19, obs[i] * 1.18, f"{obs[i]:g}", ha="center", va="bottom",
                 fontsize=7.2, color=INK, fontweight="bold", zorder=10)
        axA.text(x[i] + 0.19, exp[i] * 1.18, f"{exp[i]:g}", ha="center", va="bottom",
                 fontsize=6.8, color=SLATE, zorder=10)
    handles = [Rectangle((0, 0), 1, 1, fc="#0E7490", ec="none"),
               Rectangle((0, 0), 1, 1, fc="#E8F5F2", ec="#64748B", lw=0.6, hatch="///")]
    axA.legend(handles, ["Observed", "Expected"], loc="upper left", bbox_to_anchor=(0.0, 1.05),
               frameon=False, ncol=2, handlelength=0.9, handleheight=0.9, columnspacing=0.7,
               handletextpad=0.4, borderpad=0)
    panel(axA, "A")

    # B — QQ rebuilt from the primary p-values; the archived qq_data.csv mixed two scales
    axB = fig.add_axes([0.585, 0.615, 0.385, 0.335])
    pv = np.sort(pr["pval"].values)
    _nv = len(pv)
    _ex = -np.log10((np.arange(1, _nv + 1) - 0.5) / _nv)
    _ob = -np.log10(pv)
    _lo = np.array([-np.log10(stats.beta.ppf(0.975, i + 1, _nv - i)) for i in range(_nv)])
    _hi = np.array([-np.log10(stats.beta.ppf(0.025, i + 1, _nv - i)) for i in range(_nv)])
    axB.fill_between(_ex, np.clip(_lo, 0, None), np.clip(_hi, 0, None), color="#DDF3EF", alpha=0.55, lw=0, zorder=1)
    axB.plot([0, 4.1], [0, 4.1], color=INK, lw=1.0, ls=(0, (4, 3)), zorder=3)
    axB.scatter(_ex, _ob, s=5.5, color=NAVY, alpha=0.50, lw=0, zorder=4)
    axB.set_xlim(0, 4.05); axB.set_ylim(0, 5.15)
    axB.set_xlabel("Expected $-\\log_{10}P$"); axB.set_ylabel("Observed $-\\log_{10}P$")
    axB.set_xticks([0, 1, 2, 3, 4]); axB.set_yticks([0, 1, 2, 3, 4, 5])
    style_axes(axB, grid="both")
    badge(axB, 0.15, 4.55, "$\\lambda_{GC}$ = 0.737", color=INK, fs=7.2, weight="bold")
    axB.axhline(-np.log10(0.05 / 3798), color=MUTED, lw=0.9, ls=(0, (2, 2)), zorder=2)
    axB.text(4.0, -np.log10(0.05 / 3798) + 0.10, "Bonferroni 1.3×10$^{-5}$", ha="right", va="bottom",
             fontsize=5.8, color=SLATE)
    badge(axB, 3.96, 0.75, "3,798 pairs", color=SLATE, fs=6.6, ha="right", va="center")
    panel(axB, "B")

    # C
    axC = fig.add_axes([0.085, 0.055, 0.385, 0.485])
    p = pw.copy()
    p["axis"] = p["axis"].replace({"Metabolic": "Metab", "Metabolic-liver": "Metab"})
    p = p[p.axis.isin(AXORDER)]
    g = p.groupby(["axis", "pheno"])["mdes80"].agg(["median", "min", "max"]).reset_index()
    records = []
    y = 0.0
    for a in AXORDER[::-1]:
        sub = g[g.axis == a].sort_values("median")
        for _, r in sub.iterrows():
            records.append((y, PH_LAB.get(r.pheno, r.pheno), a, r["median"], r["min"], r["max"]))
            y += 1.0
        y += 1.25
    for yy, lab, a, med, lo, hi in records:
        axC.plot([lo, hi], [yy, yy], color=lighten(AXC[a], 0.55), lw=2.0,
                 solid_capstyle="round", zorder=2)
        axC.scatter([med], [yy], s=30, color=AXC[a], marker=AX_MARKER[a],
                    edgecolor="white", linewidth=0.7, zorder=4)
    om = float(p["mdes80"].median())
    axC.axvline(om, color=MUTED, ls=(0, (3, 3)), lw=0.9, zorder=1)
    axC.set_yticks([r[0] for r in records]); axC.set_yticklabels([r[1] for r in records])
    axC.set_xscale("log"); axC.set_xlim(0.96, 2.30)
    axC.set_xticks([1.0, 1.25, 1.5, 2.0]); axC.set_xticklabels(["1.00", "1.25", "1.50", "2.00"])
    axC.set_xlabel("Minimum detectable OR (80% power)")
    axC.set_ylim(-1.0, y - 0.4)
    style_axes(axC, grid="x")
    axkey(axC, y=1.005)
    panel(axC, "C", x=-0.08, y=1.02)

    # D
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
    axD.set_xlim(9, 92); axD.set_ylim(0, 1040)
    axD.set_xlabel("F statistic per variant\u2013taxon record")
    axD.set_ylabel("Variant\u2013taxon records")
    axD.set_xticks([10, 30, 50, 70, 90])
    axD.set_yticks([0, 500, 1000])
    style_axes(axD, grid="y")
    badge(axD, 12.6, 1015, "F = 10\n(min 14.6)", color=INK, fs=6.4, weight="bold", va="top", ha="left")
    axins = axD.inset_axes([0.50, 0.42, 0.42, 0.34])
    axins.hist(F[F >= 80], bins=np.arange(80, 92, 2), color="#0B4F6C", edgecolor="white", lw=0.5)
    axins.set_xlim(80, 90); axins.set_ylim(0, 3.4)
    axins.set_xticks([80, 85, 90]); axins.tick_params(labelsize=4.8, length=1.8, pad=1.5)
    axins.set_yticks([0, 2]); axins.tick_params(axis="y", labelsize=4.8, length=1.8, pad=1.5)
    axins.text(80.4, 3.25, "4 records\nF = 85.4–88.4", ha="left", va="top", fontsize=4.9, color=INK)
    for s in axins.spines.values():
        s.set_linewidth(0.5); s.set_color(MUTED)
    panel(axD, "D")

    save(fig, "Figure1", 180, 206)
    print("F1", obs, cnt.max())


# =====================================================================  FIGURE 2
def fig2():
    pr = pd.read_csv(os.path.join(RES, "MR_primary.csv"))
    c1 = pd.read_csv(os.path.join(RES, "Table1_candidate_pairs_v12.csv"))
    tost = pd.read_csv(os.path.join(RES, "v12", "Table29b_tost_summary.csv"))
    toste = pd.read_csv(os.path.join(RES, "v12", "Table29c_tost_by_endpoint.csv"))

    fig = plt.figure(figsize=(180 / 25.4, 224 / 25.4))

    # A
    axA = fig.add_axes([0.060, 0.450, 0.380, 0.510])
    x = pr.b.values; y = -np.log10(pr.pval.values)
    axA.hexbin(x, y, gridsize=(58, 46), extent=(-0.55, 0.55, 0, 5.3),
               cmap=cmap_from(["#FFFFFF", "#E6F6F3", "#BDECE4"]),
               mincnt=1, linewidths=0, alpha=0.75, zorder=1)
    axA.scatter(x, y, s=3.2, c="#8FA3B8", alpha=0.22, lw=0, zorder=2, rasterized=True)
    axA.axvline(0, color=MUTED, lw=0.8, ls=(0, (3, 3)), zorder=1)
    axA.axhline(-np.log10(0.05 / len(pr)), color=INK, lw=0.9, ls=(0, (4, 3)), zorder=4)
    nom = pr[pr.pval < 0.01].copy()
    for _, r in nom.iterrows():
        glow(axA, r.b, -np.log10(r.pval), CRIMSON, s=80, n=2, alpha0=0.16, z=3)
    axA.scatter(nom.b, -np.log10(nom.pval), s=34, color=CRIMSON, edgecolor="white",
                linewidth=0.7, zorder=6)
    top = pr.nsmallest(2, "pval")
    axA.scatter(top.b, -np.log10(top.pval), s=95, marker="*", color=CORAL,
                edgecolor=INK, linewidth=0.6, zorder=8)
    for _, r in top.iterrows():
        lab = f"{tax_short(r.exposure)} | {PH_LAB.get(r.pheno, r.pheno)}"
        dx = 0.13 if r.b > 0 else -0.13
        axA.annotate(lab, xy=(r.b, -np.log10(r.pval)),
                     xytext=(r.b + dx, -np.log10(r.pval) + 0.30),
                     ha="left" if dx > 0 else "right", va="bottom", fontsize=6.0, color=INK,
                     arrowprops=dict(arrowstyle="-", color=INK, lw=0.6, shrinkA=1, shrinkB=4),
                     zorder=9)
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

    # B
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
    for tick, a in zip(axB.get_yticklabels(), d.axis2):
        tick.set_color(AXC[a])
    axB.set_xscale("log"); axB.set_xlim(0.32, 2.35)
    axB.set_xticks([0.4, 0.6, 1.0, 1.5, 2.0]); axB.set_xticklabels(["0.4", "0.6", "1.0", "1.5", "2.0"])
    axB.set_xlabel("OR (95% CI); 24 nominal pairs"); axB.set_ylim(-0.8, len(d) - 0.2)
    style_axes(axB, grid="x"); axB.tick_params(axis="y", length=0, pad=3)
    panel(axB, "B", x=-0.42, y=0.99)

    # C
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
    axC.text(0.0, 1.015, "bars: all 3,798 pairs; dots: 18 endpoints", transform=axC.transAxes,
             fontsize=5.7, color=SLATE, va="bottom", ha="left")
    panel(axC, "C", x=-0.14, y=1.05)

    # D
    axD = fig.add_axes([0.590, 0.050, 0.380, 0.270])
    a = pd.read_csv(os.path.join(RES, "MR_primary.csv"))
    b = pd.read_csv(os.path.join(RES, "v12", "MR_MHCexcl_v12.csv"))
    m = a[["id.exposure", "pheno", "exposure", "OR"]].merge(
        b[["id.exposure", "pheno", "OR"]], on=["id.exposure", "pheno"], suffixes=("_a", "_b")).dropna()
    m["la"] = np.log(m.OR_a); m["lb"] = np.log(m.OR_b); m["d"] = m.lb - m.la
    chg = m[np.abs(m.d) >= 0.10].copy()
    chg["ad"] = chg.d.abs(); chg = chg.sort_values("ad").reset_index(drop=True)
    for i, r in chg.iterrows():
        pos = r.d > 0
        axD.barh(i, r.d, height=0.52, color=CORAL if pos else NAVY,
                 edgecolor="white", linewidth=0.7, hatch="" if pos else "////", zorder=3)
        tx = (r.d + 0.055) if pos else 0.035
        axD.text(tx, i, f"{r.d:+.2f}",
                 va="center", ha="left", fontsize=6.2,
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
    axD.text(0.0, 1.015, "4 of 3,798 pairs shift > 0.10 log OR", transform=axD.transAxes,
             fontsize=5.6, color=SLATE, va="bottom", ha="left")
    panel(axD, "D", x=-0.48, y=1.05)

    save(fig, "Figure2", 180, 224)
    print("F2", chg[["exposure", "pheno", "OR_a", "OR_b", "d"]].to_string())


# =====================================================================  FIGURE 3
def fig3():
    Z = pd.read_csv(os.path.join(RES, "matrix_Z.csv"))
    order = ["K11_IBS", "K11_IBD_STRICT", "K11_UC_STRICT2", "K11_CD_STRICT2", "K11_COELIAC",
             "L12_ATOPIC", "L12_PSORIASIS", "L12_PSORI_VULG", "L12_URTICARIA", "L12_ACNE",
             "L12_ROSACEANAS", "F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE", "G6_MIGRAINE",
             "NAFLD", "CIRRHOSIS_BROAD", "T2D", "E4_OBESITY"]
    order = [p for p in order if p in Z.columns]
    Rm = Z[order].corr(method="spearman").values
    labs = [PH_LAB[p] for p in order]

    fig = plt.figure(figsize=(180 / 25.4, 118 / 25.4))

    # A heat map (left, square)
    axA = fig.add_axes([0.085, 0.397, 0.330, 0.505])
    cmap = cmap_from(["#2E5E8C", "#7FB2D1", "#FFFFFF", "#F7B7A8", "#C0392B"])
    data = np.ma.array(Rm, mask=np.eye(len(order), dtype=bool))
    im = axA.imshow(data, cmap=cmap, vmin=-0.20, vmax=0.80, interpolation="nearest", aspect="equal")
    for b in [4.5, 10.5, 13.5]:
        axA.axhline(b, color="white", lw=3.0)
        axA.axvline(b, color="white", lw=3.0)
    axA.set_xticks(range(len(order))); axA.set_xticklabels(labs, rotation=45, ha="right", fontsize=6.2)
    axA.set_yticks(range(len(order))); axA.set_yticklabels(labs, fontsize=6.4)
    axA.tick_params(length=0, pad=8)
    for s in axA.spines.values():
        s.set_visible(False)
    for tick, p in zip(axA.get_xticklabels(), order):
        tick.set_color(AXC[AX_OF[p]])
    for tick, p in zip(axA.get_yticklabels(), order):
        tick.set_color(AXC[AX_OF[p]])
    n = len(order)
    for i, p in enumerate(order):
        axA.add_patch(Rectangle((i / n, -0.0145), 0.86 / n, 0.008, transform=axA.transAxes,
                                color=AXC[AX_OF[p]], lw=0, clip_on=False))
    cax = fig.add_axes([0.160, 0.075, 0.180, 0.009])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-0.2, 0, 0.2, 0.4, 0.6, 0.8])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=2.2, width=0.5, labelsize=6.2, pad=2)
    fig.text(0.250, 0.092, "Spearman $r$", fontsize=6.8, ha="center", va="bottom")
    panel(axA, "A", x=-0.17, y=1.0, size=12.5)

    # B dumbbells
    d = pd.read_csv(os.path.join(RES, "Table11_axis_consistency.csv"))
    d["axis"] = d.axis.replace({"Metabolic-liver": "Metab"})
    d["pheno"] = d["pheno"].replace({"MASLD": "NAFLD"})
    d = d[d.axis.isin(AXORDER)].copy()
    d["ord"] = d.axis.map({a: i for i, a in enumerate(AXORDER)})
    d = d.sort_values(["ord", "within"], ascending=[True, True]).reset_index(drop=True)
    axB = fig.add_axes([0.560, 0.100, 0.405, 0.800])
    y = np.arange(len(d))
    for i, r in d.iterrows():
        c = AXC[r.axis]
        axB.plot([r["between"], r["within"]], [i, i], color=lighten(c, 0.60), lw=2.0,
                 solid_capstyle="round", zorder=2)
        axB.scatter([r["between"]], [i], s=26, facecolor="white", edgecolor=SLATE,
                    linewidth=0.8, zorder=4)
        axB.scatter([r["within"]], [i], s=32, color=c, edgecolor="white", linewidth=0.7, zorder=5)
    axB.axvline(0, color=MUTED, lw=0.9, zorder=1)
    axB.set_yticks(y)
    axB.set_yticklabels([PH_LAB.get(c_, p) for c_, p in zip(d.code, d.pheno)], fontsize=6.2)
    for tick, r in zip(axB.get_yticklabels(), d.itertuples()):
        tick.set_color(AXC[r.axis])
    axB.set_xlim(-0.06, 0.48); axB.set_xticks([0, 0.1, 0.2, 0.3, 0.4])
    axB.set_xlabel("Mean MR Z correlation", fontsize=7.0)
    axB.set_ylim(-0.7, len(d) - 0.3)
    style_axes(axB, grid="x"); axB.tick_params(axis="y", length=0, pad=2)
    h = [Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor=SLATE,
                markersize=5.0, label="Between axes"),
         Line2D([0], [0], marker="o", color="none", markerfacecolor="#334155",
                markeredgecolor="white", markersize=5.0, label="Within axis")]
    axB.legend(handles=h, loc="upper right", bbox_to_anchor=(1.0, 1.02), frameon=False, ncol=2,
               handletextpad=0.3, columnspacing=0.9, fontsize=5.8)
    panel(axB, "B", x=-0.19, y=1.02)

    save(fig, "Figure3", 180, 118)
    print("F3", Rm.shape)


# =====================================================================  FIGURE 4
def fig4():
    pr = pd.read_csv(os.path.join(RES, "MR_primary.csv"))
    pr["z_fixed"] = pr.b / pr.se_fixed
    pr["p_fixed"] = [2 * 0.5 * math.erfc(abs(z) / math.sqrt(2)) for z in pr.z_fixed]

    fig = plt.figure(figsize=(180 / 25.4, 180 / 25.4))

    # A Q/df
    axA = fig.add_axes([0.080, 0.600, 0.380, 0.340])
    q = pr.loc[np.isfinite(pr.Q) & np.isfinite(pr.Q_df) & (pr.Q_df > 0) & (pr.Q > 0), :].copy()
    q["qdf"] = q.Q / q.Q_df
    up, dn = q[q.qdf > 1], q[q.qdf <= 1]
    bins = np.logspace(np.log10(0.05), np.log10(300), 62)
    axA.hist(dn.qdf, bins=bins, color="#BFD9EE", edgecolor="white", lw=0.35, zorder=3)
    axA.hist(up.qdf, bins=bins, color="#1D4ED8", edgecolor="white", lw=0.35, hatch="///", zorder=4)
    axA.axvline(1, color=INK, lw=1.0, ls=(0, (4, 3)), zorder=5)
    axA.set_xscale("log"); axA.set_xlim(0.05, 300); axA.set_ylim(0, 500)
    axA.set_xticks([0.05, 0.2, 1, 5, 20, 100]); axA.set_xticklabels(["0.05", "0.2", "1", "5", "20", "100"])
    axA.set_yticks([0, 100, 200, 300, 400, 500])
    axA.set_xlabel("$Q$ / $df$"); axA.set_ylabel("Pairs")
    style_axes(axA, grid="y")
    h = [Rectangle((0, 0), 1, 1, fc="#BFD9EE", ec="none", label=f"Q \u2264 df: {len(dn):,}"),
         Rectangle((0, 0), 1, 1, fc="#1D4ED8", ec="white", lw=0.5, hatch="///",
                   label=f"Q > df: {len(up):,} (58.1%)")]
    axA.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, 1.0), frameon=False,
               handlelength=0.8, handleheight=0.8, handletextpad=0.35, labelspacing=0.25, fontsize=6.4)
    badge(axA, 5.2, 462, f"max Q/df = {q.qdf.max():.1f}\n(SE inflated {math.sqrt(q.qdf.max()):.1f}-fold)",
          color=INK, fs=6.0, va="top", ha="left")
    panel(axA, "A")

    # B fixed vs Q
    axB = fig.add_axes([0.590, 0.600, 0.370, 0.340])
    n_fixed = int((pr.p_fixed < 0.05).sum()); n_q = int((pr.pval < 0.05).sum())
    rows = [("Fixed effect", n_fixed, "#D8E6F3", "#2E6DA4", None),
            ("Q-inflated RE", n_q, "#F6D5C0", "#C2410C", "///")]
    for i, (lab, n, fc, ec, ht) in enumerate(rows):
        y = 1 - i
        axB.barh(y, n, height=0.46, color=fc, edgecolor=(ec if ht else "none"),
                 linewidth=(0.6 if ht else 0), hatch=ht, zorder=3)
        axB.plot([n, n], [y - 0.23, y + 0.23], color=ec, lw=1.2, zorder=4)
        axB.text(n + 8, y, f"{n}", ha="left", va="center", fontsize=8.6, color=INK, fontweight="bold")
    axB.set_yticks([0, 1]); axB.set_yticklabels(["Q-inflated RE", "Fixed effect"], fontsize=7.6)
    axB.set_xlim(0, 285); axB.set_ylim(-0.6, 1.6)
    axB.set_xticks([0, 100, 200]); axB.set_xlabel("Pairs, nominal P < 0.05")
    style_axes(axB, grid="x"); axB.tick_params(axis="y", length=0)
    badge(axB, 282, 1.52, "FDR < 0.05: 0 in both", color=CRIMSON, fs=6.6, ha="right", va="top", weight="bold")
    panel(axB, "B")

    # C Q P density
    axC = fig.add_axes([0.080, 0.080, 0.380, 0.340])
    qp = pd.read_csv(os.path.join(BASE, "200_revision_round4", "S13_presso_radial_full.csv")).Q_p.dropna().values
    axC.hist(qp, bins=np.arange(0, 1.02, 0.02), density=True, color="#B9E6E0",
             edgecolor="white", lw=0.3, zorder=3)
    axC.axhline(1, color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=2)
    axC.axvline(0.05, color=CORAL, lw=1.0, ls=(0, (3, 3)), zorder=4)
    axC.set_xlim(0, 1.0); axC.set_ylim(0, 4.55)
    axC.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); axC.set_yticks([0, 1, 2, 3, 4])
    axC.set_xlabel("Cochran Q P value"); axC.set_ylabel("Density")
    style_axes(axC, grid="y")
    badge(axC, 0.24, 4.40, "529 of 3,798 pairs\n(13.9%) with Q P < 0.05", color=INK, fs=6.0, va="top")
    panel(axC, "C")

    # D outlier screen
    axD = fig.add_axes([0.590, 0.080, 0.370, 0.340])
    counts = [("Q P < 0.05", 529), ("\u2265 1 MR-PRESSO", 120),
              ("\u2265 1 radial", 478), ("Re-estimated", 119)]
    for i, (lab, n) in enumerate(counts[::-1]):
        axD.plot([0, n], [i, i], color="#CBD5E1", lw=2.6, solid_capstyle="round", zorder=2)
        axD.scatter([n], [i], s=40, color="#0E7490", edgecolor="white", linewidth=0.8, zorder=5)
        axD.text(n + 10, i, f"{n}", va="center", ha="left", fontsize=6.8, color=INK, fontweight="bold")
    axD.set_yticks(range(4)); axD.set_yticklabels([c[0] for c in counts[::-1]], fontsize=6.2)
    axD.set_xlim(0, 620); axD.set_xticks([0, 200, 400, 600])
    axD.set_xlabel("Pairs (of 3,798)"); axD.set_ylim(-0.6, 3.6)
    style_axes(axD, grid="x"); axD.tick_params(axis="y", length=0, pad=4)
    panel(axD, "D")

    save(fig, "Figure4", 180, 180)
    print("F4", len(dn), len(up), n_fixed, n_q, round((qp < 0.05).mean() * 100, 1))


# =====================================================================  FIGURE 5
def fig5():
    Z = pd.read_csv(os.path.join(RES, "matrix_Z.csv"))
    cols = list(Z.columns[1:])
    Rm = Z[cols].corr(method="spearman")
    axis = {c: AX_OF[c] for c in cols}
    spec = {"K11_IBD_STRICT": "IBD", "K11_UC_STRICT2": "IBD", "K11_CD_STRICT2": "IBD",
            "K11_COELIAC": "Coeliac", "K11_IBS": "IBS", "L12_PSORIASIS": "Psoriasis",
            "L12_PSORI_VULG": "Psoriasis", "L12_ATOPIC": "Atopic", "L12_URTICARIA": "Urticaria",
            "L12_ACNE": "Acne", "L12_ROSACEANAS": "Rosacea", "F5_DEPRESSIO": "Mood",
            "KRA_PSY_ANXIETY_EXMORE": "Mood", "G6_MIGRAINE": "Migraine", "NAFLD": "Liver",
            "CIRRHOSIS_BROAD": "Liver", "T2D": "Metabolic", "E4_OBESITY": "Metabolic"}

    fig = plt.figure(figsize=(180 / 25.4, 172 / 25.4))

    # A 4x4
    axA = fig.add_axes([0.100, 0.560, 0.361, 0.378])
    M = np.zeros((4, 4))
    for i, a in enumerate(AXORDER):
        for j, b in enumerate(AXORDER):
            vals = [Rm.loc[x, y] for x in cols if axis[x] == a for y in cols if axis[y] == b and x != y]
            M[i, j] = np.mean(vals) if vals else np.nan
    np.fill_diagonal(M, [0.1842, 0.0558, 0.3523, 0.1500])
    im = axA.imshow(M, cmap="Blues", vmin=0, vmax=0.36, aspect="equal")
    for i in range(4):
        for j in range(4):
            axA.text(j, i, (f"{M[i,j]:.3f}" if M[i, j] < 0.01 else f"{M[i,j]:.2f}"), ha="center", va="center", fontsize=7.8,
                     color="white" if M[i, j] > 0.22 else "#2c3e50")
    axA.set_xticks(range(4)); axA.set_yticks(range(4))
    axA.set_xticklabels([AXLAB[a] for a in AXORDER], fontsize=7.0)
    axA.set_yticklabels([AXLAB[a] for a in AXORDER], fontsize=7.0)
    axA.tick_params(length=0)
    for s in axA.spines.values():
        s.set_visible(False)
    for i, a in enumerate(AXORDER):
        axA.plot([-0.60, -0.60], [i - 0.42, i + 0.42], color=AXC[a], lw=4, clip_on=False)
        axA.plot([i - 0.42, i + 0.42], [3.60, 3.60], color=AXC[a], lw=4, clip_on=False)
    caxA = fig.add_axes([0.469, 0.560, 0.009, 0.378])
    cb = fig.colorbar(im, cax=caxA, ticks=[0, 0.1, 0.2, 0.3])
    cb.ax.tick_params(labelsize=6.0, length=2.0, pad=1.5); cb.outline.set_visible(False)
    fig.text(0.4735, 0.545, "mean $r$", fontsize=6.0, ha="center", va="top")
    panel(axA, "A", x=-0.26, y=1.05)

    # B null
    axB = fig.add_axes([0.590, 0.560, 0.385, 0.350])
    null = pd.read_csv(os.path.join(BASE, "200_revision_round9", "axis_null_seed20261209.csv")).D_null.values
    obs = 0.093494
    pperm = (np.sum(null >= obs) + 1) / (len(null) + 1)
    axB.hist(null, bins=55, color="#CBD5E1", edgecolor="white", linewidth=0.25, zorder=3)
    axB.axvline(obs, color=CRIMSON, ls=(0, (4, 3)), lw=1.1, zorder=4)
    axB.set_xlabel("D under permuted axis labels"); axB.set_ylabel("Count")
    axB.text(0.04, 0.94, f"$D$ = {obs:.4f}\n$P_{{perm}}$ = {pperm:.4f}", transform=axB.transAxes,
             fontsize=7.0, va="top")
    axB.annotate("observed $D$", xy=(obs, axB.get_ylim()[1] * 0.15),
                 xytext=(obs + 0.012, axB.get_ylim()[1] * 0.40), fontsize=6.4, color=CRIMSON,
                 arrowprops=dict(arrowstyle="-", lw=0.7, color=CRIMSON))
    style_axes(axB, grid="y")
    panel(axB, "B", x=-0.16, y=1.04)

    # C strata
    axC = fig.add_axes([0.585, 0.080, 0.390, 0.370])
    groups = {"ss": [], "sd": [], "dd": []}
    for i, a in enumerate(cols):
        for b in cols[i + 1:]:
            r = Rm.loc[a, b]
            if axis[a] == axis[b] and spec[a] == spec[b]:
                groups["ss"].append(r)
            elif axis[a] == axis[b]:
                groups["sd"].append(r)
            else:
                groups["dd"].append(r)
    gdata = [groups["ss"], groups["sd"], groups["dd"]]
    gcolors = ["#9CC3E5", "#F0B27A", "#94A3B8"]
    rng2 = np.random.default_rng(1)
    for k, (vals, col) in enumerate(zip(gdata, gcolors)):
        x = np.full(len(vals), k) + rng2.uniform(-0.15, 0.15, len(vals))
        axC.scatter(x, vals, s=10, color=col, edgecolor="white", linewidth=0.3, zorder=3)
        axC.plot([k - 0.26, k + 0.26], [np.median(vals)] * 2, color=INK, lw=2.2, zorder=4)
    axC.axhline(np.mean(groups["dd"]), color=SLATE, ls=(0, (2, 2)), lw=0.8, zorder=1)
    axC.set_xticks([0, 1, 2])
    axC.set_xticklabels(["Same axis,\nsame spectrum", "Same axis,\ndiff. spectrum", "Different\naxes"], fontsize=6.8)
    axC.set_ylabel("Correlation of MR Z scores")
    axC.set_ylim(-0.13, 0.86); axC.set_xlim(-0.45, 2.45)
    for k, n in enumerate([len(groups["ss"]), len(groups["sd"]), len(groups["dd"])]):
        axC.text(k, 0.83, f"n = {n}", ha="center", va="top", fontsize=6.4, color=SLATE)
    style_axes(axC, grid="y")
    panel(axC, "D", x=-0.16, y=1.04)

    # D variance decomposition
    axD = fig.add_axes([0.165, 0.120, 0.285, 0.330])
    r2 = [("Spectrum + axis", 0.401, "#0B4F6C"),
          ("Spectrum only", 0.400, "#57AAB4"),
          ("Axis only", 0.081, "#94A3B8")]
    for i, (lab, v, col) in enumerate(r2[::-1]):
        axD.barh(i, v, height=0.50, color=col, edgecolor="none", zorder=3)
        axD.text(v + 0.012, i, f"{v:.3f}", va="center", ha="left", fontsize=6.6, color=INK)
    axD.set_yticks(range(3)); axD.set_yticklabels([r[0] for r in r2[::-1]], fontsize=6.4)
    axD.set_xlim(0, 0.50); axD.set_xticks([0, 0.2, 0.4])
    axD.set_xlabel("$R^2$ of the 12-spectrum model", fontsize=6.8)
    axD.set_ylim(-0.55, 2.55)
    style_axes(axD, grid="x"); axD.tick_params(axis="y", length=0, pad=2)
    panel(axD, "C", x=-0.42, y=1.06)

    save(fig, "Figure5", 180, 172)
    print("F5", M.round(3), pperm, [len(g) for g in gdata])


# =====================================================================  FIGURE 6
def fig6():
    d = pd.read_csv(os.path.join(BASE, "200_revision_round10", "D_sets_v22_R.csv"))
    lab_map = {"all 18": "All 18 endpoints",
               "remove 4 nested pairs": "Within-family pairs removed",
               "16 remove IBD + psoriasis vulgaris": "16-endpoint set",
               "exclude depression + anxiety": "\u2212 mood (16)",
               "exclude NAFLD + cirrhosis": "\u2212 liver (16)",
               "exclude both families": "\u2212 mood, liver (14)",
               "exclude Brain axis": "\u2212 brain (15)",
               "exclude Gut axis": "\u2212 gut (13)",
               "exclude Skin axis": "\u2212 skin (12)",
               "exclude Metabolic-liver axis": "\u2212 metabolic (14)",
               "12-spectrum reference combination": "One per spectrum (12)"}
    d["lab"] = d["set"].map(lab_map)
    assert d.lab.notna().all(), d[~d.lab.notna()]
    order = list(lab_map.values())
    d["o"] = d.lab.map({v: i for i, v in enumerate(order)})
    d = d.sort_values("o").reset_index(drop=True)

    fig = plt.figure(figsize=(180 / 25.4, 150 / 25.4))

    # A D forest
    axA = fig.add_axes([0.300, 0.400, 0.570, 0.520])
    yy = np.arange(len(d))[::-1]
    axA.add_patch(Rectangle((0.092, -0.6), 0.025, len(d) + 0.2, facecolor="#E2E8F0", edgecolor="none", zorder=0))
    axA.axvline(0.104, color=INK, ls=(0, (4, 3)), lw=0.9, zorder=1)
    axA.axvline(0, color=MUTED, ls=(0, (3, 3)), lw=0.7, zorder=1)
    ## All 48 one-endpoint-per-spectrum combinations: a thin range bar on the
    ## 12-spectrum row. The diamond marks the broadest-label reference.
    comb_path = os.path.join(RES, "Table30_12spectrum_combinations.csv")
    if os.path.exists(comb_path):
        comb = pd.read_csv(comb_path)
        y12 = yy[list(d.lab).index("One per spectrum (12)")]
        axA.plot([comb.D.min(), comb.D.max()], [y12, y12], color="#B45309", lw=1.1,
                 solid_capstyle="butt", zorder=2.5)
        axA.plot([comb.D.median()], [y12], marker="|", ms=4.5, color="#B45309",
                 mew=1.1, zorder=2.6)
    for yi, r in zip(yy, d.itertuples()):
        if r.set == "12-spectrum reference combination":
            axA.plot([r.boot_lo, r.boot_hi], [yi, yi], color="#8FA9BD", lw=2.4,
                     solid_capstyle="round", zorder=2)
            axA.plot(r.D, yi, marker="D", ms=5.6, mfc="white", mec=INK, mew=1.3, zorder=3)
        else:
            axA.plot([r.boot_lo, r.boot_hi], [yi, yi], color="#8FA9BD", lw=2.0,
                     solid_capstyle="round", zorder=2)
            axA.plot(r.D, yi, "o", ms=5.0, mfc="#2F5D7C", mec="#2F5D7C", zorder=3)
    axA.set_yticks(yy); axA.set_yticklabels(d.lab, fontsize=6.4)
    axA.set_xlim(-0.06, 0.18); axA.set_ylim(-0.7, len(d) - 0.3)
    axA.set_xticks([0, 0.05, 0.10, 0.15]); axA.set_xticklabels(["0.00", "0.05", "0.10", "0.15"], fontsize=6.4)
    axA.set_xlabel("D (95% bootstrap CI)")
    style_axes(axA, grid="x"); axA.tick_params(axis="y", length=0, pad=2)
    for yi, pv in zip(yy, d.P_perm):
        txt = f"{pv:.4f}" if pv < 0.01 else f"{pv:.3f}"
        axA.text(1.03, yi, txt, transform=axA.get_yaxis_transform(), ha="left", va="center",
                 fontsize=6.1, clip_on=False)
    axA.text(1.03, len(d) - 0.55, "$P_{perm}$", transform=axA.get_yaxis_transform(),
             ha="left", va="bottom", fontsize=6.7, clip_on=False)
    axA.text(0.085, len(d) - 0.55, "outcome-only\nbaseline 0.104", ha="right", va="bottom", fontsize=5.6)
    panel(axA, "A", x=-0.219, y=1.03)

    # B spectrum-combination distributions
    d12 = pd.read_csv(os.path.join(RES, "Table30_12spectrum_combinations.csv"))
    d13_path = os.path.join(RES, "Table31_13spectrum_combinations.csv")
    if not os.path.exists(d13_path):
        d13_path = os.path.join(BASE, "gh_clone", "02_results", "Table31_13spectrum_combinations.csv")
    d13 = pd.read_csv(d13_path)
    axB = fig.add_axes([0.300, 0.075, 0.570, 0.205])
    rng = np.random.default_rng(20261215)
    rows = [(d12.D.values, "12 spectra\n(48 combinations)", "#64748B"),
            (d13.D.values, "13 spectra\n(24 combinations)", "#0E7490")]
    for j, (vals, lab, col) in enumerate(rows):
        yj = j + rng.uniform(-0.13, 0.13, len(vals))
        axB.scatter(vals, yj, s=11, facecolor=col, edgecolor="white", linewidth=0.35,
                    alpha=0.85, zorder=3)
        med = float(np.median(vals))
        axB.plot([med, med], [j - 0.24, j + 0.24], color=INK, lw=1.2, zorder=4)
        axB.text(0.047, j + 0.27, f"median {med:+.3f}", ha="right", va="bottom",
                 fontsize=5.6, color=SLATE)
    axB.axvline(0, color=MUTED, ls=(0, (3, 3)), lw=0.8, zorder=1)
    axB.set_yticks([0, 1]); axB.set_yticklabels([r[1] for r in rows], fontsize=6.0)
    axB.set_ylim(-0.55, 1.55)
    axB.set_xlim(-0.030, 0.050); axB.set_xticks([-0.02, 0, 0.02, 0.04])
    axB.set_xticklabels(["-0.02", "0", "0.02", "0.04"], fontsize=6.2)
    axB.set_xlabel("D across spectrum combinations", fontsize=6.8)
    style_axes(axB, grid="x"); axB.tick_params(axis="y", length=0, pad=2)
    axB.text(0.047, 0.42, "28/48 < 0", ha="right", va="bottom", fontsize=5.8, color=SLATE)
    axB.text(0.047, 1.42, "24/24 > 0", ha="right", va="bottom", fontsize=5.8, color=SLATE)
    panel(axB, "B", x=-0.219, y=1.16)

    save(fig, "Figure6", 180, 150)
    print("F6", d[["lab", "D", "P_perm"]].to_string())


# =====================================================================  FIGURE 7
def fig7():
    t4 = pd.read_csv(os.path.join(RES, "Table4_coloc.csv"))
    t7 = pd.read_csv(os.path.join(RES, "v12", "Table7b_coloc_BF.csv"))
    scen_path = os.path.join(RES, "Table7_coloc_sensitivity.csv")
    t7d = pd.read_csv(scen_path) if os.path.exists(scen_path) else None

    gmap = t4.dropna(subset=["gene_name"]).drop_duplicates("gene")[["gene", "gene_name"]]
    gmap = gmap[gmap.gene_name != ""]
    full = t7.copy()
    full["pp"] = pd.to_numeric(full["PP.H4"], errors="coerce")
    full = full.merge(gmap, on="gene", how="left")
    full["gname"] = full.gene_name.fillna(full.gene)
    full["key"] = full.exposure.astype(str) + "|" + full.pheno.astype(str) + "|" + full.gene.astype(str)
    sfx = full.pheno.str.replace("K11_", "", regex=False).str.replace("L12_", "", regex=False)
    sfx = sfx.replace({"PSORI_VULG": "PV", "PSORIASIS": "PSO"})
    dupname = full.drop_duplicates("key").gname
    dupname = set(dupname[dupname.duplicated(keep=False)].tolist())
    full["lab"] = [g if g not in dupname else f"{g} ({s})" for g, s in zip(full.gname, sfx)]
    full["short"] = [("ENSG\u2026" + g[-4:]) if g.startswith("ENSG") else g for g in full.lab]

    fig = plt.figure(figsize=(180 / 25.4, 120 / 25.4))

    # A PP.H4
    axA = fig.add_axes([0.105, 0.130, 0.360, 0.750])
    c = full[np.isclose(full.p12, 1e-5)].sort_values("pp").tail(12).reset_index(drop=True)
    for i, r in c.iterrows():
        col = "#1D4ED8" if r.pp > 0.5 else "#64748B"
        axA.plot([0, r.pp], [i, i], color=lighten(col, 0.55), lw=2.4, solid_capstyle="round", zorder=2)
        if r.pp > 0.5:
            glow(axA, r.pp, i, col, s=55, n=2, alpha0=0.18, z=3)
        axA.scatter([r.pp], [i], s=36, facecolor=("#1D4ED8" if r.pp > 0.5 else "white"),
                    edgecolor=col, marker=("o" if r.pp > 0.5 else "s"), linewidth=1.0, zorder=5)
        axA.text(r.pp + 0.022, i, f"{r.pp:.2f}", va="center", ha="left", fontsize=6.0, color=INK)
    axA.axvline(0.5, color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=1)
    axA.set_yticks(range(len(c))); axA.set_yticklabels(c.short, fontsize=6.8)
    axA.set_xlim(0, 1.14); axA.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    axA.set_xlabel("PP.H4 (p12 = 1e-5)")
    axA.set_ylim(-0.7, len(c) - 0.3)
    style_axes(axA, grid="x"); axA.tick_params(axis="y", length=0)
    axA.text(0.0, 1.015, "12 selected at p12 = 1e-4; shown at 1e-5", transform=axA.transAxes,
             fontsize=5.5, color=SLATE, va="bottom", ha="left")
    panel(axA, "A", x=-0.26, y=1.04)

    # B prior heat map
    axB = fig.add_axes([0.555, 0.130, 0.360, 0.750])
    top5 = c.sort_values("pp", ascending=False).key.head(5).tolist()
    priors = [1e-6, 1e-5, 1e-4, 1e-3]
    rows_lab, mat = [], np.full((len(top5), 6), np.nan)
    for i, k in enumerate(top5):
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
    cmap = mpl.colors.LinearSegmentedColormap.from_list("pp", ["#EDF4FA", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"])
    norm = mpl.colors.Normalize(0, 1)
    axB.imshow(np.ma.masked_invalid(mat), cmap=cmap, norm=norm, aspect="auto", zorder=1)
    for j in range(1, 6):
        axB.axvline(j - 0.5, color="white", lw=0.9, zorder=2)
    for i in range(1, len(rows_lab)):
        axB.axhline(i - 0.5, color="white", lw=0.9, zorder=2)
    axB.add_patch(Rectangle((-0.5, -0.5), 6, len(rows_lab), fill=False, lw=0.6, edgecolor=MUTED, zorder=3))
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isfinite(mat[i, j]):
                axB.text(j, i, f"{mat[i,j]:.2f}", ha="center", va="center", fontsize=6.0,
                         color=text_on(cmap(norm(mat[i, j]))), zorder=3)
    axB.set_xticks(range(6))
    axB.set_xticklabels(["1e-6", "1e-5", "1e-4", "1e-3", "drop\nSNP", "\u00b1250\nkb"], fontsize=6.4)
    axB.set_yticks(range(len(rows_lab))); axB.set_yticklabels(rows_lab, fontsize=6.6)
    axB.set_xlim(-0.5, 5.5); axB.set_ylim(len(rows_lab) - 0.5, -1.05)
    axB.tick_params(length=0)
    for s in axB.spines.values():
        s.set_visible(False)
    axB.axvline(3.5, color=INK, lw=1.1, zorder=4)
    axB.text(1.5, -0.78, "prior p12", ha="center", va="center", fontsize=6.3, color=SLATE)
    axB.text(4.5, -0.78, "robustness\n(p12 = 1e-4)", ha="center", va="center", fontsize=6.0,
             color=SLATE, linespacing=1.25)
    axB.set_xlabel("Prior p12 / sensitivity scenario", labelpad=6, fontsize=6.3)
    panel(axB, "B", x=-0.28, y=1.05)
    cax = fig.add_axes([0.930, 0.300, 0.011, 0.400])
    mpl.colorbar.ColorbarBase(cax, cmap=cmap, norm=norm, orientation="vertical", ticks=[0, 0.5, 1.0])
    cax.tick_params(labelsize=5.4, length=1.6, pad=1.6)
    fig.text(0.9355, 0.273, "PP.H4", fontsize=5.8, ha="center", va="center")
    for s in cax.spines.values():
        s.set_linewidth(0.5); s.set_color(MUTED)

    save(fig, "Figure7", 180, 120)
    print("F7", c[["short", "pp", "BF43"]].head(3).to_string(), np.round(mat, 2))


# =====================================================================  FIGURE 8
def fig8():
    rv = pd.read_csv(os.path.join(RES, "reverse_MR_results_v15.csv"))
    rv = rv[rv.beta.notna()].copy()
    ## Five pair labels repeat another label's instrument set; plotting them would
    ## stack identical points, so the forest shows only the 19 distinct estimates.
    rv = rv.drop_duplicates(subset=["pheno", "beta", "se", "p"]).reset_index(drop=True)
    rv["lci"] = rv.beta - 1.96 * rv.se; rv["uci"] = rv.beta + 1.96 * rv.se
    rv["axis"] = rv.pheno.map(AX_OF).replace({"Metabolic-liver": "Metab"})
    rv["lab"] = [f"{PH_LAB.get(p, p)} \u2192 {tax_short(e)}" for p, e in zip(rv.pheno, rv.exposure)]
    rv = rv.sort_values("beta").reset_index(drop=True)

    lo = pd.read_csv(os.path.join(BASE, "200_revision_round9", "leave_one_out_D.csv"))
    full = float(lo.loc[lo.analysis == "full", "value"].iloc[0])
    taxa = lo[lo.analysis.str.startswith("leave_taxon")].value.values
    epi = lo[lo.analysis.str.startswith("leave_endpoint")].copy()
    epi["D"] = epi.value

    fig = plt.figure(figsize=(180 / 25.4, 158 / 25.4))

    # A reverse forest: label strip + forest, outer width matches the B+C row below
    axLab = fig.add_axes([0.000, 0.575, 0.145, 0.310])
    axLab.set_xlim(0, 1); axLab.set_ylim(-0.7, len(rv) - 0.3)
    for s in axLab.spines.values():
        s.set_visible(False)
    axLab.set_xticks([]); axLab.set_yticks([])
    axA = fig.add_axes([0.150, 0.575, 0.810, 0.310])
    for i, r in rv.iterrows():
        c = AXC[r.axis]
        is_wald = str(r.method).lower().startswith("wald")
        axA.plot([r.lci, r.uci], [i, i], color=lighten(c, 0.55), lw=1.8, solid_capstyle="round", zorder=2)
        axA.scatter([r.beta], [i], s=26, marker=AX_MARKER[r.axis],
                    facecolor=("white" if is_wald else c), edgecolor=(c if is_wald else "white"),
                    linewidth=(0.9 if is_wald else 0.7), zorder=5)
        axLab.text(1.0, i, r.lab, ha="right", va="center", fontsize=5.3, color=INK)
        plab = f"{r.p:.1e}" if r.p < 0.01 else (f"{r.p:.3f}" if r.p < 0.1 else f"{r.p:.2f}")
        axA.text(1.02, i, plab, transform=axA.get_yaxis_transform(), va="center", ha="left",
                 fontsize=5.8, color=SLATE)
    axA.text(1.02, len(rv) - 0.4, "P", transform=axA.get_yaxis_transform(), ha="left",
             va="bottom", fontsize=6.6, fontweight="bold")
    axA.axvline(0, color=MUTED, lw=0.9, ls=(0, (3, 3)), zorder=1)
    axA.set_yticks([])
    axA.set_xlim(-0.34, 0.38); axA.set_xticks([-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3])
    axA.set_xlabel("Reverse MR estimate (SD taxon per log-odds)", fontsize=6.6, labelpad=1.5)
    axA.set_ylim(-0.7, len(rv) - 0.3)
    style_axes(axA, grid="x"); axA.tick_params(axis="y", length=0, pad=2)
    h = [Line2D([0], [0], marker="o", color="none", markerfacecolor=GUT, markeredgecolor="white",
                markersize=4.8, label="IVW"),
         Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor=GUT,
                markersize=4.8, label="Wald ratio")]
    axA.legend(handles=h, loc="upper left", bbox_to_anchor=(0.0, 1.02), ncol=2, frameon=False,
               fontsize=5.6, handletextpad=0.3, columnspacing=1.0)
    panel(axLab, "A", x=0.0, y=1.02)

    # B taxon LOO
    axB = fig.add_axes([0.150, 0.080, 0.380, 0.395])
    axB.hist(taxa, bins=34, color="#BFD9EE", edgecolor="white", lw=0.4, zorder=3)
    axB.axvline(full, color=INK, ls=(0, (4, 3)), lw=1.1, zorder=4)
    axB.set_xlabel("D after removing one taxon")
    axB.set_ylabel("Taxa (of 211)")
    style_axes(axB, grid="y")
    axB.text(0.03, 0.96, f"range {taxa.min():.4f}–{taxa.max():.4f}\ndashed: full-matrix $D$", transform=axB.transAxes,
             fontsize=6.2, va="top")
    panel(axB, "B", x=-0.20, y=1.04)

    # C endpoint LOO
    axC = fig.add_axes([0.555, 0.080, 0.405, 0.395])
    epi["axis"] = epi.label.map(AX_OF)
    epi["lab"] = epi.label.map(PH_LAB)
    epi = epi.sort_values("D").reset_index(drop=True)
    for i, r in epi.iterrows():
        axC.plot([full, r.D], [i, i], color="#CBD5E1", lw=2.0, solid_capstyle="round", zorder=1)
        axC.plot(r.D, i, "o", ms=4.6, color=AXC[r.axis], zorder=3)
    axC.axvline(full, color=INK, ls=(0, (4, 3)), lw=1.0, zorder=2)
    axC.set_yticks(range(len(epi))); axC.set_yticklabels(epi.lab, fontsize=5.4)
    for tick, a in zip(axC.get_yticklabels(), epi.axis):
        tick.set_color(AXC[a])
    axC.set_xlim(0.055, 0.135); axC.set_xticks([0.06, 0.08, 0.10, 0.12])
    axC.set_xlabel("D after removing one endpoint", fontsize=6.6)
    axC.set_ylim(-0.7, len(epi) - 0.3)
    style_axes(axC, grid="x"); axC.tick_params(axis="y", length=0, pad=2)
    panel(axC, "C", x=-0.42, y=1.04)

    save(fig, "Figure8", 180, 158)
    print("F8", len(rv), taxa.min(), taxa.max(), epi.D.min(), epi.D.max(),
          epi.iloc[0].lab, epi.iloc[-1].lab)


if __name__ == "__main__":
    fig1(); fig2(); fig3(); fig4(); fig5(); fig6(); fig7(); fig8()
    print("ALL DONE")


