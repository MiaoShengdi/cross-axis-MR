# -*- coding: utf-8 -*-
"""Unified 2026 visual system for the cross-axis MR manuscript (v9).
Soft depth, saturated but restrained colour, Arial, 300 dpi.
"""
import os, math
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import patches as mpatches
from matplotlib.path import Path
from matplotlib.patches import PathPatch, FancyBboxPatch, Polygon, Rectangle, Circle
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.ticker import FuncFormatter, LogLocator
from matplotlib.transforms import ScaledTranslation
from matplotlib.lines import Line2D

BASE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
OUT  = os.path.join(BASE, "03_figures", "v9")
os.makedirs(OUT, exist_ok=True)

# ---------------- palette ----------------
INK    = "#0F172A"
SLATE  = "#475569"
MUTED  = "#64748B"
MIST   = "#E2E8F0"
PAPER  = "#FFFFFF"
GRID   = "#E8EEF5"
# Colour-blind-safe, WCAG-AA-on-white categorical palette.
# Red and green are deliberately absent; colour is always paired with a shape,
# hatch or direct label so that no figure depends on hue alone.
GUT    = "#007C89"
SKIN   = "#2563EB"
BRAIN  = "#6D28D9"
METAB  = "#B45309"
CORAL  = "#C2410C"
CRIMSON= "#86198F"
NAVY   = "#153B5B"
TEAL_D = "#0B4F6C"
AXC = {"Gut": GUT, "Skin": SKIN, "Brain": BRAIN, "Metab": METAB,
       "Metabolic-liver": METAB, "Metabolic": METAB}
# Redundant encodings: each axis has a marker, a text glyph and a hatch.
AX_MARKER = {"Gut": "o", "Skin": "s", "Brain": "^", "Metab": "D",
             "Metabolic-liver": "D", "Metabolic": "D"}
AX_GLYPH  = {"Gut": "\u25cf", "Skin": "\u25a0", "Brain": "\u25b2", "Metab": "\u2666",
             "Metabolic-liver": "\u2666", "Metabolic": "\u2666"}
AX_HATCH  = {"Gut": "", "Skin": "///", "Brain": "...", "Metab": "xxx",
             "Metabolic-liver": "xxx", "Metabolic": "xxx"}

def hexrgb(h):
    return np.array(to_rgb(h))

def mix(c1, c2, t):
    a, b = hexrgb(c1), hexrgb(c2)
    return tuple(a + (b - a) * t)

def lighten(c, t=0.5):
    return mix(c, "#FFFFFF", t)

def darken(c, t=0.25):
    return mix(c, "#000000", t)

def _rel_lum(c):
    rgb = np.array(to_rgb(c))
    rgb = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    return float(0.2126 * rgb[0] + 0.7152 * rgb[1] + 0.0722 * rgb[2])

def contrast_ratio(a, b="#FFFFFF"):
    la, lb = _rel_lum(a), _rel_lum(b)
    hi, lo = max(la, lb), min(la, lb)
    return (hi + 0.05) / (lo + 0.05)

def text_on(bg, light="#FFFFFF", dark=INK):
    """Pick the text colour with the higher WCAG contrast against bg."""
    return light if contrast_ratio(bg, light) >= contrast_ratio(bg, dark) else dark

def cmap_from(colors, name="cm"):
    return LinearSegmentedColormap.from_list(name, colors)

# ---------------- global style ----------------
plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 7.2,
    "axes.labelsize": 8.0,
    "axes.titlesize": 8.0,
    "xtick.labelsize": 7.0,
    "ytick.labelsize": 7.0,
    "legend.fontsize": 6.8,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.8,
    "axes.edgecolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "text.color": INK,
    "axes.labelcolor": INK,
    "savefig.facecolor": PAPER,
    "figure.facecolor": PAPER,
})

def style_axes(ax, grid="y", spines=("left", "bottom"), lw=0.8):
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(s in spines)
        if s in spines:
            ax.spines[s].set_linewidth(lw)
            ax.spines[s].set_color(INK)
    ax.tick_params(direction="out", length=3.0, width=0.75, colors=INK, pad=2.2)
    if grid == "y":
        ax.yaxis.grid(True, color=GRID, lw=0.65, ls=(0, (3, 3)), zorder=0)
        ax.xaxis.grid(False)
    elif grid == "x":
        ax.xaxis.grid(True, color=GRID, lw=0.65, ls=(0, (3, 3)), zorder=0)
        ax.yaxis.grid(False)
    elif grid == "both":
        ax.grid(True, color=GRID, lw=0.65, ls=(0, (3, 3)), zorder=0)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)

def panel(ax, letter, x=-0.10, y=1.045, size=13.5):
    ax.text(x, y, letter, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=size, fontweight="bold", color=INK, zorder=30,
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.9))

def soft_shadow(ax, x, y, s=1.0, color=INK, alpha=0.10, z=1):
    ax.scatter([x], [y], s=60*s, color=color, alpha=alpha, linewidth=0, zorder=z)

def glow(ax, x, y, color, s=120, n=3, alpha0=0.22, z=4):
    for k in range(n, 0, -1):
        ax.scatter([x], [y], s=s*(1.9**(k-1)), color=color,
                   alpha=alpha0/(k*1.2), linewidth=0, zorder=z)

def rounded_rect(ax, xy, w, h, color, ec="none", lw=0, rad=0.02, z=3, alpha=1.0):
    p = FancyBboxPatch(xy, w, h, boxstyle=f"round,pad=0,rounding_size={rad}",
                       linewidth=lw, edgecolor=ec, facecolor=color, zorder=z, alpha=alpha)
    ax.add_patch(p)
    return p

def badge(ax, x, y, text, color=INK, fc="white", ec="#D7E0EA", fs=6.6,
          ha="left", va="top", weight="normal", pad=3.2, box=False):
    kw = {}
    if box:
        kw["bbox"] = dict(boxstyle=f"round,pad={pad/10},rounding_size=0.25",
                          fc=fc, ec=ec, lw=0.6)
    ax.text(x, y, text, ha=ha, va=va, fontsize=fs, color=color,
            fontweight=weight, zorder=20, linespacing=1.15, **kw)

def bar2p5d(ax, x, h, w, color, bottom=0.0, z=3, alpha=1.0,
            shadow=True, cap=True, ec="none", lw=0.0, hatch=None):
    """Vertical bar with a soft drop shadow and a luminous cap (2.5D)."""
    if shadow:
        ax.bar(x + w*0.055, h, w, bottom=bottom, color=INK, alpha=0.07,
               linewidth=0, zorder=z-1, align="center")
    ax.bar(x, h, w, bottom=bottom, color=color, alpha=alpha,
           linewidth=lw, edgecolor=ec, hatch=hatch, zorder=z, align="center")
    if cap:
        ax.plot([x-w/2*0.92, x+w/2*0.92], [bottom+h, bottom+h],
                color="white", lw=1.1, alpha=0.55, zorder=z+1,
                solid_capstyle="round")

def hbar2p5d(ax, y, w, h, color, left=0.0, z=3, shadow=True, cap=True):
    if shadow:
        ax.barh(y - h*0.06, w, h, left=left, color=INK, alpha=0.07,
                linewidth=0, zorder=z-1)
    ax.barh(y, w, h, left=left, color=color, linewidth=0, zorder=z)
    if cap:
        ax.plot([left+w, left+w], [y-h/2*0.9, y+h/2*0.9],
                color="white", lw=1.0, alpha=0.55, zorder=z+1,
                solid_capstyle="round")

def save(fig, name, w_mm, h_mm):
    png = os.path.join(OUT, f"{name}.png")
    pdf = os.path.join(OUT, f"{name}.pdf")
    fig.savefig(png, dpi=300, bbox_inches=None, facecolor=PAPER)
    fig.savefig(pdf, bbox_inches=None, facecolor=PAPER, format="pdf")
    plt.close(fig)
    print("saved", png)

# ---------------- labels ----------------
PH_LAB = {
    "K11_IBS":"IBS", "K11_IBD_STRICT":"IBD", "K11_UC_STRICT2":"UC",
    "K11_CD_STRICT2":"CD", "K11_COELIAC":"Coeliac",
    "L12_ATOPIC":"Atopic", "L12_PSORIASIS":"Psoriasis", "L12_PSORI_VULG":"Psor. vulg.",
    "L12_URTICARIA":"Urticaria", "L12_ACNE":"Acne", "L12_ROSACEANAS":"Rosacea",
    "F5_DEPRESSIO":"Depression", "KRA_PSY_ANXIETY_EXMORE":"Anxiety",
    "G6_MIGRAINE":"Migraine", "NAFLD":"NAFLD", "CIRRHOSIS_BROAD":"Cirrhosis",
    "T2D":"T2D", "E4_OBESITY":"Obesity"
}
AX_OF = {
    "K11_IBS":"Gut","K11_IBD_STRICT":"Gut","K11_UC_STRICT2":"Gut","K11_CD_STRICT2":"Gut",
    "K11_COELIAC":"Gut","L12_ATOPIC":"Skin","L12_PSORIASIS":"Skin","L12_PSORI_VULG":"Skin",
    "L12_URTICARIA":"Skin","L12_ACNE":"Skin","L12_ROSACEANAS":"Skin",
    "F5_DEPRESSIO":"Brain","KRA_PSY_ANXIETY_EXMORE":"Brain","G6_MIGRAINE":"Brain",
    "NAFLD":"Metab","CIRRHOSIS_BROAD":"Metab","T2D":"Metab","E4_OBESITY":"Metab"
}

def tax_short(x):
    x = str(x)
    reps = [
        ("RuminococcaceaeUCG", "R.UCG"), ("Ruminococcaceae", "R."),
        ("Ruminococcus", "R."), ("Eubacteriumfissicatenagroup", "Eub. fissi."),
        ("CandidatusSoleaferrea", "Cand. Solea."),
        ("LachnospiraceaeNC2004group", "Lachno. NC2004"),
        ("Enterobacteriaceae", "Enterobact."), ("Butyricimonas", "Butyricim."),
        ("Negativicutes", "Negativic."), ("Selenomonadales", "Selenom."),
        ("Veillonellaceae", "Veillonell."), ("MollicutesRF9", "Molli. RF9"),
        ("FamilyXIIIAD3011group", "Family XIII AD3011"),
        ("FamilyXIII", "Family XIII"), ("AD3011group", ""),
        ("Bacteroidaceae", "Bacteroidaceae"),
    ]
    for a,b in reps:
        x = x.replace(a,b)
    return x.lstrip(".")
