# -*- coding: utf-8 -*-
import os, sys, shutil
sys.path.insert(0, r"E:\学弟的专刊投稿\cross_axis_MR\200_revision_round12")
import make_figs_v25 as m
import fig_style_v9 as fs
OUT = r"E:\学弟的专刊投稿\cross_axis_MR\v36_第六轮修订版\_work36\figs36"
os.makedirs(OUT, exist_ok=True)
fs.OUT = OUT; m.OUT = OUT

src = open(r"E:\学弟的专刊投稿\cross_axis_MR\200_revision_round12\make_fig1_v4.py", encoding="utf-8").read()
# change y limit for error bars
src = src.replace('axA.set_yscale("log"); axA.set_ylim(1, 720)', 'axA.set_yscale("log"); axA.set_ylim(1, 900)')
from matplotlib.ticker import NullFormatter
src = src.replace('axC.set_xticklabels(["1.00", "1.25", "1.50", "2.00"], fontsize=5.2)', '''axC.set_xticklabels(["1.00", "1.25", "1.50", "2.00"], fontsize=5.2)
    axC.xaxis.set_minor_formatter(__import__("matplotlib.ticker", fromlist=["NullFormatter"]).NullFormatter())''')
# replace label block with CI-aware labels and add error bars
old = '''    for i in range(3):
        axA.text(x[i] - 0.19, obs[i] * 1.18, f"{obs[i]:g}", ha="center", va="bottom",
                 fontsize=6.4, color=m.INK, fontweight="bold", zorder=10)
        axA.text(x[i] + 0.19, exp[i] * 1.18, f"{exp[i]:g}", ha="center", va="bottom",
                 fontsize=5.8, color=m.SLATE, zorder=10)
    handles = [Rectangle((0, 0), 1, 1, fc="#0E7490", ec="none"),'''
new = '''    ci_lo = [145, 15, 0]; ci_hi = [200, 35, 8]
    for i in range(3):
        xc = x[i] - 0.19
        lo = max(ci_lo[i], 0.92); hi = ci_hi[i]
        axA.plot([xc, xc], [lo, hi], color=m.INK, lw=0.95, zorder=9)
        axA.plot([xc - 0.075, xc + 0.075], [hi, hi], color=m.INK, lw=0.95, zorder=9)
        if ci_lo[i] > 0:
            axA.plot([xc - 0.075, xc + 0.075], [lo, lo], color=m.INK, lw=0.95, zorder=9)
        else:
            axA.annotate("", xy=(xc, 0.92), xytext=(xc, 1.55),
                         arrowprops=dict(arrowstyle="-|>", color=m.INK, lw=0.95, mutation_scale=7), zorder=9)
            axA.text(xc + 0.085, 4.6, "0–8", ha="left", va="center", fontsize=5.0, color=m.SLATE, zorder=11)
        axA.text(xc, max(obs[i], hi) * 1.13, f"{obs[i]:g}", ha="center", va="bottom",
                 fontsize=6.4, color=m.INK, fontweight="bold", zorder=10)
        axA.text(x[i] + 0.19, exp[i] * 1.18, f"{exp[i]:g}", ha="center", va="bottom",
                 fontsize=5.8, color=m.SLATE, zorder=10)
    axA.text(0.99, 0.98, "whiskers: 95% CI", transform=axA.transAxes, ha="right", va="top",
             fontsize=5.2, color=m.SLATE)
    handles = [Rectangle((0, 0), 1, 1, fc="#0E7490", ec="none"),'''
assert old in src
src = src.replace(old, new)
# save to v36 name
src = src.replace('m.save(fig, "Figure1", 184, 122.7)', 'm.save(fig, "Figure1", 184, 122.7)')
# strip main block so we can exec
src = src.split('if __name__ == "__main__":')[0]
ns = {"__name__": "fig1_v36"}
exec(compile(src, "make_fig1_v36_exec.py", "exec"), ns)
ns["fig1_v3"]()
# rename outputs
for ext in [".png", ".pdf"]:
    os.replace(os.path.join(OUT, "Figure1" + ext), os.path.join(OUT, "Figure1_v36" + ext))
print("fig1 done", os.listdir(OUT))


