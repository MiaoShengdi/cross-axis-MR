# -*- coding: utf-8 -*-
import os, sys
sys.path.insert(0, r"E:\学弟的专刊投稿\cross_axis_MR\200_revision_round12")
import make_figs_v25 as m
import fig_style_v9 as fs
OUT = r"E:\学弟的专刊投稿\cross_axis_MR\v36_第六轮修订版\_work36\figs36"
os.makedirs(OUT, exist_ok=True); fs.OUT = OUT; m.OUT = OUT
src = open(r"E:\学弟的专刊投稿\cross_axis_MR\200_revision_round12\make_fig6_onerow_v4.py", encoding="utf-8").read()
src = src.replace('os.path.join(BASE, "200_revision_round10", "D_sets_v22_R.csv")', repr(r"E:\学弟的专刊投稿\cross_axis_MR\200_revision_round10\D_sets_v35_R.csv"))
src = src.replace('d13_path = os.path.join(BASE, "gh_clone", "02_results", "Table31_13spectrum_combinations.csv")', 'd13_path = r"E:\\学弟的专刊投稿\\cross_axis_MR\\v36_第六轮修订版\\_work36\\results\\Table31_13spectrum_combinations_withP.csv"')
src = src.replace('axA.set_xlim(-0.06, 0.20)', 'axA.set_xlim(-0.06, 0.245)')
src = src.replace('axA.set_xticks([0, 0.05, 0.10, 0.15])', 'axA.set_xticks([0, 0.05, 0.10, 0.15, 0.20])')
src = src.replace('axA.set_xticklabels(["0.00", "0.05", "0.10", "0.15"], fontsize=6.0)', 'axA.set_xticklabels(["0.00", "0.05", "0.10", "0.15", "0.20"], fontsize=6.0)')
src = src.replace('axA.text(0.195, yi, txt', 'axA.text(0.242, yi, txt')
src = src.replace('axA.text(0.195, len(d) - 0.55, "$P_{perm}$"', 'axA.text(0.242, len(d) - 0.55, "$P_{perm}$"')
src = src.replace('"outcome-only\\nbaseline 0.104"', '"raw outcome-only\\nbaseline 0.104"')
src = src.replace('m.save(fig, "Figure6_onerow", 180, 112)', 'm.save(fig, "Figure6_v36", 180, 112)')
src = src.split('if __name__ == "__main__":')[0]
ns={"__name__":"fig6_v36"}; exec(compile(src,"make_fig6_v36_exec.py","exec"), ns); ns["fig6_onerow_v4"]()
print("fig6 done",os.listdir(OUT))
