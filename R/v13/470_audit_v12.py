# -*- coding: utf-8 -*-
"""Cross-check v12 package: numbers vs results, figures, supplement, code, documents."""
import os, re, glob, io
import pandas as pd
import numpy as np
from docx import Document
from PIL import Image
import openpyxl

BASE = r"E:\学弟的专刊投稿\cross_axis_MR"
R12 = os.path.join(BASE, "02_results", "v12")
PKG = os.path.join(BASE, "BRR_v12_投稿版")
FIG = os.path.join(BASE, "03_figures", "v12")
rep = []
def add(s=""): rep.append(s)

def num_line(name, val, expect=None, ok=None):
    tag = "" if ok is None else ("  [OK]" if ok else "  [!!]")
    add(f"- {name}: {val}" + (f" (稿中写 {expect})" if expect is not None else "") + tag)

# ---------------- 1. numbers from result tables ----------------
prim = pd.read_csv(os.path.join(R12, "MR_primary.csv"))
p = prim["pval"].astype(float)
add("## 1 结果表复算")
num_line("P<0.05 / <0.01 / <0.001", f"{(p<0.05).sum()} / {(p<0.01).sum()} / {(p<0.001).sum()}", "172 / 24 / 3",
         (p<0.05).sum()==172 and (p<0.01).sum()==24 and (p<0.001).sum()==3)
add(f"- 最小 P: {p.min():.3e}（稿：2.38e-4）")
qcol = "Q" if "Q" in prim.columns else None
if qcol:
    q = prim[qcol].astype(float); df = prim["Q_df"].astype(float)
    num_line("Q>df 对数", f"{(q>df).sum():,}", "2,208", (q>df).sum()==2208)
if "se_inflation" in prim.columns:
    si = prim["se_inflation"].astype(float)
    add(f"- SE 膨胀：中位 {si.median():.4f}，99 分位 {si.quantile(0.99):.3f}，最大 {si.max():.2f}（稿：1.054 / 1.99 / 15.2）")
if "OR" in prim.columns:
    add(f"- OR 中位 {prim['OR'].median():.3f}，IQR {prim['OR'].quantile(.25):.3f}–{prim['OR'].quantile(.75):.3f}（稿：0.995，0.951–1.039）")
# lambda
chi2 = None
if "b" in prim.columns and "se" in prim.columns:
    z = prim["b"].astype(float)/prim["se"].astype(float)
    lam = np.median(z**2)/0.4549364
    add(f"- λGC 复算（固定效应 z）: {lam:.4f}（稿：0.737；若用膨胀后 SE 会偏低，属预期）")

tost = pd.read_csv(os.path.join(R12, "Table29b_tost_summary.csv"))
add(f"- TOST 汇总表列: {list(tost.columns)}")
add("  " + tost.to_string(index=False).replace("\n", "\n  "))

pw = pd.read_csv(os.path.join(R12, "Table28b_power_fixedOR.csv"))
add(f"- 固定 OR 功效表: {list(pw.columns)}")
add("  " + pw.head(8).to_string(index=False).replace("\n", "\n  "))

col = pd.read_csv(os.path.join(R12, "Table7b_coloc_BF.csv"))
diag = pd.read_csv(os.path.join(R12, "Table7c_coloc_topSNP_diag.csv"))
dd = pd.read_csv(os.path.join(R12, "Table7d_coloc_scenarios_p12e5.csv"))
add(f"- 共定位 BF 表 {col.shape}，列: {list(col.columns)[:8]}")
add(f"- lead 变异诊断 {diag.shape}；场景表 {dd.shape}")

rev = pd.read_csv(os.path.join(BASE, "02_results", "reverse_MR_results.csv"))
nom = pd.read_csv(os.path.join(BASE, "03_figures", "Table1_candidate_pairs_v12.csv"))[["exposure","pheno"]]
mrev = rev.merge(nom, on=["exposure","pheno"], how="inner")
mrev = mrev[mrev["method"].notna() & mrev["beta"].notna()]
add(f"- 反向 MR：24 对中可估 {len(mrev)} 对（稿：17），P 范围 {mrev['p'].min():.3f}–{mrev['p'].max():.3f}（稿：0.053–0.98）")

d = pd.read_csv(os.path.join(R12, "Table_S4I_D_by_phenotype_set.csv"))
add(f"- D 逐集表 {d.shape}，列: {list(d.columns)}")
add("  " + d.head(9).to_string(index=False).replace("\n", "\n  "))

raps = pd.read_csv(os.path.join(R12, "Table8b_raps_nominal_pairs.csv"))
add(f"- RAPS 名义对表 {raps.shape}，列: {list(raps.columns)}")

est = pd.read_csv(os.path.join(R12, "Table9_robust_estimators_v12.csv"))
add(f"- 稳健估计表 {est.shape}，列: {list(est.columns)}")

# ---------------- 2. manuscript text check ----------------
add("\n## 2 稿件文本与表的一致性")
docs = {
    "EN": os.path.join(PKG, "cross_axis_MR_BRR_英文稿_v12.docx"),
    "ZH": os.path.join(PKG, "cross_axis_MR_BRR_中文稿_v12.docx"),
}
texts = {}
for k, f in docs.items():
    dd_ = Document(f)
    texts[k] = "\n".join(pp.text for pp in dd_.paragraphs)
    add(f"- {k}: 段落 {len(dd_.paragraphs)}，内嵌图 {len(dd_.inline_shapes)}")

MUST = {
    "EN": ["172", "24 reached P < 0.01", "0.0935", "0.1029", "0.0007", "0,0935", "BF43", "0/12", "17", "0.089", "0.76",
           "14.9%", "33.8%", "50.3%", "2,208", "1.054", "3,960"],
    "ZH": ["172", "0.0935", "0.1029", "BF43", "0/12", "0.089", "0.76", "14.9%", "33.8%", "50.3%", "2,208", "1.054", "3,960"],
}
STALE = ["4,911", "166", "2,226", "0.735", "0.847", "34.4%", "0.61 ", "19 estimable", "19 个可估", "模拟同行评议", "internal simulated"]
for k in docs:
    miss = [s for s in MUST[k] if s not in texts[k]]
    stale = [s for s in STALE if s in texts[k]]
    add(f"- {k} 缺失关键值: {miss if miss else '无'}；残留旧值: {stale if stale else '无'}")

# ---------------- 3. figures ----------------
add("\n## 3 图版")
for stem in ["Figure1", "Figure2", "Figure3", "Figure4", "FigureS1", "FigureS2", "FigureS3", "FigureS4", "FigureS5", "FigureS6"]:
    png = os.path.join(FIG, stem + ".png"); pdf = os.path.join(FIG, stem + ".pdf")
    ok_png = os.path.exists(png); ok_pdf = os.path.exists(pdf)
    info = ""
    if ok_png:
        im = Image.open(png)
        dpi = im.info.get("dpi", (0, 0))
        info = f"{im.size[0]}×{im.size[1]} px, dpi={tuple(round(x) for x in dpi)}"
    add(f"- {stem}: PNG {'有' if ok_png else '缺'} / PDF {'有' if ok_pdf else '缺'}；{info}")

# ---------------- 4. supplement workbook ----------------
add("\n## 4 补充表")
xl = os.path.join(PKG, "Supplementary_Tables_S1-S13_v12.xlsx")
wb = openpyxl.load_workbook(xl, read_only=True)
add(f"- 工作表: {wb.sheetnames}")
for ws in wb.worksheets:
    add(f"  - {ws.title}: {ws.max_row} 行 × {ws.max_column} 列")

# ---------------- 5. code ----------------
add("\n## 5 发布代码静态检查")
code_dir = os.path.join(BASE, "github_release", "R")
flags = []
for f in sorted(glob.glob(os.path.join(code_dir, "*.R"))):
    s = io.open(f, encoding="utf-8", errors="ignore").read()
    name = os.path.basename(f)
    if re.search(r"match\(\s*res\$exposure\s*,\s*het\$exposure", s):
        flags.append(f"{name}: 仍按名称合并 Q/截距")
    if "PRUNE_KB <- 1000" in s:
        flags.append(f"{name}: 反向剪枝 1 Mb（与正文一致，需在图注/方法标注）")
    if re.search(r"merge\(.*by\s*=\s*\"exposure\"", s):
        flags.append(f"{name}: 按 exposure 名称 merge，需确认是否为重名风险处")
add("- " + ("；".join(flags) if flags else "未发现按名称合并的已知陷阱"))
v12_scripts = sorted(glob.glob(os.path.join(BASE, "200_revision_round6", "4*.R")))
add(f"- v12 修正脚本 {len(v12_scripts)} 个：" + ", ".join(os.path.basename(x) for x in v12_scripts))
add(f"- github_release/R 是否含 v12 脚本: " + ("含" if any('v12' in os.path.basename(x) for x in glob.glob(os.path.join(code_dir,'*.R'))) else "**不含（发布代码尚未更新到 v12 逻辑）**"))

io.open(os.path.join(BASE, "200_revision_round6", "v12_核对报告.md"), "w", encoding="utf-8").write("\n".join(rep))
print("\n".join(rep))
