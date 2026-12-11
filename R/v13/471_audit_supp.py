# -*- coding: utf-8 -*-
import os
import pandas as pd
import openpyxl

BASE = r"E:\学弟的专刊投稿\cross_axis_MR"
for f in ["Table5_robustness.csv", "Table20_inference_audit.csv", "Table21_D_decomposition.csv",
          "stage2_sensitivity.csv", "Table27_se_inflation_audit.csv", "Table28_power.csv",
          "Table8_mr_raps_round5.csv", "concordance_table.csv", "Table23_threshold_sensitivity.csv"]:
    p = os.path.join(BASE, "02_results", f)
    if not os.path.exists(p):
        print(f, "MISSING"); continue
    try:
        d = pd.read_csv(p, nrows=3)
        print(f, "|", list(d.columns)[:12])
    except Exception as e:
        print(f, "ERR", e)

wb = openpyxl.load_workbook(os.path.join(BASE, "BRR_v12_投稿版", "Supplementary_Tables_S1-S13_v12.xlsx"), read_only=True)
targets = ["166", "2,226", "2226", "0.735", "19 ", "25 nominal", "34.4", "4,911"]
for ws in wb.worksheets:
    if ws.title in ("S2 all pairs", "S6 nominal pairs", "S8 equivalence TOST", "S9 power",
                    "S11 colocalisation", "S12 reverse MR", "S13 threshold ladder", "S0 readme"):
        continue
    hits = {}
    for row in ws.iter_rows(values_only=True):
        for v in row:
            if v is None: continue
            s = str(v)
            for t in targets:
                if t in s:
                    hits[t] = hits.get(t, 0) + 1
    print("STALE?", ws.title, hits)
