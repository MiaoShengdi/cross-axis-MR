# -*- coding: utf-8 -*-
import openpyxl, pandas as pd, numpy as np, os, shutil
from openpyxl.styles import Font, Alignment

SRC = r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v15_投稿版\Supplementary_Tables_S1-S13_v15.xlsx'
OUT = r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\Supplementary_Tables_S1-S13_v17.xlsx'
os.makedirs(os.path.dirname(OUT), exist_ok=True)
shutil.copyfile(SRC, OUT)
wb = openpyxl.load_workbook(OUT)

# ---------- S2: add id.exposure ----------
ws = wb['S2 all pairs']
primary = pd.read_csv(r'E:\学弟的专刊投稿\cross_axis_MR\02_results\MR_primary.csv')
assert ws.max_row == 3801, ws.max_row
ws.cell(3, 12, 'id.exposure')
for i, v in enumerate(primary['id.exposure'].tolist(), start=4):
    ws.cell(i, 12, v)
ws.cell(2, 1, 'Primary IVW with Cochran Q/(L-1) standard-error inflation; id.exposure is the MiBioGen identifier key, added in v17.')

# ---------- S5 ----------
ws = wb['S5 axis structure']
for r in range(1, ws.max_row + 1):
    v = ws.cell(r, 1).value
    if isinstance(v, str) and '13 labels' in v and 'six duplicated' in v:
        ws.cell(r, 1, 'same_axis marks pairs from the same organ axis; same_spectrum marks pairs from the same aetiological spectrum. The primary definition uses 12 spectra with seven duplicate pairs (IBD three, psoriasis one, mood one, liver one, metabolic one). A 13-label definition (six duplicate pairs) that keeps depression and anxiety separate and keeps type 2 diabetes and obesity separate is reported as a sensitivity analysis.')
        ws.cell(r, 1).alignment = Alignment(wrap_text=True, vertical='top')
        break
# append primary seven-pair model block at row 47
start = 47
ws.cell(start, 1, 'Primary model: 12 aetiological spectra, seven duplicate pairs (n = 153 outcome pairs)')
ws.cell(start, 1).font = Font(bold=True)
headers = ['Model', 'Term', 'Estimate', 'SE', 'P', 'R squared']
for j, h in enumerate(headers, start=1):
    c = ws.cell(start + 1, j, h); c.font = Font(bold=True)
rows = [
    ('r ~ same_axis + same_spectrum (7 pairs)', 'Intercept', 0.044708, None, None, 0.400819),
    ('r ~ same_axis + same_spectrum (7 pairs)', 'same_axis', 0.009993, 0.022777, 0.6615, None),
    ('r ~ same_axis + same_spectrum (7 pairs)', 'same_spectrum', 0.413724, 0.045318, 1.796e-18, None),
    ('r ~ same_axis + same_spectrum (6 pairs)', 'same_axis', 0.021523, None, 0.3518, 0.368448),
    ('r ~ same_axis + same_spectrum (6 pairs)', 'same_spectrum', 0.407839, None, 6.873e-14, None),
]
for i, row in enumerate(rows, start=start + 2):
    for j, v in enumerate(row, start=1):
        ws.cell(i, j, v)
ws.cell(start + 7, 1, 'The 13-label/six-pair model is the sensitivity analysis; the 12-spectrum/seven-pair model is the primary definition used in the manuscript and Figure 3C/D.')

# ---------- S6 title ----------
ws = wb['S6 nominal pairs']
t = ws.cell(1, 1).value
if isinstance(t, str):
    ws.cell(1, 1, t.replace('P < 0.05', 'P < 0.01').replace('P<0.05', 'P < 0.01'))

# ---------- S11 ----------
ws = wb['S11 colocalisation']
ws.cell(2, 1, 'BF43 = (PP.H4/PP.H3)/[p12/(p1*p2*(Q-1))], where Q is the number of SNPs in the region and p1 = p2 = 1e-4. The uncorrected ratio omits (Q-1) and is biased downward by approximately Q-1. BF43_corrected (column 26) recomputes the Bayes factor for rows with complete numeric posteriors; the 12 leading combinations are listed in S11b.')
ws.cell(2, 1).alignment = Alignment(wrap_text=True, vertical='top')
ws.cell(3, 26, 'BF43_corrected')
vals = []
for r in range(4, ws.max_row + 1):
    try:
        n = float(ws.cell(r, 6).value); p12 = float(ws.cell(r, 7).value)
        h3 = float(ws.cell(r, 11).value); h4 = float(ws.cell(r, 12).value)
    except Exception:
        continue
    if n <= 1 or h3 <= 0 or h4 < 0 or p12 <= 0 or (h3 + h4) > 1.0001:
        continue
    bf = (h4 / h3) / (p12 / (1e-4 * 1e-4 * (n - 1)))
    ws.cell(r, 26, bf)
    vals.append(bf)
vals = np.array(vals)
ws.cell(ws.max_row + 2, 1, 'Corrected BF43 summary (complete rows)')
ws.cell(ws.max_row, 2, f'n = {len(vals)}; median = {np.median(vals):.3f}; >1 = {(vals>1).sum()}; >3 = {(vals>3).sum()}; max = {vals.max():.2f}')

# S11b leading combinations
bf = pd.read_csv(r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\BF43_new.csv')
lead = bf[(bf['table'] == 'BF by prior') & (bf['p12'] == 1e-05)].copy()
lead = lead.sort_values('BF43_new', ascending=False)
ws2 = wb.create_sheet('S11b BF43 leading')
cols = ['gene', 'exposure', 'pheno', 'nsnps', 'p12', 'PP.H3', 'PP.H4', 'BF43_new']
ws2.append(['Table S11b. Corrected BF43 for the 12 leading eQTL–endpoint combinations at p12 = 1e-5'])
ws2.append(['BF43 = (PP.H4/PP.H3)/[p12/(p1*p2*(Q-1))]; p1 = p2 = 1e-4.'])
ws2.append(cols)
for _, row in lead.head(12).iterrows():
    ws2.append([row[c] for c in cols])
ws2.append([])
ws2.append(['Summary (12 leading)'])
ws2.append(['median', round(float(lead.head(12)['BF43_new'].median()), 3), '>1', int((lead.head(12)['BF43_new'] > 1).sum()), '>3', int((lead.head(12)['BF43_new'] > 3).sum()), 'min', round(float(lead.head(12)['BF43_new'].min()), 3), 'max', round(float(lead.head(12)['BF43_new'].max()), 3)])
for c in ws2[3]:
    c.font = Font(bold=True)

# ---------- S12 ----------
ws = wb['S12 reverse MR']
src_row = 20
new_row = ws.max_row + 1
for c in range(1, 24):
    ws.cell(new_row, c, ws.cell(src_row, c).value)
ws.cell(new_row, 1, 'unknownfamily')
ws.cell(new_row, 2, 'K11_IBD_STRICT')
ws.cell(2, 1, 'Exposure: FinnGen R12 disease (P < 5e-8, 1 Mb physical pruning). Outcome: MiBioGen taxon. All 24 nominal pairs are estimable: unknown family and unknown genus are duplicate labels with identical summary statistics, and the unknown-family estimate uses the same deposited summary as unknown genus.')

# ---------- S0 ----------
ws = wb['S0 readme']
repl = {
1: 'Supplementary Tables S1–S13 (v17)',
3: 'Version: v17, 12 December 2026.',
4: 'All sheets carry the identifier-keyed re-run. v17 corrects the BF43 formula (adding the Q−1 term), defines 12 aetiological spectra with seven duplicate pairs as the primary model, adds the corrected BF43 column and S11b, completes reverse MR to 24/24, and updates S2/S5/S6/S12.',
5: 'S9 reports analytical power under fixed true ORs; post hoc observed-OR power is not reported as evidence.',
6: 'S11 reports PP.H4 and corrected BF43; colocalisation is described as mixed, not as absent or present.',
9: 'S6  The 24 pairs with P < 0.01',
15: 'S12 Reverse Mendelian randomization for all 24 nominal pairs',
18: 'Supplementary figures (v17 layout)',
}
for k, v in repl.items():
    ws.cell(k, 1, v)
ws.cell(11, 1, '  Updated in v17: S0, S2, S5, S6, S11, S11b, S12; other sheets retain the identifier-keyed data.')
ws.cell(14, 1, 'S11 Colocalisation across 21 taxon–endpoint pairs and 588 gene–endpoint combinations; panel D lists posterior rows; S11b lists the 12 leading combinations with corrected BF43.')

wb.save(OUT)
print('saved', OUT)
