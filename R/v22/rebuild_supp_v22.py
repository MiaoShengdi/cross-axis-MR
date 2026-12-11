# -*- coding: utf-8 -*-
"""Rebuild the supplementary workbook for v22: fix counts, layout, versions."""
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import openpyxl

ROOT = Path(r'E:\学弟的专刊投稿\cross_axis_MR')
SRC = ROOT / 'v21_OriginalResearch' / 'Supplementary_Tables_S1-S13_v21.xlsx'
DST = ROOT / 'v22_OriginalResearch' / 'Supplementary_Tables_S1-S13_v22.xlsx'
shutil.copy2(SRC, DST)

wb = openpyxl.load_workbook(DST)


def clear_row(ws, r, n=27):
    for c in range(1, n + 1):
        ws.cell(r, c).value = None


# ---------------- S1: threshold counts ----------------
s1 = wb['S1 cohort and power']
assert s1['A41'].value == 'P < 0.01' and s1['B41'].value == 25, s1['B41'].value
s1['B41'] = 24
s1['B42'] = 3
s1['B41'].number_format = '0'
s1['B42'].number_format = '0'
print('S1 fixed: 24 / 3')

# ---------------- S4 ----------------
s4 = wb['S4 MHC excluded']
a1 = s4['A1'].value
a1 = a1.replace('Estimates for every pair are shown in Figure S5A',
                'Estimates for every pair are shown in Figure 5E')
a1 = a1.replace('No threshold count, no minimum P value and no axis statistic changes.',
                'No threshold count and no minimum P value change; D moves only from 0.0935 to 0.094.')
s4['A1'] = a1
print('S4 fixed:', 'Figure 5E' in a1, '0.0935 to 0.094' in a1)

# ---------------- S5 ----------------
s5 = wb['S5 axis structure']
df = pd.read_csv(ROOT / '02_results' / 'matrix_Z.csv').set_index('id.exposure')
axis = {'K11_IBS': 'Gut', 'K11_IBD_STRICT': 'Gut', 'K11_UC_STRICT2': 'Gut', 'K11_CD_STRICT2': 'Gut',
        'K11_COELIAC': 'Gut', 'L12_ATOPIC': 'Skin', 'L12_PSORIASIS': 'Skin', 'L12_PSORI_VULG': 'Skin',
        'L12_URTICARIA': 'Skin', 'L12_ACNE': 'Skin', 'L12_ROSACEANAS': 'Skin', 'F5_DEPRESSIO': 'Brain',
        'KRA_PSY_ANXIETY_EXMORE': 'Brain', 'G6_MIGRAINE': 'Brain', 'NAFLD': 'Metab',
        'CIRRHOSIS_BROAD': 'Metab', 'T2D': 'Metab', 'E4_OBESITY': 'Metab'}
spec = {'K11_IBD_STRICT': 'IBD', 'K11_UC_STRICT2': 'IBD', 'K11_CD_STRICT2': 'IBD', 'K11_COELIAC': 'Coeliac',
        'K11_IBS': 'IBS', 'L12_PSORIASIS': 'Psoriasis', 'L12_PSORI_VULG': 'Psoriasis', 'L12_ATOPIC': 'Atopic',
        'L12_URTICARIA': 'Urticaria', 'L12_ACNE': 'Acne', 'L12_ROSACEANAS': 'Rosacea', 'F5_DEPRESSIO': 'Mood',
        'KRA_PSY_ANXIETY_EXMORE': 'Mood', 'G6_MIGRAINE': 'Migraine', 'NAFLD': 'Liver',
        'CIRRHOSIS_BROAD': 'Liver', 'T2D': 'Metabolic', 'E4_OBESITY': 'Metabolic'}
cols = list(df.columns)
R = df.corr(method='spearman')
within = [(a, b) for i, a in enumerate(cols) for b in cols[i + 1:] if axis[a] == axis[b]]
between = [(a, b) for i, a in enumerate(cols) for b in cols[i + 1:] if axis[a] != axis[b]]
rw = np.array([R.loc[a, b] for a, b in within])
rb = np.array([R.loc[a, b] for a, b in between])
D = rw.mean() - rb.mean()
print('D =', round(D, 6), 'n_within', len(within), 'n_between', len(between))

# (B) 19 most negative within-axis pairs plus the largest between-axis pair
rows = sorted(within, key=lambda p: R.loc[p[0], p[1]])[:19]
top_between = max(between, key=lambda p: R.loc[p[0], p[1]])
start = 15
for i, (a, b) in enumerate(rows + [top_between]):
    r = R.loc[a, b]
    same = axis[a] == axis[b] and spec[a] == spec[b]
    if axis[a] == axis[b]:
        after = (rw.sum() - r) / (len(rw) - 1) - rb.mean()
    else:
        after = rw.mean() - (rb.sum() - r) / (len(rb) - 1)
    contrib = D - after
    rr = start + i
    axis_label = axis[a] if axis[a] == axis[b] else f'{axis[a]}-{axis[b]}'
    vals = [a, b, axis_label, round(r, 4), bool(same), round(after, 4), round(contrib, 4),
            round(contrib / D * 100, 1)]
    for j, v in enumerate(vals, 1):
        s5.cell(rr, j).value = v
print('S5 (B) rebuilt rows 15-34')

# (C) canonical regressions, one row per model
clear_row(s5, 36)
s5['A36'] = '(C) Regression of pairwise correlation on shared axis and shared spectrum'
hdr = ['Model', 'axis estimate', 'axis SE', 'axis P', 'spectrum estimate', 'spectrum SE', 'spectrum P', 'R squared']
for j, h in enumerate(hdr, 1):
    s5.cell(37, j).value = h
C = [
    ('r ~ axis (18 endpoints)', 0.09349421, 0.02564861, 0.00036699, None, None, None, 0.08087928),
    ('r ~ spectrum (12 spectra)', None, None, None, 0.41372388, 0.04123089, 1.7956e-18, 0.40004977),
    ('r ~ axis + spectrum (12 spectra)', 0.00999261, 0.02277655, 0.66149318, 0.40557923, 0.04531849, 1.26199e-15, 0.40081863),
    ('r ~ spectrum (13 spectra)', None, None, None, 0.42526243, 0.04566886, 1.40269e-16, 0.36477457),
    ('r ~ axis + spectrum (13 spectra)', 0.02152255, 0.02304084, 0.35175128, 0.40783941, 0.04934884, 6.87299e-14, 0.36844831),
]
for i, row in enumerate(C):
    clear_row(s5, 38 + i, 8)
    for j, v in enumerate(row, 1):
        if v is not None:
            s5.cell(38 + i, j).value = v
for r in range(43, 45):
    clear_row(s5, r)
clear_row(s5, 45)
s5['A45'] = ('Models are ordinary least squares on the 153 endpoint pairs (Spearman correlations). '
             'Axis is a binary indicator for a shared organ axis; spectrum is a binary indicator for a '
             'shared aetiological spectrum. Intercepts: 0.0429 (axis), 0.0447 (12 spectra), 0.0470 '
             '(13 spectra). Adding axis after spectrum raises R squared from 0.4000 to 0.4008 (12 spectra) '
             'and from 0.3648 to 0.3684 (13 spectra).')

# (N) duplicate block removed
for r in range(357, 364):
    clear_row(s5, r)
s5['A357'] = ('The primary regression is reported once, in panel (C). The earlier duplicate block has been '
              'removed so that one table carries one set of coefficients.')
s5['A365'] = ('The 12-spectrum/seven-duplicate-pair coding is the primary definition; the 13-spectrum '
              'coding (six duplicate pairs) is the sensitivity analysis used in the manuscript and Figure 3D.')
s5['A366'] = ('Regression recomputed from 02_results/matrix_Z.csv (153 endpoint pairs, Spearman). '
              'Permutation P values follow 04_matrix_cluster_permutation.R (seed 20261209).')

# (L) intervals
L_rows = {
    337: (0.0935, 0.0012, 0.0577, 0.1307),
    338: (0.0674, 0.0341, None, None),
    339: (0.1256, 0.0027, None, None),
    340: (0.0953, 0.0019, None, None),
    341: (0.0927, 0.0107, None, None),
    343: (0.0415, 0.0234, 0.0054, 0.0798),
    344: (0.0509, 0.0165, 0.0163, 0.0880),
    345: (-0.0148, 0.7076, -0.0556, 0.0276),
}
for r, vals in L_rows.items():
    s5.cell(r, 3).value = vals[0]
    s5.cell(r, 4).value = vals[1]
    if vals[2] is not None:
        s5.cell(r, 5).value = vals[2]
        s5.cell(r, 6).value = vals[3]
s5['A344'] = '16-endpoint set (IBD and psoriasis vulgaris removed)'
s5['A345'] = '12-spectrum reference combination (one representative per spectrum)'
s5['A346'] = ('The four within-family pairs are IBD-UC, IBD-CD, UC-CD and psoriasis-psoriasis vulgaris. '
              'The 16-endpoint set omits the IBD union and psoriasis vulgaris. The 12-spectrum set keeps one '
              'representative per spectrum (range across all 48 choices).')
print('S5 (C)/(L)/(N) rebuilt')

# ---------------- S13 ----------------
s13 = wb['S13 threshold ladder']
s13['A2'] = ('The primary analysis uses P < 1e-5 with 10 Mb within-taxon pruning and F >= 10 (211 taxa, '
             '2,804 instrument records, 3,798 pairs). The ladder re-selects and re-prunes instruments at each '
             'threshold, so the counts are not nested subsets of the primary 24 pairs.')
new_hdr = ['instrument threshold', 'taxa', 'instrument records', 'pairs',
           'nominal pairs with >=2 variants', 'pairs with P < 0.05', 'pairs with P < 0.01', 'note']
for j, h in enumerate(new_hdr, 1):
    s13.cell(3, j).value = h
vals = [
    ('P < 1e-5 (primary)', 211, 2804, 3798, 24, 21, 16, 'implemented rule'),
    ('P < 1e-6', 175, 336, 3150, 13, 5, 1, 'post hoc'),
    ('P < 5e-8', 27, 30, 486, 2, 2, 1, 'post hoc'),
]
for i, row in enumerate(vals):
    for j, v in enumerate(row, 1):
        s13.cell(4 + i, j).value = v
s13['A7'] = ('"Nominal pairs with >=2 variants" counts pairs that form an IVW estimate at that threshold; '
             '"estimable" in the text means at least one usable instrument (Wald ratio), which is why the '
             'P < 5e-8 row has 2 estimable pairs out of the 24 nominal pairs of the primary set.')
print('S13 rebuilt')

# ---------------- S11 ----------------
s11 = wb['S11 colocalisation']
# BF43 column of the prior/scenario/lead blocks: replace with the corrected value
fixed = 0
for r in range(4, 100):
    z = s11.cell(r, 26).value
    if (isinstance(z, (int, float)) and z == z
            and isinstance(s11.cell(r, 12).value, (int, float))):
        s11.cell(r, 14).value = z
        fixed += 1
print('S11 blocks: BF43 replaced in', fixed, 'rows')
s11.cell(3, 27).value = 'gene_name'
# (D) full posterior table
s11['A101'] = '(D) Full posterior table, one row per gene-endpoint combination (p12 = 1e-4)'
s11['A102'] = ('BF43 = (PP.H4/PP.H3)/[p12/(p1*p2*(nsnps-1))] with p1 = p2 = p12 = 1e-4; prior_odds_H4_H3 is '
               'the denominator of that expression. Rows are ordered by PP.H4, descending.')
header = ['exposure', 'pheno', 'axis', 'tissue', 'gene', 'nsnps', 'p12', 'PP.H0', 'PP.H1', 'PP.H2', 'PP.H3',
          'PP.H4', 'prior_odds_H4_H3', 'BF43', 'table', 'top_eqtl_snp']
for j, h in enumerate(header, 1):
    s11.cell(103, j).value = h
for j in range(17, 27):
    s11.cell(103, j).value = None
s11.cell(103, 26).value = 'BF43_corrected'
s11.cell(103, 27).value = 'gene_name'

n_rows = 0
for r in range(104, 692):
    gene = s11.cell(r, 1).value
    if not gene:
        continue
    gene_name = s11.cell(r, 2).value
    exposure = s11.cell(r, 3).value
    pheno = s11.cell(r, 4).value
    ax = s11.cell(r, 5).value
    tissue = s11.cell(r, 6).value
    nsnps = s11.cell(r, 7).value
    h0, h1, h2, h3, h4 = [s11.cell(r, c).value for c in range(8, 13)]
    bf_old = s11.cell(r, 13).value
    top = s11.cell(r, 14).value
    bf_new = s11.cell(r, 26).value
    if h3 and h3 > 0 and nsnps:
        bf = (h4 / h3) * 1e-4 * (nsnps - 1)
        prior = 1e-4 / (1e-8 * (nsnps - 1))
        vals = [exposure, pheno, ax, tissue, gene, nsnps, 1e-4, h0, h1, h2, h3, h4, prior, bf, 'default',
                top]
    else:
        vals = [exposure, pheno, ax, tissue, gene, nsnps, 1e-4, h0, h1, h2, h3, h4, None, None, 'default', top]
    for j, v in enumerate(vals, 1):
        s11.cell(r, j).value = v
    for j in range(17, 27):
        s11.cell(r, j).value = None
    s11.cell(r, 26).value = bf_new
    s11.cell(r, 27).value = gene_name
    n_rows += 1
print('S11 (D) rows rewritten:', n_rows)

# summary
s11['A693'] = 'Corrected BF43 summary (p12 = 1e-4)'
s11['A694'] = ('n = 588 gene-endpoint combinations; 467 genes; 21 taxon-endpoint pairs. Median BF43 = 0.9868; '
               '277 exceed 1; 7 exceed 3; maximum 15.179. PP.H4 median = 0.0777; 12 combinations exceed 0.5 '
               '(maximum 0.9379).')
s11['A695'] = ('Prior-grid rows (48), scenario rows and the 12 lead-variant diagnostics above carry the same '
               'corrected BF43; posteriors remain prior-dependent and are not evidence of a shared causal variant.')

# ---------------- S0 ----------------
s0 = wb['S0 readme']
for r in range(1, 40):
    clear_row(s0, r, 6)
lines = [
    'Supplementary Tables S1-S13. Organ-axis patterning of 211 MiBioGen taxa across 18 FinnGen endpoints.',
    'Thirteen tables, numbered in order of first citation in the main text. Panels that share a table number sit in the same sheet, in order; S11b is a companion sheet to S11.',
    'Version v22, 12 December 2026. Every value is computed from the archived data (00_exposure, 02_results) and matches the manuscript, Figures 1-6 and the code in R/v22 of the GitHub repository.',
    'Definitions. D = mean within-axis Spearman correlation of MR Z scores minus mean between-axis correlation; P values for D come from 10,000 axis-label permutations (seed 20261209). "Nominal" means P < 0.01 (24 pairs); "nominal-significant" means P < 0.05 (172 pairs). The global FDR threshold is P < 0.05/54 = 9.3e-4 (54 tests: 18 endpoints x 3 analysis sets); no pair passes it.',
    'Estimable. In S13, "estimable" means at least one usable instrument (Wald ratio); ">=2 variants" means an IVW estimate can be formed. The two counts are not interchangeable.',
    'Power. S9 reports analytical power at fixed true odds ratios. The row at each pair\'s own observed OR is descriptive and is not used as evidence.',
    '',
    'Table | Content',
    'S1 | Cohort, instruments and calibration (A outcomes; B instruments; C threshold counts; D power by axis)',
    'S2 | All 3,798 taxon-endpoint pairs, IVW with Q/(L-1) standard-error inflation',
    'S3 | Leave-one-out refits for the 24 nominal pairs',
    'S4 | MHC-excluded re-estimation of all 3,798 pairs',
    'S5 | Axis structure: correlations, D decomposition, regressions, permutations, sample overlap, clustering',
    'S6 | The 24 nominal pairs, harmonised and re-estimated',
    'S7 | Alternative estimators: weighted median, weighted mode, MR-Egger',
    'S8 | Equivalence (TOST) at OR margins 1.10, 1.15 and 1.20',
    'S9 | Analytical power at fixed true odds ratios',
    'S10 | Variant-level outlier screen (MR-PRESSO, radial)',
    'S11 | Colocalisation posteriors: 588 gene-endpoint combinations, 467 genes, 21 taxon-endpoint pairs',
    'S11b | Corrected BF43 for the 12 leading combinations',
    'S12 | Reverse-direction MR for the 24 nominal pairs',
    'S13 | Instrument-threshold ladder',
    '',
    'Supplementary figures S1-S3 are supplied as separate image files (Figure S1 correlation matrix; Figure S2 design calibration; Figure S3 MHC, heterogeneity and outlier screening). Main Figures 1-6 are embedded in the manuscript.',
    '',
    'Data and code are archived at https://github.com/MiaoShengdi/cross-axis-MR and Zenodo (DOI 10.5281/zenodo.25017800). The completed STROBE-MR checklist is Supplementary File 1.',
]
for i, t in enumerate(lines, 1):
    if t:
        s0.cell(i, 1).value = t
print('S0 rewritten')

# ---------------- version tags ----------------
s2 = wb['S2 all pairs']
s2['A1'] = s2['A1'].value.replace(' (v12, identifier-keyed join)', '')
s2['A2'] = s2['A2'].value.replace('id.exposure is the MiBioGen identifier key, added in v17.',
                                  'id.exposure is the MiBioGen identifier key.')
s3 = wb['S3 leave-one-out']
s3['A1'] = s3['A1'].value.replace(' (v12)', '')
s7 = wb['S7 robustness']
s7['A1'] = s7['A1'].value.replace(' (v15)', '')
s7['A2'] = ('Rebuilt from 02_results/v12/Table9_robust_estimators_v12.csv and '
            'Table8b_raps_nominal_pairs.csv; the estimator comparison is reproduced in R/v22/robustness_v22.R.')
s10 = wb['S10 PRESSO radial']
s10['A2'] = ('STATUS: outlier flags are computed from per-variant residuals and do not depend on the '
             'identifier-keyed heterogeneity re-join; the 3,798-pair instrument set is unchanged.')
s12 = wb['S12 reverse MR']
s12['A1'] = s12['A1'].value.replace(' (v17)', '')
print('version tags cleaned')

# ---------------- sheet order ----------------
order = ['S0 readme', 'S1 cohort and power', 'S2 all pairs', 'S3 leave-one-out', 'S4 MHC excluded',
         'S5 axis structure', 'S6 nominal pairs', 'S7 robustness', 'S8 equivalence TOST', 'S9 power',
         'S10 PRESSO radial', 'S11 colocalisation', 'S11b BF43 leading', 'S12 reverse MR',
         'S13 threshold ladder']
wb._sheets = [wb[n] for n in order]
wb.active = 0
wb.save(DST)
print('saved', DST, DST.stat().st_size)
