# -*- coding: utf-8 -*-
import os, shutil
from docx import Document
from docx.shared import Pt
from docx.oxml.ns import qn

SRC = r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v15_投稿版\STROBE-MR_checklist_filled_v15.docx'
OUT = r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\STROBE-MR_checklist_filled_v17.docx'
os.makedirs(os.path.dirname(OUT), exist_ok=True)
shutil.copyfile(SRC, OUT)
doc = Document(OUT)
doc.paragraphs[0].text = doc.paragraphs[0].text.replace('(v15, 11 December', '(v17, 12 December')
t = doc.tables[0]

def put(cell, text):
    cell.text = ''
    p = cell.paragraphs[0]
    run = p.add_run(text)
    run.font.name = 'Times New Roman'
    run._element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')
    run.font.size = Pt(9)

put(t.rows[23].cells[4], "Methods 2.8 and Data availability: the study was not pre-registered. Analyses added after the initial design are listed here and in Supplementary Table S0: (i) the outcome-only random-variant baseline (1,500 variants; MAF 5–95%, ≥100 kb apart, MHC excluded; 5,000 SNP bootstrap CI; 10,000 axis-label permutations); (ii) correction of BF43 with the (Q−1) term; (iii) the 12-spectrum/seven-pair definition, with the 13-label/six-pair model as sensitivity; (iv) the 16-phenotype set and removal of the four nested pairs; (v) TOST across all 3,798 pairs; (vi) MHC exclusion; (vii) MR-PRESSO and radial screening; (viii) the BMI→T2D positive control; (ix) curveball and Jaccard clustering; (x) Cochran vs Rücker Q; (xi) colocalisation prior sensitivity; and (xii) reverse MR for all 24 nominal pairs. Items (i), (iii) and (v) define or calibrate the primary analysis; (ii) changes the colocalisation interpretation; the remainder are sensitivity analyses.")
put(t.rows[23].cells[3], '4, 15')

put(t.rows[26].cells[4], "Results 3.1: “No pair survived Benjamini–Hochberg correction at 0.05 either globally or within endpoint; three pairs had within-endpoint q < 0.20.” All pairs are in Supplementary Table S2; the 24 nominal pairs are in Supplementary Table S6.")
put(t.rows[26].cells[3], '6')

put(t.rows[31].cells[4], "Results 3.5 and Figure 1D: median F 21.05 and minimum 14.59 across 2,804 variant–taxon records; no variant had F < 10. Instrument strength is bounded, not proved, by selection on F; the threshold ladder is in Supplementary Table S13.")
put(t.rows[31].cells[3], '6, 13–14')

put(t.rows[32].cells[4], "Results 3.1–3.5: ORs with 95% CIs for all 3,798 pairs (Supplementary Table S2), the 24 nominal pairs (Figure 2B; Supplementary Table S6), reverse MR (Figure S2C; Supplementary Table S12) and colocalisation (Figure 4C,D; Supplementary Tables S11 and S11b).")

put(t.rows[36].cells[4], "Results 3.1–3.5: λGC 0.7371; Steiger filtering passed 3,797/3,798; MHC exclusion left the counts unchanged (172/24/3); reverse MR was null in all 24 nominal pairs; no pair survived FDR. Reverse instruments were pruned at 1 Mb rather than by LD clumping, a limitation stated in Section 4.")
put(t.rows[36].cells[3], '6–7, 10–14')

put(t.rows[37].cells[4], "Results 3.1–3.3: Cochran Q (df = L − 1) exceeded its degrees of freedom in 2,208/3,798 pairs; median I² 0.101 (422 pairs > 0.5); median SE inflation 1.054 (99th percentile 1.99; maximum 15.2). Rücker Q (df = L − 2) is reported as a sensitivity analysis in Supplementary Table S2 and did not change the nominal set.")
put(t.rows[37].cells[3], '6–7, 10–11')

put(t.rows[40].cells[4], "Results 3.2–3.5: analytical power under fixed true ORs (0.227 at 1.10, 0.426 at 1.15, 0.638 at 1.20, 0.808 at 1.25 and 0.914 at 1.30; median mdes80 1.247); TOST (14.9%, 33.8% and 50.3% equivalent at ±10%, ±15% and ±20%); the spectrum-adjusted regression (same-axis 0.010, P = 0.66; same-spectrum 0.406, P = 1.3 × 10⁻¹⁵); and the outcome-only baseline (D = 0.103, 95% CI 0.090–0.115). Post hoc power at each pair’s observed OR is not reported as evidence.")
put(t.rows[40].cells[3], '6–13')

put(t.rows[41].cells[4], "Results 3.5: “All 24 nominal pairs had a usable instrument set for the reverse direction; all 24 were null (P = 0.053–0.98). Six retained a single variant after harmonisation and were estimated by the Wald ratio. The unknown-family and unknown-genus labels are duplicate entries with identical summary statistics, so the unknown-family estimate uses the same deposited summary as unknown genus.”")
put(t.rows[41].cells[3], '13–14')

put(t.rows[45].cells[4], "Discussion, first paragraph: “In a complete 211 × 18 matrix it does not. The partition carries a small excess correlation, but the excess remains after overlapping endpoints are removed (D = 0.042, P = 0.023), is no longer significant when spectra are deduplicated (D = −0.015, P = 0.71), and is non-significant once spectrum overlap is modelled (0.010, P = 0.66); a matrix containing no microbiome reproduces it (D = 0.103).”")
put(t.rows[45].cells[3], '14')

put(t.rows[46].cells[4], "Discussion, limitations: overlap-adjusted MR was not identifiable because the correlation between control groups was nearly constant across pairs (0.771–0.995; mean 0.968). Forward instruments were not LD-clumped because the exposure is multi-ancestry and no single reference panel matches all cohorts; 10 Mb physical pruning may retain correlated instruments. Reverse instruments come from a single Finnish population, so an ancestry-matched LD panel (1000 Genomes EUR or FinnGen LD) would have been applicable; 1 Mb pruning rather than LD clumping may retain correlated variants at LCT and T2D. Exposure–disease colocalisation and coloc.susie were not performed; the analysis is an eQTL–endpoint check, not a shared-variant test.")
put(t.rows[46].cells[3], '14–15')

put(t.rows[47].cells[4], "Results 3.1–3.3 and Discussion: heterogeneity was modest and did not generate the nominal layer. Cochran Q exceeded df in 2,208/3,798 pairs, median I² was 0.101 (422 pairs > 0.5), and median SE inflation was 1.054 (99th percentile 1.99; maximum 15.2). MR-PRESSO and radial screening flagged outliers in 120 and 478 pairs, but no nominal pair had MR-PRESSO global P < 0.2; re-estimation after outlier removal left 119 pairs. The largest single heterogeneity was an MHC artefact (Family XIII AD3011 group–coeliac disease: OR 0.099, Rücker Q = 2,789.3 on 11 df; OR 1.019, Q = 7.0 on 10 df after MHC exclusion), not evidence of a taxon effect.")
put(t.rows[47].cells[3], '6–12')

put(t.rows[48].cells[4], "Discussion, paragraph 2: “D = 0.0935 corresponds to a within-axis correlation of 0.136, modest even before adjustment. The 16-phenotype and 12-spectrum analyses attribute most of it to endpoints that define one another. The outcome-only baseline reaches 0.103 without a single taxon, so D cannot be read as microbial organotropism.” The residual D = 0.042 after removing four nested pairs is compatible with shared case–control architecture among the remaining endpoints; the text therefore says “no longer significant”, not “disappeared”.")
put(t.rows[48].cells[3], '14–15')

put(t.rows[51].cells[4], "Discussion, limitations and final paragraph: multi-ancestry exposure versus Finnish isolate; genus-level 16S; single faecal sample; registry endpoints; the four-axis convention; multiple causal variants not modelled; reverse MR covers all 24 pairs but uses 1 Mb pruning rather than LD clumping; forward instruments use 10 Mb pruning; exposure–disease colocalisation not performed; analytic power reaches 80% only near OR 1.25. Future screens should report the endpoint correlation matrix, remove nested definitions, and calibrate axis statistics against a spectrum-adjusted null and an outcome-only baseline.")
put(t.rows[51].cells[3], '14–15')

doc.save(OUT)
print('saved', OUT)
