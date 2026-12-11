from docx import Document
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
p=r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\cross_axis_MR_BRR_英文稿_v17.docx'
doc=Document(p)
def set_text(para,text,size=11,align='justify'):
    for r in list(para.runs): r._element.getparent().remove(r._element)
    run=para.add_run(text); run.font.name='Times New Roman'; run._element.rPr.rFonts.set(qn('w:eastAsia'),'宋体'); run.font.size=Pt(size)
    para.alignment=WD_ALIGN_PARAGRAPH.JUSTIFY if align=='justify' else WD_ALIGN_PARAGRAPH.LEFT
    para.paragraph_format.line_spacing=1.5; para.paragraph_format.space_after=Pt(6)
# delete 2.9 heading + body
for para in list(doc.paragraphs):
    if para.text.strip().startswith('2.9 Post hoc') or para.text.strip().startswith('The following analyses were added'):
        para._p.getparent().remove(para._p)
# trim data availability
for para in doc.paragraphs:
    if para.text.strip().startswith('The study was not pre-registered'):
        set_text(para,"The study was not pre-registered. Post hoc and sensitivity analyses are listed in the STROBE-MR checklist (item 9b) and Supplementary Table S0: outcome-only random-variant baseline; BF43 recalculation; 12-spectrum/seven-pair and 13-label/six-pair definitions; 16-phenotype set; removal of four nested pairs; TOST; MHC exclusion; MR-PRESSO/radial; BMI→T2D control; curveball/Jaccard; Cochran/Rücker; colocalisation prior sensitivity; and reverse MR for all 24 pairs. Items (i), (iii) and (vii) define or calibrate the primary axis analysis; (ii) changes the colocalisation interpretation; the rest are sensitivity analyses. The archived release contains the code and derived data.")
# discussion trims
repl={
'We asked whether the organ-axis structure reported':"We asked whether the organ-axis structure reported in microbiome MR survives the controls an axis claim requires. In a complete 211 × 18 matrix it does not. The partition carries a small excess correlation, but the excess remains after overlapping endpoints are removed (D = 0.042, P = 0.023), is no longer significant when spectra are deduplicated (D = −0.015, P = 0.71), and is non-significant once spectrum overlap is modelled (0.010, P = 0.66); a matrix containing no microbiome reproduces it (D = 0.103). No pair survives FDR correction. Colocalisation at the eQTL–endpoint level is mixed: six of twelve leading combinations have BF43 >3, but these do not establish a microbial–disease shared variant.",
'D = 0.0935 corresponds':"D = 0.0935 corresponds to a within-axis correlation of 0.136, modest before adjustment; the 16- and 12-spectrum analyses attribute most of it to endpoints that define one another. The outcome-only baseline reaches 0.103 without a single taxon, so D cannot be read as microbial organotropism. The residual D = 0.042 after removing four nested pairs is compatible with shared case–control architecture among the remaining endpoints.",
'The discrepancy with published screens':"The discrepancy with published screens is methodological rather than empirical. Screens reporting a taxon associated with several organs typically test many taxa against one endpoint, or several endpoints against one taxon, and read overlapping nominally significant results as an axis [6–8,10,12,40–44]. Such designs do not model shared cases, controls and genetic architecture, and rarely report endpoint correlations or a calibrated null. Applying the same nominal threshold to our matrix also produced 172 signals; what differs is the denominator. This does not make published associations artefacts, but their axis interpretation is not identified by the designs used [15,16].",
'Three observations are worth retaining':"Three observations are worth retaining. The ABO locus (FAM163B, ADAMTS13, SURF1) links blood-group antigens, von Willebrand factor and the microbiota; with the corrected BF43 it shows moderate eQTL–T2D sharing (15.2), compatible with pleiotropy rather than a microbial effect. FUT2 is both a Crohn's disease susceptibility locus and a microbiome quantitative trait locus, a canonical confounder for taxon–IBD claims, and LCT-MCM6 influences both dairy intake and Bifidobacterium abundance, so an instrument there cannot separate diet from microbe.",
'Several limitations bound these conclusions':"Several limitations bound these conclusions. The exposure is multi-ancestry and the outcome a Finnish isolate; overlap-adjusted MR [13,14] could not be run because the correlation between control groups was nearly constant (0.771–0.995, mean 0.968), leaving the overlap coefficient unidentified — a limit of identifiability, not evidence that overlap is absent, and for METSIM (531 participants, 2.9% of MiBioGen) the direction of any bias can be bounded but not removed. Reverse MR covered all 24 nominal pairs, but the reverse instruments were pruned by 1 Mb physical distance rather than LD clumping; because they derive from a single Finnish population, an ancestry-matched LD panel would have been applicable, and the absence of LD clumping is a limitation. Forward instruments were not LD-clumped because the exposure is multi-ancestry; 10 Mb physical pruning may retain correlated instruments. Exposure–disease colocalisation and coloc.susie were not performed; the analysis is an eQTL–endpoint check, not a test of a shared microbial–disease variant. In measurement, 16S resolves only to genus, one sample cannot capture temporal stability, and registry endpoints misclassify disease. In inference, the axis statistic depends on the partition, the four-axis scheme is a convention, multiple causal variants were not modelled [37], and analytic power reached 80% only near OR 1.25.",
'An external BMI→T2D positive control':"An external BMI→T2D positive control (GIANT/UKB BMI COJO instruments [46], FinnGen R12 T2D statistics [18], 457 variants, the same pipeline) detected the expected effect (OR 2.18, 95% CI 1.94–2.45; P = 8.3 × 10⁻³⁹); its high I² (89%) calibrates direction, not magnitude. Future screens should report the endpoint correlation matrix, remove nested definitions before testing axis structure, and calibrate the axis statistic against a spectrum-adjusted null and an outcome-only baseline."
}
for para in doc.paragraphs:
    for k,v in repl.items():
        if para.text.strip().startswith(k):
            set_text(para,v)
doc.save(p)
print('trimmed')
