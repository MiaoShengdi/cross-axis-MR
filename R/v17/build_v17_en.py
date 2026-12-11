# -*- coding: utf-8 -*-
import os
from docx import Document
from docx.shared import Pt, Inches, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

SRC = r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v15_投稿版\cross_axis_MR_BRR_英文稿_v15.docx'
OUT = r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\cross_axis_MR_BRR_英文稿_v17.docx'
os.makedirs(os.path.dirname(OUT), exist_ok=True)

doc = Document(SRC)

def set_text(para, text, bold=None, size=11, italic=False, align='justify'):
    for r in list(para.runs):
        r._element.getparent().remove(r._element)
    run = para.add_run(text)
    run.font.name = 'Times New Roman'
    run._element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')
    run.font.size = Pt(size)
    run.bold = bold if bold is not None else para.runs[0].bold if para.runs else False
    run.italic = italic
    if align == 'justify':
        para.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    elif align == 'center':
        para.alignment = WD_ALIGN_PARAGRAPH.CENTER
    elif align == 'left':
        para.alignment = WD_ALIGN_PARAGRAPH.LEFT
    pf = para.paragraph_format
    pf.line_spacing = 1.5
    pf.space_after = Pt(6)
    pf.space_before = Pt(0)

T = {}

T[4] = "Running title: Microbiome–organ axis MR"
T[6] = "Word count (main text, Sections 1–5; figure legends excluded): 4,120"
T[10] = ("Methods: We assembled the complete matrix of 211 MiBioGen taxa and 18 FinnGen R12 endpoints (3,798 pairs) "
"and analysed every pair by inverse-variance-weighted MR with fixed-effect estimates and upward standard-error inflation "
"for heterogeneity (Cochran Q/(L − 1); Rücker Q as sensitivity). Axis structure was quantified with a within-minus-between "
"correlation statistic (D) against 10,000 axis-label permutations, then tested against endpoint deduplication, a 12-spectrum "
"definition with seven duplicate pairs, spectrum adjustment and an outcome-only baseline of 1,500 random variants. We also "
"performed eQTL–endpoint colocalisation with a corrected BF43 that includes the (Q − 1) term, reverse MR for all 24 nominal "
"pairs, equivalence and threshold analyses, and a documented set of post hoc analyses.")
T[11] = ("Results: No pair survived false-discovery-rate correction globally or within endpoint (0/3,798). The axis partition "
"exceeded random partitions (D = 0.0935, P = 0.0007), but the excess was not axis-specific: it was still present after removing "
"four non-independent pairs (0.042, P = 0.023), remained at 0.051 in the 16-phenotype set (P = 0.024), and was no longer "
"significant when each of the 12 aetiological spectra was represented once (−0.015, P = 0.71); the same-axis term was not "
"significant after spectrum adjustment (0.010, P = 0.66). A matrix of 1,500 random variants, with no microbial exposure, "
"reproduced the contrast (D = 0.103, 95% CI 0.090–0.115). Colocalisation was mixed: the corrected BF43 for the twelve leading "
"eQTL–endpoint combinations ranged from 0.78 to 15.2 (11 >1, 6 >3), with the strongest signal at FAM163B/ABO–T2D; this is an "
"eQTL–endpoint signal, not evidence of a shared microbial–disease variant. Reverse MR was null in all 24 nominal pairs.")
T[12] = ("Conclusions: Organ-axis patterns in microbiome MR are not identifiable once endpoint non-independence is modelled; the "
"pattern is reproduced by endpoint architecture alone. Colocalisation at the eQTL–endpoint level is heterogeneous and does not "
"establish a microbial–disease shared variant. Full-matrix designs with explicit nesting and spectrum controls should precede "
"mechanistic interpretation.")

T[23] = ("Two nested groups were retained by design: inflammatory bowel disease is the union of ulcerative colitis and Crohn's "
"disease (three non-independent pairs), and psoriasis vulgaris is a subset of psoriasis ascertained from the same control pool "
"(482,181 controls in both; one further pair), giving four non-independent pairs. For deduplication we defined 12 aetiological "
"spectra: IBD (IBD, ulcerative colitis, Crohn's disease), coeliac disease, irritable bowel syndrome; psoriasis (psoriasis, "
"psoriasis vulgaris), atopic dermatitis, urticaria, acne, rosacea; mood disorder (major depression, anxiety), migraine; liver "
"disease (NAFLD, cirrhosis); and metabolic disease (type 2 diabetes, obesity). These 18 endpoints therefore contain seven duplicate "
"pairs within spectra (three within IBD, one within psoriasis, one within mood, one within liver and one within metabolic disease). "
"A 13-label definition that keeps depression and anxiety separate and keeps type 2 diabetes and obesity separate was retained as a "
"sensitivity analysis (six duplicate pairs), because the 12-spectrum definition intentionally combines type 2 diabetes and obesity.")

T[32] = ("For each taxon we formed a vector of 18 Z statistics, giving a 211 × 18 matrix, computed Spearman correlations between "
"all 153 endpoint pairs, and defined D as the mean same-axis correlation minus the mean different-axis correlation; D is descriptive, "
"and its magnitude is not an effect size.")
T[33] = ("Three nulls were used. Column shuffling (1,000 permutations) preserves each endpoint's marginal distribution and destroys "
"taxon–endpoint correspondence, testing whether any correspondence exists. Axis-label permutation (10,000 permutations) holds the "
"correlation matrix fixed and reassigns endpoints to axes while preserving the 5/6/3/4 sizes, testing whether the four-axis partition "
"explains more than an arbitrary partition of the same size (5.1 × 10⁸ possibilities). Exact enumeration of the 48 relabellings that "
"keep endpoints within their spectrum is degenerate: every spectrum lies inside one axis, so D is invariant (P = 1). The organ "
"partition is a coarsening of the spectrum partition, so the axis contrast must be tested by deduplication rather than relabelling.")
T[34] = ("We report the Mantel-type correlation between pair-wise correlations and the same-axis indicator [31] under the same "
"permutations, and fitted linear models on same-axis and same-spectrum indicators (R² descriptive, as the 153 pairs are not independent). "
"The primary model used the 12-spectrum definition with seven duplicate pairs; a 13-label/six-pair model was fitted as a sensitivity "
"analysis. We also removed nested endpoints (16-phenotype set), removed each axis in turn, and replaced the instrument matrix with "
"1,500 random variants as an outcome-only baseline. The random variants were drawn with MAF 5–95%, at least 100 kb apart, excluding "
"the MHC region (hg19 chr6:25–34 Mb), and with complete FinnGen summary statistics for all 18 endpoints; D was computed with Spearman "
"correlations, a 5,000-replicate SNP bootstrap for the confidence interval and 10,000 axis-label permutations for P. Average-linkage "
"clustering (distance = 1 − r) was compared with the four-axis partition by adjusted Rand index [32].")
T[36] = ("For 467 genes across 21 taxon–endpoint pairs at loci carrying at least one nominal taxon association, we tested colocalisation "
"between cis-eQTL [33,34] and each endpoint using coloc with default priors (p1 = p2 = 1 × 10⁻⁴, p12 = 1 × 10⁻⁵) and at p12 = 1 × 10⁻⁶, "
"1 × 10⁻⁵, 1 × 10⁻⁴ and 1 × 10⁻³ [35]. Because the H3 prior sums over Q − 1 alternative configurations, the Bayes factor comparing H4 "
"with H3 is BF43 = (PP.H4/PP.H3)/[p12/(p1p2(Q − 1))], where Q is the number of SNPs in the region; the uncorrected ratio omits the "
"(Q − 1) term and is biased downward by approximately Q − 1. Colocalisation was read as a check on the effector gene at a locus, not as "
"evidence for or against a microbial effect [36]; because multiple causal variants can mimic a shared signal, the single-causal-variant "
"assumption is a limitation rather than a validated result [37]. Exposure–disease colocalisation and coloc.susie were not performed; "
"this is an eQTL–endpoint check, not a shared-variant test.")
T[38] = ("Power was computed analytically for every pair: the minimum detectable OR at 80% power (mdes80 [22,38]) from each pair's "
"observed variant count and standard error, and the power to detect fixed effects of OR 1.10–1.30. Both assume the weighted estimate "
"equals the true effect and an inflation factor independent of it, so they are upper bounds. Power at each pair's own observed OR is a "
"post hoc transformation of the same P value and is not reported as independent evidence. We did not simulate outcomes: a simulation "
"planting the observed β as truth inherits the same optimism and adds no independent information.")
T[39] = ("We attempted to replicate three published taxon–endpoint associations. At the median power of these pairs (0.089), the "
"probability of observing zero of three under a true effect is (1 − 0.089)³ = 0.76, so the replication exercise is uninformative "
"either way; it is reported for completeness. A likelihood ratio was not calculated because the published effect sizes, not the "
"observed effects, are the appropriate denominator and were not available in a comparable scale for all three pairs.")
T[40] = ("Reverse-direction MR used genome-wide significant instruments for each endpoint (p < 5 × 10⁻⁸, 1 Mb physical pruning) with "
"inverse-variance weighting or the Wald ratio [20]; single-variant pairs were estimated by the Wald ratio. Because the reverse "
"instruments derive from a single Finnish population, an ancestry-matched LD panel (1000 Genomes EUR or FinnGen LD) would have been "
"applicable; LD clumping was not performed for the reverse direction, and the 1 Mb pruning may retain correlated variants at LCT and "
"T2D. This is a limitation, not a justification. Pairs without a usable instrument set are untested, not null. The unknown family and "
"unknown genus labels in MiBioGen are duplicate entries with identical summary statistics; the former was therefore estimated from the "
"same deposited summary statistics as the latter, giving 24 of 24 nominal pairs with a reverse estimate. Steiger filtering was applied "
"as a directional check [39]; liability-scale R² depends on prevalence assumptions unavailable in the public summaries, so the check is "
"approximate.")

T[50] = ("Robust estimators attenuated the nominal layer without abolishing it. Under the weighted median, 12 of 24 nominal pairs remained "
"nominally significant (smallest P = 0.006; median |log OR| 93% of the IVW estimate); MR-Egger and weighted mode left none (smallest "
"P = 0.119 and 0.061). No Egger intercept reached P < 0.05 after correction (Supplementary Table S7, panel G). MR-RAPS agreed in "
"direction with IVW for 93.5% of all pairs and all 24 nominal pairs; among the 24, all remained P < 0.05 and 14 P < 0.01, but none "
"survived global FDR. The MR-Egger slope was directionally concordant for 62.5% of the 24, and no slope reached P < 0.05. In "
"leave-one-out fits (Supplementary Table S3), 21 of 24 stayed below P < 0.05 after removing any single instrument, whereas 4 of 24 "
"stayed below P < 0.01 in every fit. Equivalence testing (Supplementary Table S8; Figure 2C) showed how little can be excluded: at "
"OR 1.10, 14.9% of pairs were equivalent to the null, 33.8% at 1.15 and 50.3% at 1.20; by endpoint the proportion at ±10% ranged from "
"51.2% (anxiety) and 48.8% (depression) to 0% for Crohn's disease, coeliac disease and acne.")
T[51] = ("Power bounded what the screen could see. For fixed effects, median power was 0.227 at OR 1.10, 0.426 at 1.15, 0.638 at 1.20, "
"0.808 at 1.25 and 0.914 at 1.30, and the median minimum detectable OR at 80% power was 1.247 (Figure S2A,B). Associations of the usual "
"magnitude could therefore be detected in a minority of pairs, so the nulls are uninformative about small effects rather than evidence "
"against them (Supplementary Table S9). These are analytic upper bounds, not simulations.")
T[58] = ("The excess did not disappear after removal of non-independence, but it was no longer attributable to the organ partition. "
"Excluding the four pairs generated by overlapping definitions and shared control pools (IBD–UC, IBD–CD, UC–CD, psoriasis–psoriasis "
"vulgaris) reduced D to 0.0415 (95% CI 0.005–0.080; permutation P = 0.023; bootstrap P = 0.028); the 16-phenotype set after removing "
"IBD and psoriasis vulgaris gave 0.0509 (95% CI 0.016–0.088; P = 0.024). With each of the 12 spectra represented once, D was −0.0148 "
"(95% CI −0.055 to 0.027; P = 0.707); across 48 representative choices, D ranged from −0.015 to 0.011 (median −0.001). In the primary "
"seven-pair model the same-spectrum indicator carried the structure (coefficient 0.406, SE 0.045, P = 1.3 × 10⁻¹⁵), whereas same-axis "
"added 0.010 (SE 0.023, P = 0.66); R² was 0.401. The 13-label/six-pair sensitivity gave a same-axis coefficient of 0.022 (SE not "
"reported in the text; P = 0.35) and a same-spectrum coefficient of 0.408 (P = 6.9 × 10⁻¹⁴; R² = 0.368). Average-linkage hierarchical "
"clustering (distance = 1 − r) gave an adjusted Rand index of −0.057 against the four-axis partition at k = 4.")
T[59] = ("To ask how much of D could arise without any taxon, we drew 1,500 random, approximately independent variants and computed the "
"same statistic on their FinnGen Z scores across the 18 endpoints, a matrix in which no microbial exposure enters. It reproduced the "
"contrast: within-axis r = 0.154, between-axis 0.051, D = 0.1029 (95% CI 0.090–0.115; 10,000 axis-label permutations P = 0.0002). The "
"instrument-based estimate lies inside that interval and is the smaller of the two (Figure 3D; Supplementary Table S4J). The contrast "
"is therefore a property of the endpoints themselves and is reproduced, not attenuated, when the microbiome is removed. The 1,500 "
"variants were sampled with MAF 5–95%, at least 100 kb apart, excluding the MHC region, and with complete FinnGen summary statistics; "
"the confidence interval uses a 5,000-replicate SNP bootstrap, and the P value uses the axis-label permutation null, not the bootstrap.")
T[60] = ("Directional consistency was incomplete: 15 of 18 endpoints showed higher within-axis than between-axis correlation, with IBS, "
"acne and rosacea reversed, and within-axis correlations were heterogeneous (gut 0.184, skin 0.056, brain 0.352, metabolic–liver 0.150; "
"Figure 3E; Figure S1A,B). Instrument-set clustering reduced the nominal layer to 22 taxa in 17 clusters at P < 0.01. The "
"margin-preserving curveball null reproduced both hit counts exactly by construction (P = 1.000), so the hit-count P value is not "
"reported; cross-axis recurrence matched its null (1 versus median 2, P = 0.994).")

T[63] = "3.4 Colocalisation is mixed at the eQTL–endpoint level"
T[64] = ("Across 588 gene–endpoint combinations (467 genes, 21 pairs), the median shared-variant posterior (PP.H4) was 0.078 at "
"p12 = 1 × 10⁻⁴ (twelve above 0.5, 0.51–0.94), but only FAM163B at ABO exceeded 0.5 at the default p12 = 1 × 10⁻⁵ (0.602); the shift "
"is in the prior. Using the corrected Bayes factor BF43 = (PP.H4/PP.H3)/[p12/(p1p2(Q − 1))], the twelve leading eQTL–endpoint "
"combinations ranged from 0.78 to 15.2 (11 >1, 6 >3); across all 588 combinations the median was 0.99, 277 were >1, 7 were >3, and "
"the maximum was 15.2. The strongest signals were FAM163B/ABO–T2D (15.2), ADAMTS13–T2D (4.9), PRPSAP1–rosacea (4.2), ADD2–psoriasis "
"vulgaris (3.7), ADD2–psoriasis (3.3) and ENSG00000183733–psoriasis vulgaris (3.2). Thus the evidence is not uniformly against a shared "
"variant: six of the twelve leading combinations exceed 3. These are eQTL–endpoint signals, however, and the strongest, FAM163B/ABO–T2D, "
"is compatible with pleiotropy at ABO; it does not establish a shared microbial–disease variant because exposure–disease colocalisation "
"was not performed.")
T[65] = ("A direct lead-variant check was weak: in none of the twelve combinations was the lead eQTL variant the same as the lead FinnGen "
"variant (0/12), and the leads were 5–490 kb apart; the eQTL signal at the FinnGen lead had |z| = 0.03–3.6. Because LD between the two "
"lead variants was not available for all pairs, this comparison alone cannot distinguish a shared signal from two distinct signals in "
"modest LD. Dropping the lead variant or narrowing the window to ±250 kb did not raise PP.H4 above 0.624 (Supplementary Table S11). We "
"therefore describe colocalisation as mixed rather than absent or present: the corrected BF43 supports eQTL–endpoint sharing at a "
"minority of loci, with ABO/FUT2 the only region in which the signals are close enough to warrant follow-up (Figure 4C, 4D). "
"Exposure–disease colocalisation and coloc.susie were not performed; this is an eQTL–endpoint check, not a shared-variant test.")

T[69] = ("All 24 nominal pairs had a usable instrument set for the reverse direction; all 24 were null (P = 0.053–0.98), with median F "
"34.5–57.0 (Figure S2C). Six retained a single variant after harmonisation and were estimated by the Wald ratio (P = 0.53–0.95). The "
"unknown family and unknown genus labels in MiBioGen are duplicate entries with identical summary statistics; the unknown-family "
"reverse estimate was therefore taken from the same deposited summary as unknown genus, so no pair remained untested (Supplementary "
"Table S12).")

T[72] = ("We asked whether the organ-axis structure reported in microbiome MR survives the controls an axis claim requires. In a complete "
"211 × 18 matrix it does not. The partition carries a small excess correlation, but the excess remains after overlapping endpoints are "
"removed (D = 0.042, P = 0.023), is no longer significant when spectra are deduplicated (D = −0.015, P = 0.71), and is reduced to a "
"non-significant conditional term once spectrum overlap is modelled (0.010, P = 0.66); a matrix containing no microbiome reproduces it "
"(D = 0.103). No pair survives FDR correction. Colocalisation at the eQTL–endpoint level is mixed: six of the twelve leading combinations "
"have BF43 >3, but these are eQTL–endpoint signals and do not establish a microbial–disease shared variant.")
T[73] = ("D = 0.0935 corresponds to a within-axis correlation of 0.136, modest even before adjustment, and the 16- and 12-spectrum analyses "
"attribute most of it to endpoints that define one another. The outcome-only baseline reaches 0.103 without a single taxon, so D cannot be "
"read as microbial organotropism, and the instrument-based value is the smaller. The persistence of D = 0.042 after removing the four "
"nested pairs is why we describe the axis signal as no longer significant after spectrum adjustment rather than as absent: the residual "
"is compatible with shared case–control architecture among the remaining endpoints.")
T[74] = ("The discrepancy with published screens is methodological rather than empirical. Screens reporting a taxon associated with several "
"organs typically test many taxa against one endpoint, or several endpoints against one taxon, and read the overlap of nominally significant "
"results as an axis [6–8,10,12,40–44]. Such designs do not model shared cases, controls and genetic architecture, and rarely report endpoint "
"correlations or a calibrated null. Applying the same nominal threshold to our matrix also produced 172 signals; what differs is the "
"denominator against which the pattern is judged. This does not make published associations artefacts, but their axis interpretation is not "
"identified by the designs used [15,16].")
T[75] = ("Three observations are worth retaining, with their status explicit. The ABO locus (FAM163B, ADAMTS13, SURF1) links blood-group "
"antigens, von Willebrand factor and the microbiota and has the highest posterior probability; with the corrected BF43 it shows moderate "
"eQTL–T2D sharing (15.2), which is compatible with pleiotropy rather than a microbial effect. FUT2 is both a Crohn's disease susceptibility "
"locus and a microbiome quantitative trait locus, a canonical confounder for taxon–IBD claims, and LCT-MCM6 influences both dairy intake and "
"Bifidobacterium abundance, so an instrument there cannot separate diet from microbe.")
T[76] = ("Several limitations bound these conclusions. The exposure is multi-ancestry and the outcome a Finnish isolate; overlap-adjusted MR "
"[13,14] could not be run because the correlation between control groups was nearly constant (0.771–0.995, mean 0.968), leaving the overlap "
"coefficient unidentified — a limit of identifiability, not evidence that overlap is absent, and for METSIM (531 participants, 2.9% of "
"MiBioGen) the direction of any bias can be bounded but not removed. Reverse MR covered all 24 nominal pairs, but the reverse instruments "
"were pruned by 1 Mb physical distance rather than LD clumping; because they derive from a single Finnish population, an ancestry-matched LD "
"panel would have been applicable, and the absence of LD clumping is a limitation. Forward instruments were not LD-clumped because the exposure "
"is multi-ancestry and no single reference panel matches all cohorts; 10 Mb physical pruning may retain correlated instruments. "
"Exposure–disease colocalisation and coloc.susie were not performed; the colocalisation analysis is an eQTL–endpoint check, not a test of a "
"shared microbial–disease variant. In measurement, 16S resolves only to genus, one sample cannot capture temporal stability, and registry "
"endpoints misclassify disease. In inference, the axis statistic depends on the partition supplied, the four-axis scheme is a convention, "
"multiple causal variants were not modelled [37], taxa are correlated so Li–Ji independence is not assumed [45], and analytic power reached "
"80% only near OR 1.25.")
T[77] = ("An external BMI→T2D positive control (GIANT/UKB BMI COJO instruments [46], FinnGen R12 T2D statistics [18], 457 variants, the same "
"pipeline) detected the expected effect (OR 2.18, 95% CI 1.94–2.45; P = 8.3 × 10⁻³⁹); its high I² (89%) calibrates direction, not magnitude. "
"Future screens should report the endpoint correlation matrix, remove nested definitions before testing axis structure, and calibrate the axis "
"statistic against a spectrum-adjusted null and an outcome-only baseline.")

T[81] = ("All summary statistics are publicly available from the MiBioGen consortium (https://mibiogen.gcc.rug.nl) and FinnGen "
"(https://www.finngen.fi). Derived matrices, the analysis code, the supplementary tables and the completed STROBE-MR checklist are archived on "
"GitHub (https://github.com/MiaoShengdi/cross-axis-MR) and Zenodo (DOI: 10.5281/zenodo.25017800).")
T[82] = ("The study was not pre-registered. The post hoc and sensitivity analyses are listed here and in the STROBE-MR checklist (item 9b), with "
"their status: (i) outcome-only random-variant baseline (1,500 variants; MAF 5–95%, ≥100 kb apart, MHC excluded, complete cases; 5,000-replicate "
"SNP bootstrap for the CI and 10,000 axis-label permutations for P); (ii) recalculation of BF43 with the (Q − 1) term; (iii) the 12-spectrum/"
"seven-pair definition used in the primary spectrum-adjusted model; (iv) the 13-label/six-pair sensitivity analysis; (v) the 16-phenotype set; "
"(vi) removal of the four nested pairs; (vii) TOST equivalence tests for all 3,798 pairs; (viii) MHC exclusion; (ix) MR-PRESSO and radial outlier "
"screening; (x) the BMI→T2D positive control; (xi) curveball permutation and Jaccard clustering; (xii) Cochran Q as the primary heterogeneity "
"statistic with Rücker Q as sensitivity; (xiii) colocalisation prior sensitivity and the ±250 kb/drop-lead scenarios; and (xiv) reverse MR for "
"all 24 nominal pairs. Items (i), (iii) and (vii) calibrate or define the primary axis analysis; (ii) changes the interpretation of colocalisation; "
"the remaining items are sensitivity analyses. The archived release contains the code and derived data used for this manuscript.")

T[94] = ("The authors used Doubao 2.1 (ByteDance) for language editing and code-assisted formatting, and DeepSeek V4.1 Flash (DeepSeek) for "
"reference checking and internal consistency review. No other generative AI tools were used. All AI-assisted output was reviewed and revised by "
"the authors, who take full responsibility for the content of the publication.")

for i, text in T.items():
    set_text(doc.paragraphs[i], text, size=11, align='justify')

# Headings: keep bold and left aligned
for i in [63]:
    set_text(doc.paragraphs[i], T[i], bold=True, size=11, align='left')

# Figure legends
set_text(doc.paragraphs[62], ("Figure 3 Axis structure and disease spectrum. (A) Mean correlation of MR Z scores within and between the four axes. "
"(B) Null distribution of the separation statistic D under 10,000 axis-label permutations, with the observed value marked (D = 0.0935, P = 0.0007). "
"(C) Pairwise correlations partitioned by nesting level: same axis and same disease spectrum (n = 7), same axis but different spectrum (n = 27) and "
"different axes (n = 119); horizontal bars are medians and the dotted line is the mean between-axis correlation. (D) D for successive endpoint sets: "
"all 18, removal of the four nested pairs, the 16-phenotype set, each family removed, and one representative per spectrum; the pale band is the "
"outcome-only random-variant baseline (0.103, 95% CI 0.090–0.115), the dashed line marks the baseline D, and the right-hand column gives the "
"permutation P value. For the one-per-spectrum row, the thick line is the bootstrap CI of the mean and the short tick is the range across all 48 "
"representative choices. (E) Within-minus-between correlation for each of the 18 endpoints, grouped by axis; the dashed line is zero and the "
"right-hand labels give the number of endpoints with a positive difference per axis (15 of 18 overall)."), size=9, align='justify')
set_text(doc.paragraphs[67], ("Figure 4 Colocalisation and heterogeneity. (A) Distribution of Cochran Q divided by its degrees of freedom "
"(df = L − 1) across all 3,798 pairs; values above one indicate standard-error inflation, which reaches 15.2-fold (maximum Q/df 232.5). (B) Pairs with "
"nominal P < 0.05 under a fixed-effect and under a Q-inflated random-effects model; no pair survives FDR in either. (C) Posterior probability of a "
"shared causal variant (PP.H4) at the default prior (p12 = 1 × 10⁻⁵) for the twelve combinations that ranked highest at p12 = 1 × 10⁻⁴; the corrected "
"BF43 values are reported in Supplementary Table S11. (D) PP.H4 for the five leading genes across four priors and two robustness scenarios evaluated at "
"the default prior; the robustness scenarios do not raise any gene above 0.624, and the higher values at p12 = 1 × 10⁻⁴ reflect the prior. (E) Pairs with "
"Cochran Q P < 0.05 (529), at least one MR-PRESSO outlier (120), at least one radial outlier (478), and re-estimated after outlier removal (119), among "
"all 3,798 pairs."), size=9, align='justify')
set_text(doc.paragraphs[101], ("Figure S2 Design calibration: power and reverse direction. (A) Minimum detectable odds ratio at 80% power (mdes80) for each pair, "
"grouped by axis; horizontal bars are medians and the y axis starts at OR = 1. (B) Cumulative power distribution for the four axes. (C) Reverse IVW or Wald "
"estimates for the 24 nominal pairs; disease is the exposure and taxon abundance the outcome, and estimates are in standard deviations of abundance per unit "
"log-odds of disease. Points are estimates (marker shape denotes axis: circle, gut; square, skin; triangle, brain; diamond, metabolic-liver; open markers "
"denote single-variant Wald ratios), horizontal lines are 95% confidence intervals, the dashed line is zero, and the numbers on the right are P values. All "
"24 pairs were estimable and none reached nominal significance; six single-variant pairs used the Wald ratio, and the unknown-family/unknown-genus duplicate "
"label was estimated from the same deposited summary statistics (Table S12)."), size=9, align='justify')

# Insert 2.9 after paragraph 42 (2.8 Software body)
from docx.oxml.ns import qn as _qn
anchor = doc.paragraphs[42]
def insert_after(anchor_para, text, bold=False, size=11, align='left'):
    new_p = anchor_para.insert_paragraph_before(text, style=anchor_para.style)
    # move the new paragraph after anchor
    anchor_para._p.addnext(new_p._p)
    for r in list(new_p.runs):
        r._element.getparent().remove(r._element)
    run = new_p.add_run(text)
    run.font.name = 'Times New Roman'
    run._element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')
    run.font.size = Pt(size)
    run.bold = bold
    new_p.alignment = WD_ALIGN_PARAGRAPH.LEFT if align == 'left' else WD_ALIGN_PARAGRAPH.JUSTIFY
    new_p.paragraph_format.line_spacing = 1.5
    new_p.paragraph_format.space_after = Pt(6)
    return new_p

# Insert heading and body in reverse order so they appear after 42
body_29 = ("The following analyses were added after the initial design. They are listed here so that the distinction between the primary analysis and post hoc "
"calibration is explicit; Supplementary Table S0 records the same list. (i) Outcome-only random-variant baseline: 1,500 variants were sampled with MAF 5–95%, "
"at least 100 kb apart, excluding the MHC region (hg19 chr6:25–34 Mb), with complete FinnGen summary statistics for all 18 endpoints; D was computed with "
"Spearman correlations, a 5,000-replicate SNP bootstrap for the confidence interval and 10,000 axis-label permutations for P. (ii) Recalculation of BF43 with "
"the (Q − 1) term in the H3 prior (588 gene–endpoint combinations). (iii) A 12-spectrum definition with seven duplicate pairs, used for the primary "
"spectrum-adjusted model. (iv) A 13-label definition with six duplicate pairs, retained as a sensitivity analysis. (v) A 16-phenotype set after removing IBD "
"and psoriasis vulgaris. (vi) Removal of the four nested pairs (IBD–UC, IBD–CD, UC–CD, psoriasis–psoriasis vulgaris). (vii) TOST equivalence tests for all "
"3,798 pairs. (viii) Reanalysis after excluding the MHC region. (ix) MR-PRESSO and radial outlier screening. (x) A BMI→T2D positive control. (xi) Curveball "
"permutation and Jaccard clustering of instrument sets. (xii) Cochran Q as the primary heterogeneity statistic with Rücker Q as sensitivity. (xiii) "
"Colocalisation prior sensitivity from p12 = 1 × 10⁻⁶ to 1 × 10⁻³ and the ±250 kb/drop-lead scenarios. (xiv) Reverse MR for all 24 nominal pairs, including "
"the unknown family/unknown genus duplicate label. Items (i), (iii) and (vii) calibrate or define the primary axis analysis; (ii) changes the interpretation of "
"colocalisation; the remaining items are sensitivity analyses. The conclusions about axis structure do not depend on items (ii) or (xiv); the colocalisation "
"conclusion is explicitly limited to eQTL–endpoint sharing.")
insert_after(doc.paragraphs[42], body_29, bold=False, size=11)
insert_after(doc.paragraphs[42], "2.9 Post hoc and sensitivity analyses", bold=True, size=11)

# Replace images 3 and 4 by relationship id
fig3 = r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\Figure3_rebuilt.png'
fig4 = r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\Figure4_revised.png'
for idx, img in [(2, fig3), (3, fig4)]:
    shape = doc.inline_shapes[idx]
    rId = shape._inline.graphic.graphicData.pic.blipFill.blip.embed
    part = doc.part.related_parts[rId]
    with open(img, 'rb') as f:
        part._blob = f.read()

doc.save(OUT)
print('saved', OUT)
