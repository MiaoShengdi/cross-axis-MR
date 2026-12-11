# -*- coding: utf-8 -*-
import docx, re, os, shutil, copy
from docx.shared import Cm, Pt
from docx.text.paragraph import Paragraph

SRC_DIR = r'E:\学弟的专刊投稿\cross_axis_MR\v18_OriginalResearch'
DST_DIR = r'E:\学弟的专刊投稿\cross_axis_MR\v19_OriginalResearch'
FIG = r'E:\学弟的专刊投稿\cross_axis_MR\v18_OriginalResearch\Figures6'
os.makedirs(DST_DIR, exist_ok=True)

EN_CAPS = [
("Figure 1. Study design, instrument strength and design calibration. ",
 "(A) Schematic of the 211 x 18 matrix and the inferential sequence. Exposure data are from MiBioGen (18,340 participants, 24 cohorts, multi-ancestry, 16S relative abundance); outcome data are from FinnGen R12 (18 endpoints, Finnish ancestry). The five gates are column shuffling, axis-label permutation, endpoint deduplication, spectrum adjustment and the outcome-only baseline. An axis claim is supported only if all five gates pass; a sixth, leave-one-out deletion, tests whether the conclusion depends on one taxon or endpoint (Figure 6B,D). Table 3 gives the corresponding reporting checklist and Table 2 the parameter provenance. "
 "(B) Pairs detected at each nominal threshold (filled) against the null expectation (light), on a log scale. "
 "(C) Q-Q plot of observed against expected -log10 P; the genomic inflation factor is 0.737 and the tail is deflated, not inflated. "
 "(D) Minimum detectable odds ratio at 80% power (mdes80) for each pair, grouped by axis; horizontal bars are medians. Power is analytic and assumes the weighted estimate equals the true effect; it is an upper bound. No post hoc power at the observed effect is shown."),
("Figure 2. The primary screen and the 24 nominal pairs. ",
 "(A) Volcano plot of all 3,798 pairs; the dashed line is the Bonferroni threshold and no pair passes global FDR. "
 "(B) Forest plot of the 24 nominal pairs, ordered by axis; points are IVW estimates, horizontal lines are 95% confidence intervals, and the coeliac estimate is the family-level Family XIII estimate. "
 "(C) Distribution of the F statistic per variant-taxon record; the dashed line is F = 10 and the minimum is 14.6. "
 "(D) Proportion of pairs equivalent to the null at TOST margins of +-10%, +-15% and +-20%; bars are all pairs and dots are the 18 endpoint-specific proportions. "
 "(E) Change in log OR after removing the MHC region for the four pairs that moved by more than 0.10 log units; the AD3011-coeliac pair is the largest artefact."),
("Figure 3. Axis structure and disease-spectrum dependence. ",
 "(A) Mean correlation of MR Z scores within and between the four axes. "
 "(B) Null distribution of the separation statistic D under 10,000 axis-label permutations; the observed D is 0.0935 and the permutation P = 0.0007. "
 "(C) Pairwise correlations partitioned by shared axis and shared spectrum (n = 7, 27 and 119 pairs); black bars are medians. "
 "(D) D and 95% bootstrap confidence intervals for the full set, the pair-deduplicated set, the 16-endpoint set, the 12-spectrum set and the outcome-only baseline; the dashed line is the outcome-only baseline. "
 "(E) Within-minus-between correlation for each endpoint, grouped by axis; 15 of 18 endpoints have a positive difference."),
("Figure 4. Dependence structure, colocalisation and heterogeneity. ",
 "(A) Complete Spearman correlation matrix of MR Z scores across the 18 endpoints. Outcomes are ordered by organ axis and, within axis, by aetiological spectrum; white lines separate the four axes, and black outlines mark the four nested pairs (IBD-UC, IBD-CD, UC-CD and psoriasis-psoriasis vulgaris). "
 "(B) Mean correlation between aetiological spectra; diagonal cells are within-spectrum means (dashes mark spectra represented by a single endpoint, for which no within-spectrum pair exists), and off-diagonal cells are means across all endpoint pairs belonging to the two spectra. The diagonal blocks are larger than the off-diagonal blocks, showing that the finest level of dependence is the disease spectrum rather than the organ axis. "
 "(C) PP.H4 at p12 = 1 x 10-5 for the 12 leading gene-endpoint combinations; the dashed line is PP.H4 = 0.5. "
 "(D) PP.H4 across the prior grid (p12 = 1 x 10-6 to 1 x 10-3) and the sensitivity scenarios (drop lead SNP and +-250 kb window). "
 "(E) Density of Cochran Q P values; the dashed line is P = 0.05 and 529 pairs (13.9%) fall below it. The corrected BF43 values are reported in the text and Supplementary Table S11b; the figure shows posteriors, which are prior-dependent."),
("Figure 5. Heterogeneity and sensitivity to the MHC region. ",
 "(A) Number of pairs with Q P < 0.05 (529), at least one MR-PRESSO outlier (120), at least one radial outlier (478) and retained after re-estimation (119); 3,798 pairs in total. "
 "(B) The four pairs that moved by more than 0.10 log units after MHC exclusion; the AD3011-coeliac pair moves by +2.33 log units. "
 "(C) Distribution of Cochran Q divided by its degrees of freedom (df = L - 1); values above one indicate overdispersion. "
 "(D) Number of nominal pairs under the fixed-effect and Q-inflated standard errors; no pair is FDR-significant under either model. "
 "(E) Log odds ratio for all 3,798 pairs with all instruments (x) against the estimate after removing variants in hg19 chr6:25-34 Mb (y); the diagonal is unchanged. MHC exclusion leaves the threshold counts and D unchanged."),
("Figure 6. Reverse-direction MR and matrix-level influence. ",
 "(A) Reverse-direction MR for all 24 nominal pairs. Points are reverse-direction beta estimates (disease to taxon) and horizontal lines are 95% confidence intervals; the dashed line is the null. Rows are grouped by axis and ordered by P within axis; the two columns are split for legibility. Six pairs were estimated by the Wald ratio after harmonisation; the remaining 18 used IVW. The unknown-family and unknown-genus rows are duplicate labels with identical deposited summary statistics. All 24 estimates are compatible with the null (P = 0.053-0.984). "
 "(B) Distribution of D after deleting each of the 211 taxa; the dashed line is the full-matrix D (0.0935). All 211 fits remain positive (range 0.0865-0.0954; median 0.0938). "
 "(C) Change in D against FinnGen case count on a log scale, with points coloured by axis; the relationship is not monotonic. "
 "(D) D after deleting each of the 18 endpoints, ordered by D and coloured by axis; the dashed line is the full-matrix D. Removing IBD lowers D to 0.0650 (-30.4%), whereas removing rosacea raises it to 0.1220 (+30.5%). This is a deletion analysis, not a confidence interval: it identifies which rows and columns the statistic depends on."),
]

CN_CAPS = [
("图 1. 研究设计、工具强度与设计校准。",
 "(A) 完整 211 × 18 矩阵及推断顺序示意。暴露数据来自 MiBioGen（18,340 名参与者、24 个队列、多祖先、16S 相对丰度）；结局数据来自 FinnGen R12（18 个终点、芬兰祖先）。五道闸门依次为列打乱、轴标签置换、终点去重、病因谱校正和纯结局基线。只有五道闸门全部通过，器官轴主张才成立；第六项逐一剔除分析检验结论是否依赖单一分类单元或终点（图 6B、D）。表 3 给出相应报告清单，表 2 给出参数溯源。"
 "(B) 各名义阈值下观察到的配对数（实心）与零假设期望（空心），对数尺度。"
 "(C) 观察 −log10 P 与期望 −log10 P 的 Q–Q 图；基因组膨胀因子为 0.737，尾部不是膨胀而是收缩。"
 "(D) 每对在 80% 效能下的最小可检测比值比（mdes80），按轴分组；横线为中位数。效能为解析计算，并假定加权估计等于真实效应；它是上限，不是模拟。"),
("图 2. 主筛查与 24 个名义配对。",
 "(A) 3,798 对的火山图；虚线为 Bonferroni 阈值，无一对通过全局 FDR。"
 "(B) 24 个名义配对的森林图，按轴排列；点为 IVW 估计，横线为 95% 置信区间，乳糜泻显示为科水平的 Family XIII 估计。"
 "(C) 每个变异–分类单元记录的 F 统计量分布；虚线为 F = 10，最小值为 14.6。"
 "(D) 在 TOST ±10%、±15%、±20% 边界下等效于零的配对比例；柱为全部配对，点为 18 个终点各自的比例。"
 "(E) 剔除 MHC 区域后 log OR 的变化；移动超过 0.10 个对数单位的四对已标出，AD3011–乳糜泻配对移动最大。"),
("图 3. 轴结构与疾病谱依赖。",
 "(A) 四个轴内与轴间 MR Z 分数的平均相关。"
 "(B) 10,000 次轴标签置换下分离统计量 D 的零分布；观察值 D = 0.0935，置换 P = 0.0007。"
 "(C) 按共享轴与共享病因谱分层的配对相关（n = 7、27、119）；黑线为中位数。"
 "(D) 完整集、配对去重集、16 终点集、12 病因谱集和纯结局基线的 D 及 95% bootstrap 置信区间；虚线为纯结局基线。"
 "(E) 各终点的轴内减轴间相关，按轴分组；18 个终点中 15 个为正。"),
("图 4. 依赖结构、共定位与异质性。",
 "(A) 18 个终点间 MR Z 分数的完整 Spearman 相关矩阵。终点按器官轴排列，轴内按病因谱排列；白线分隔四个轴，黑框标出四对嵌套终点（IBD–UC、IBD–CD、UC–CD、银屑病–银屑病寻常型）。"
 "(B) 病因谱水平平均相关矩阵；对角线为谱内均值（短横线表示该谱仅由一个终点代表，不存在谱内配对），非对角线为两谱全部终点对的均值。对角线块大于非对角线块，说明最细的依赖层级是疾病谱，而不是器官轴。"
 "(C) p12 = 1 × 10⁻⁵ 下 12 个领先基因–终点组合的 PP.H4；虚线为 PP.H4 = 0.5。"
 "(D) 先验网格（p12 = 1 × 10⁻⁶ 至 1 × 10⁻³）与敏感性情形（弃用领先 SNP、±250 kb 窗口）下的 PP.H4。"
 "(E) Cochran Q P 值密度；虚线为 P = 0.05，529 对（13.9%）低于该阈值。校正后的 BF43 值见正文和补充表 S11b；图中展示后验概率，依赖先验。"),
("图 5. 异质性与 MHC 区域敏感性。",
 "(A) Q P < 0.05（529 对）、至少一个 MR-PRESSO 离群值（120 对）、至少一个径向离群值（478 对）以及重新估计后仍保留（119 对）的配对数；总配对 3,798。"
 "(B) 剔除 MHC 区域后移动超过 0.10 个对数单位的四对；AD3011–乳糜泻配对移动 +2.33 个对数单位。"
 "(C) Cochran Q 除以其自由度（df = L − 1）的分布；大于 1 表示过度离散。"
 "(D) 固定效应与 Q 膨胀固定效应模型下名义显著的配对数；两种模型均无配对通过 FDR。"
 "(E) 全部 3,798 对含全部工具变量的 log OR 与剔除 hg19 chr6:25–34 Mb 后估计的散点；对角线不变。MHC 剔除不改变阈值计数与 D。"),
("图 6. 反向 MR 与矩阵层面的影响分析。",
 "(A) 24 个名义配对的反向 MR。点为反向 β 估计（疾病 → 分类单元），横线为 95% 置信区间；虚线为零。行按轴分组，轴内按 P 排序；为便于阅读分为两列。六个配对在协调后仅保留一个变异，用 Wald 比估计；其余 18 个用 IVW。未知科与未知属为同一份 deposited 汇总统计的重复标签。24 个估计均与零兼容（P = 0.053–0.984）。"
 "(B) 逐一剔除 211 个分类单元后 D 的分布；虚线为全矩阵 D（0.0935）。211 次拟合均为正（范围 0.0865–0.0954；中位 0.0938）。"
 "(C) D 的变化对 FinnGen 病例数（对数尺度）的散点，点按轴着色；关系非单调。"
 "(D) 逐一剔除 18 个终点后的 D，按 D 排序并按轴着色；虚线为全矩阵 D。剔除 IBD 使 D 降至 0.0650（−30.4%），剔除酒渣鼻使 D 升至 0.1220（+30.5%）。这是删除分析，不是置信区间：它识别统计量依赖哪些行与列。"),
]

EN_PANEL = {(2,'A'):'Figure 1B',(2,'B'):'Figure 1C',(2,'C'):'Figure 1D',
            (3,'A'):'Figure 2A',(3,'B'):'Figure 2B',(3,'C'):'Figure 2D',(3,'D'):'Figure 2E',
            (4,'A'):'Figure 3A',(4,'B'):'Figure 3B',(4,'C'):'Figure 3C',(4,'D'):'Figure 3D',(4,'E'):'Figure 3E',
            (6,'A'):'Figure 5C',(6,'B'):'Figure 5D',(6,'C'):'Figure 4C',(6,'D'):'Figure 4D',(6,'E'):'Figure 5A',
            (8,'A'):'Figure 5E',(8,'B'):'Figure 5B',(8,'C'):'Figure 4E',
            (9,'A'):'Figure 6B',(9,'B'):'Figure 6C',(9,'C'):'Figure 6D',
            (5,'A'):'Figure 4A',(5,'B'):'Figure 4B'}
EN_WHOLE = {(1,None):'Figure 1',(7,None):'Figure 6A',(5,None):'Figure 4A,B',(9,None):'Figure 6B,D'}

CN_PANEL = {(2,'A'):'图 1B',(2,'B'):'图 1C',(2,'C'):'图 1D',
            (3,'A'):'图 2A',(3,'B'):'图 2B',(3,'C'):'图 2D',(3,'D'):'图 2E',
            (4,'A'):'图 3A',(4,'B'):'图 3B',(4,'C'):'图 3C',(4,'D'):'图 3D',(4,'E'):'图 3E',
            (6,'A'):'图 5C',(6,'B'):'图 5D',(6,'C'):'图 4C',(6,'D'):'图 4D',(6,'E'):'图 5A',
            (8,'A'):'图 5E',(8,'B'):'图 5B',(8,'C'):'图 4E',
            (9,'A'):'图 6B',(9,'B'):'图 6C',(9,'C'):'图 6D',
            (5,'A'):'图 4A',(5,'B'):'图 4B'}
CN_WHOLE = {(1,None):'图 1',(7,None):'图 6A',(5,None):'图 4A、B',(9,None):'图 6B、D'}

def process(src, dst, caps, panel_map, whole_map, specials, hdr_old, hdr_new, cap_re, name):
    doc = docx.Document(src)
    # locate drawings and captions
    draw_paras, cap_paras = [], {}
    for p in doc.paragraphs:
        if '<w:drawing' in p._p.xml:
            draw_paras.append(p)
        m = re.match(cap_re, p.text.strip())
        if m:
            cap_paras[int(m.group(1))] = p
    # map figure number -> preceding drawing paragraph
    body = doc.element.body
    fig2img, last_draw = {}, None
    for child in body.iterchildren():
        if child.tag.endswith('}p'):
            p = Paragraph(child, doc)
            if '<w:drawing' in child.xml:
                last_draw = p
            m = re.match(cap_re, p.text.strip())
            if m and last_draw is not None:
                fig2img[int(m.group(1))] = last_draw
    print(name, 'drawings', len(draw_paras), 'captions', sorted(cap_paras), 'mapped', sorted(fig2img))
    # drop old 7-9
    for n in (7, 8, 9):
        for par in (fig2img.get(n), cap_paras.get(n)):
            if par is not None:
                par._p.getparent().remove(par._p)
    # replace images 1-6
    for n in range(1, 7):
        p = fig2img[n]
        for r in list(p.runs):
            r._r.getparent().remove(r._r)
        p.add_run().add_picture(os.path.join(FIG, 'Figure%d.png' % n), width=Cm(17.78))
    # captions
    for n in range(1, 7):
        p = cap_paras[n]
        prefix, bodytxt = caps[n - 1]
        runs = list(p.runs)
        keep = runs[0]._r
        for r in runs[1:]:
            r._r.getparent().remove(r._r)
        from docx.text.run import Run
        r0 = Run(keep, p)
        r0.text = prefix
        r0.bold = True
        r1 = p.add_run(bodytxt)
        # copy font from r0
        r1.font.size = r0.font.size
        r1.font.name = r0.font.name
    # renumber references
    S = specials
    keys = list(S)
    def restore(t):
        for i, k in enumerate(keys):
            t = t.replace('@@%d@@' % i, S[k])
        return t
    pat_panel = re.compile(r'(Figure\s?|图\s?)(\d+)([A-Z])(?![A-Za-z])')
    pat_whole = re.compile(r'(Figure\s?|图\s?)(\d+)(?![A-Z0-9])')
    conv_panel = {(k[0], k[1]): v for k, v in panel_map.items()}
    conv_whole = {(k[0], None): v for k, v in whole_map.items()}
    logs = []
    for p in doc.paragraphs:
        if re.match(cap_re, p.text.strip()):
            continue
        for r in p.runs:
            if 'Fig' not in r.text and '图' not in r.text:
                continue
            t0 = r.text
            t = t0
            # placeholders for multi-panel strings
            for k in S:
                t = t.replace(k, '@@%d@@' % list(S).index(k))
            def rep_panel(m):
                n, L = int(m.group(2)), m.group(3)
                if (n, L) in conv_panel:
                    logs.append((t0[:60], m.group(0), conv_panel[(n, L)]))
                    return conv_panel[(n, L)]
                return m.group(0)
            t = pat_panel.sub(rep_panel, t)
            def rep_whole(m):
                n = int(m.group(2))
                if (n, None) in conv_whole:
                    logs.append((t0[:60], m.group(0), conv_whole[(n, None)]))
                    return conv_whole[(n, None)]
                return m.group(0)
            t = pat_whole.sub(rep_whole, t)
            t = restore(t)
            if t != t0:
                r.text = t
    # header counts
    for p in doc.paragraphs:
        for r in p.runs:
            if hdr_old in r.text:
                r.text = r.text.replace(hdr_old, hdr_new)
    doc.save(dst)
    # report leftovers
    print('--- leftover figure mentions in', name)
    for p in doc.paragraphs:
        if re.match(cap_re, p.text.strip()):
            continue
        for m in re.finditer(r'(Figure\s?\d+[A-Z]?(?:,\s?[A-Z])?|图\s?\d+[A-Z]?(?:、[A-Z])?)', p.text):
            pass
    return logs

# EN
spec_en = {'Figure 4A,B':'Figure 3A,B', 'Figure 8A,B':'Figure 5E,5B', 'Figure 8C,D':'Figure 4E and Figure 5A'}
logs = process(os.path.join(SRC_DIR, 'cross_axis_MR_OriginalResearch_英文稿_v18.docx'),
               os.path.join(DST_DIR, 'cross_axis_MR_OriginalResearch_英文稿_v19.docx'),
               EN_CAPS, EN_PANEL, EN_WHOLE, spec_en,
               'Figures: 9; Tables: 3', 'Figures: 6; Tables: 3', r'Figure (\d+)\.', 'EN')
for l in logs: print(l)
spec_cn = {'图 4A、B':'图 3A、B', '图 8A、B':'图 5E、B', '图 8C、D':'图 4E 与图 5A'}
logs = process(os.path.join(SRC_DIR, 'cross_axis_MR_OriginalResearch_中文稿_v18.docx'),
               os.path.join(DST_DIR, 'cross_axis_MR_OriginalResearch_中文稿_v19.docx'),
               CN_CAPS, CN_PANEL, CN_WHOLE, spec_cn,
               '图：9 幅；表：3 个', '图：6 幅；表：3 个', r'图 (\d+)\.', 'CN')
for l in logs: print(l)
print('done')
