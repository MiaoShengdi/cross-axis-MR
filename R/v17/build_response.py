# -*- coding: utf-8 -*-
import os
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn

OUT = r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\Response_to_third_round_comments_v17.docx'
os.makedirs(os.path.dirname(OUT), exist_ok=True)
doc = Document()

# page setup
for section in doc.sections:
    section.top_margin = Cm(2.2)
    section.bottom_margin = Cm(2.2)
    section.left_margin = Cm(2.4)
    section.right_margin = Cm(2.4)

style = doc.styles['Normal']
style.font.name = 'Times New Roman'
style.font.size = Pt(10.5)
style.element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')
style.paragraph_format.line_spacing = 1.5
style.paragraph_format.space_after = Pt(6)

def P(text, bold=False, size=10.5, align='justify', first_indent=True):
    p = doc.add_paragraph()
    run = p.add_run(text)
    run.bold = bold
    run.font.name = 'Times New Roman'
    run._element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')
    run.font.size = Pt(size)
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY if align == 'justify' else WD_ALIGN_PARAGRAPH.LEFT
    if first_indent:
        p.paragraph_format.first_line_indent = Cm(0.74)
    return p

def H(text, level=1):
    p = doc.add_paragraph()
    run = p.add_run(text)
    run.bold = True
    run.font.name = 'Times New Roman'
    run._element.rPr.rFonts.set(qn('w:eastAsia'), '黑体')
    run.font.size = Pt(13 if level == 1 else 11.5)
    p.paragraph_format.space_before = Pt(12)
    p.paragraph_format.space_after = Pt(6)
    return p

def bullet(text):
    p = doc.add_paragraph(style='List Bullet')
    run = p.add_run(text)
    run.font.name = 'Times New Roman'
    run._element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')
    run.font.size = Pt(10.5)
    p.paragraph_format.line_spacing = 1.5
    return p

# Title
title = doc.add_paragraph()
run = title.add_run('第三轮审稿意见逐条回复（v17）')
run.bold = True
run.font.name = 'Times New Roman'
run._element.rPr.rFonts.set(qn('w:eastAsia'), '黑体')
run.font.size = Pt(16)
title.alignment = WD_ALIGN_PARAGRAPH.CENTER

P('稿件：Organ-axis patterning of 211 MiBioGen taxa across 18 FinnGen endpoints: a full-matrix Mendelian randomization assessment', first_indent=False)
P('版本：v17（2026 年 12 月 12 日）；类型：Brief Research Report；正文主线 4,226 词（不含图注）。', first_indent=False)
P('感谢老师第三轮逐条核对。我们按“必须修改的问题”1.1–1.6 与“次要问题”2.1–2.6 全部重做；主分析未重跑，所有改动均可在 v17 正文、补充表 S0–S13 与 STROBE-MR 清单中对应。以下逐条说明。', first_indent=False)

H('一、必须修改的问题')

H('1.1 BF43 公式漏掉 SNP 对数，结论方向反了', 2)
P('意见正确。原式 BF43 = (PP.H4/PP.H3)/(p12/(p1p2)) 漏掉 H3 先验对 Q − 1 种替代配置的求和，正确公式为：')
P('BF43 = (PP.H4/PP.H3) / [p12/(p1p2(Q − 1))]，其中 Q 为区域 SNP 数。', first_indent=False, align='center')
P('按 S11 panel D 逐行重算后，588 个基因–终点组合的 BF43 中位为 0.987，277 个 >1，7 个 >3，最大 15.18；12 个领先 eQTL–终点组合为 0.78–15.2，其中 11 个 >1、6 个 >3。主要值如下（完整表见新增 S11b）：')
# table
rows = [
    ('FAM163B/ABO–T2D', '3,592', '0.142', '0.602', '15.18'),
    ('ADAMTS13–T2D', '3,624', '0.171', '0.230', '4.89'),
    ('PRPSAP1–酒渣鼻', '3,059', '0.119', '0.164', '4.19'),
    ('ADD2–银屑病寻常型', '3,924', '0.135', '0.200', '3.71'),
    ('ADD2–银屑病', '3,923', '0.093', '0.149', '3.26'),
    ('ENSG00000183733–银屑病寻常型', '3,924', '0.122', '0.175', '3.15'),
    ('CARD8-AS1–克罗恩病', '3,430', '0.281', '0.236', '2.88'),
]
table = doc.add_table(rows=1, cols=5)
table.style = 'Table Grid'
table.alignment = WD_TABLE_ALIGNMENT.CENTER
hdr = table.rows[0].cells
for i, h in enumerate(['基因/配对', 'SNP 数', 'PP.H3', 'PP.H4', '校正 BF43']):
    hdr[i].text = ''
    r = hdr[i].paragraphs[0].add_run(h); r.bold = True; r.font.size = Pt(9)
for row in rows:
    cells = table.add_row().cells
    for i, v in enumerate(row):
        cells[i].text = ''
        r = cells[i].paragraphs[0].add_run(v); r.font.size = Pt(9)
P('正文改动：摘要改为“共定位为混合结果：12 个领先组合校正 BF43 0.78–15.2（11 个 >1、6 个 >3），最强为 FAM163B/ABO–T2D；这是 eQTL–终点信号，不证明微生物–疾病共享变异”；3.4 节标题改为“Colocalisation is mixed at the eQTL–endpoint level”，并删除“full regional MiBioGen summaries unavailable”与“无位点支持共享因果变异”；讨论第 1、3 段与图 4C 图注同步改为混合表述；S11 表头公式与新增 BF43_corrected 列已更新，S11b 列出 12 个领先组合。ABO 的 15.2 只支持 eQTL–T2D 共享，与多效性一致，不证明菌群–T2D 因果。')

H('1.2 病因谱定义在各分析之间不一致，且改动未披露', 2)
P('意见正确。v15 同时残留 12 表型、13 标签/6 对与 v11 的 13 表型三套定义。v17 统一为：')
bullet('主定义：12 个病因谱、7 对谱内重复配对。IBD 谱含 IBD/UC/CD（3 对）；银屑病谱含银屑病/寻常型（1 对）；情绪谱含抑郁/焦虑（1 对）；肝谱含 NAFLD/肝硬化（1 对）；代谢谱含 T2D/肥胖（1 对）。')
bullet('敏感性定义：13 标签/6 对，即抑郁与焦虑分开、T2D 与肥胖分开。该定义在 2.1、2.5、3.3、S5 中明确标注为 sensitivity，不再与主定义混用。')
P('按主定义重算：剔除 4 对嵌套配对后 D = 0.0415（95% CI 0.005–0.080；置换 P = 0.023；bootstrap P = 0.028），16 表型集 D = 0.0509（P = 0.024），12 谱去重后 D = −0.0148（P = 0.707）；含 7 对重复配对的回归中 same_axis = 0.009993（SE 0.022777，P = 0.6615），same_spectrum = 0.413724（SE 0.045318，P = 1.796 × 10⁻¹⁸），R² = 0.400819；13 标签/6 对敏感性分析 same_axis = 0.021523（P = 0.3518），same_spectrum = 0.407839（P = 6.873 × 10⁻¹⁴），R² = 0.368448。')
P('正文把“disappeared/abolished”全部改为“no longer significant”；摘要“剔除 4 对后减半（0.042）”后补“仍显著（P = 0.023）”；并把纯结局随机变异基线提为主证据，谱去重作为敏感性分析。数据可用性声明与 S0 明确写出“12 谱/7 对为主定义，13 标签/6 对为敏感性分析，定义在修改中发生过变动”。S5 第 45 行已改，S5 末尾新增 7 对主模型与 6 对敏感性模型；图 3C/D 与图注同步。')

H('1.3 功效与似然比仍有错误', 2)
P('意见正确，已全部删除“各对自身观测 OR 下的功效（中位 0.089）”及其与 P 值一一对应的事后性质；正文只保留固定真 OR 下的解析功效：OR 1.10 时 0.227、1.15 时 0.426、1.20 时 0.638、1.25 时 0.808、1.30 时 0.914；mdes80 中位 1.247。')
P('似然比整段删除。v15 的 (1 − 0.089)³ = 0.76 只是分子，且分母不应使用全矩阵事后功效；v17 不再计算 LR，只写“由于对已发表量级效应的功效很低，该重复检验不提供信息，仅为完整起见报告”。2.7 与 3.5 两处均已改。')
P('mdes80 从 v11 的 1.157 变为 1.247，是因为 v12 起改为按每对实际 IVW 标准误逐对计算，而不是用统一近似；2.7 节已写明“由该对观测到的变异数与标准误求 mdes80”，并说明这是解析上界。')

H('1.4 共定位未开展的理由与回复信矛盾', 2)
P('意见正确。v15 一面写“区域 MiBioGen 汇总统计不可得”，一面在数据可用性声明写“全部汇总统计可从 MiBioGen 公开获取”，自相矛盾。v17 删除“不可得”作为理由，统一写：“Exposure–disease colocalisation and coloc.susie were not performed; this is an eQTL–endpoint check, not a shared-variant test.”')
P('同时承认直接 lead 变异核查较弱：12 个组合中 lead eQTL 与 lead FinnGen 变异相同者为 0/12，两者相距 5–490 kb；由于并非所有配对都能获得两个 lead 变异之间的 LD，单凭此不能区分共享信号与中等 LD 下的两个独立信号。结论限定为“共定位为混合，ABO 有中等 eQTL–T2D 共享，与多效性一致”，不再把“不同 lead 变异”当作否定共享变异的强证据。')

H('1.5 事后分析的披露不完整', 2)
P('意见正确。v17 在数据可用性声明、STROBE-MR 第 9b 项与 S0 三处列出同一份完整清单，共 12 类：')
for x in ['纯结局随机变异基线（1,500 个变异；MAF 5–95%、≥100 kb、剔除 MHC；5,000 次 SNP bootstrap CI；10,000 次轴标签置换）；',
          'BF43 加 (Q − 1) 项重算；',
          '12 谱/7 对主定义与 13 标签/6 对敏感性定义；',
          '16 表型集与剔除 4 对嵌套配对；',
          '全 3,798 对 TOST；',
          'MHC 区剔除；',
          'MR-PRESSO 与 radial 筛查；',
          'BMI→T2D 外部阳性对照；',
          'curveball 与 Jaccard 聚类；',
          'Cochran Q 与 Rücker Q；',
          '共定位先验敏感性；',
          '全部 24 对反向 MR。']:
    bullet(x)
P('并标注哪些用于定义/校准主分析（基线、谱定义、TOST），哪些改变解释（BF43 重算），哪些是敏感性分析。主分析膨胀统计量由 Rücker Q 改为 Cochran Q、coloc 默认先验的更换、谱定义的变动，均在此清单中。')

H('1.6 反向 MR 的两处说法需要核实', 2)
P('意见正确，已分别处理。')
P('（1）LD clumping：删除“暴露为多祖源、无单一面板”作为反向 MR 不做的理由。v17 明确写：反向工具来自单一芬兰人群，本可用 1000 Genomes EUR 或 FinnGen LD 参考做 clumping；本研究未做反向 LD clumping，1 Mb 物理剪枝可能在 LCT、T2D 等位点保留相关变异，这是局限而非理由。该句同时写入讨论局限与 STROBE 第 15 项。')
P('（2）unknown family：按 MiBioGen 编号核对后确认，unknown family 与 unknown genus 是重复标签，S2/S6 中共享终点 OR、SE、P、Q 与工具数完全一致；S12 中 MollicutesRF9 与 unknowngenus 的 IBD 反向结果也完全一致（β = −0.000415，SE = 0.020621，P = 0.98393，Q = 36.859，42 个 SNP）。因此 v17 用同一份已存放的汇总统计补上 unknown family–IBD 行，S12 新增该行，反向 MR 覆盖 24/24；正文改为“全部 24 个名义配对均有反向估计，24/24 阴性（P = 0.053–0.98）”，并注明重复标签的来源。不需要新下载 GCST90016954。')

H('二、次要问题')

H('2.1 curveball 的 P = 1.000 没有信息量', 2)
P('同意。保边际置换按构造固定命中总数，172 对与 24 对的 P = 1.000 不是证据。v17 删除两个命中数 P 值，只保留跨轴重现这一统计量（1 对 vs 零中位 2，P = 0.994），并说明原因。')

H('2.2 图表', 2)
P('图 3D 已重画，补齐正文两个关键中间集：剔除 4 对非独立配对（0.042，P = 0.023）与 16 表型集（0.051，P = 0.024）；“One per spectrum (12)”一行改为 48 种代表组合的范围，粗线为均值 bootstrap CI，短竖线为范围；逐一剔除各家族的标签与图注对齐。图 4C 保留 PP.H4 条形图，副标题改为“PP.H4 at p12 = 1e-5; BF43 in Table S11”，不再把旧 BF43 画进图中；12 个领先组合的校正 BF43 全部放入 S11b。图 3 与图 4 已替换进中英文稿。')

H('2.3 STROBE-MR 清单与正文不一致的 6 处', 2)
P('已逐项修正：')
bullet('10a：改为“three pairs had within-endpoint q < 0.20”，与正文 3 对一致。')
bullet('12b：改为 Cochran Q 在 2,208/3,798 对超过 df；Rücker Q 作为敏感性分析，不再混写。')
bullet('14：删除“abolished”，改为“no longer significant”，并补 D = 0.042（P = 0.023）与 D = −0.015（P = 0.71）。')
bullet('15：删除“regional MiBioGen summaries were unavailable”，改为“exposure–disease colocalisation and coloc.susie were not performed; this is an eQTL–endpoint check”。')
bullet('16：不再只填异质性数字，改为异质性解释：Cochran Q、I²、SE 膨胀、MR-PRESSO/radial 结果，以及最大异质性为 MHC 假象而非分类单元效应。')
bullet('9b：补全 12 类事后/敏感性分析，与数据可用性声明、S0 完全一致。')
P('此外，第 12a 项由 23/24 改为 24/24；第 13 项删除事后功效，只保留固定 OR 功效与 mdes80；第 17 项补反向 1 Mb 剪枝局限。')

H('2.4 补充表残留', 2)
P('S2 已加 id.exposure 列（3,798 行，按 MR_primary.csv 行序写入 MiBioGen 标识符），12 个 unknown genus 行可区分；S5 第 45 行改为 12 谱/7 对，并在表末新增 7 对主模型与 6 对敏感性模型；S6 标题由 P < 0.05 改为 P < 0.01；S0 改为 v17 并写明版本与改动；S12 标题改为 24 对并新增 unknown family 行；S11 公式、BF43_corrected 列与 S11b 已更新。')

H('2.5 随机变异基线的方法描述', 2)
P('已在 2.5 与 3.3 补全：从 18 个终点均有完整 FinnGen 汇总统计的变异中抽取 1,500 个；MAF 5–95%；彼此间距 ≥100 kb；剔除 MHC 区（hg19 chr6:25–34 Mb）；不做 PriMo，直接用 FinnGen Z 分数计算 18×18 Spearman 相关矩阵；D 为轴内平均相关减轴间平均相关。置信区间用 5,000 次 SNP bootstrap；P = 0.0002 对应 10,000 次轴标签置换零分布，不是 bootstrap。该基线不含任何微生物暴露，是本文的核心证据。')

H('2.6 参考文献 9 与 12；AI 声明', 2)
P('两篇文献均可解析：')
bullet('参考文献 9：Malgesini A, Marsiglia MD, Borghi E, Marzano AV, Nazzaro G. The emerging role of gut microbiota in inflammatory skin diseases: a systematic review. Exp Dermatol. (2026) 35(3):e70234. doi: 10.1111/exd.70234。')
bullet('参考文献 12：Shi S, Baranova A, Cao H, Zhang F. Causal associations between gut microbiota and autism spectrum disorder and attention-deficit/hyperactivity disorder: a two-sample Mendelian randomization study. Front Genet. (2026) 17:1972696. doi: 10.3389/fgene.2026.1972696。')
P('两篇的 DOI 落地页与 Crossref 元数据已核对；如需，我们可在投稿系统中附上首页截图。AI 声明已改为“豆包 2.1 用于语言润色与代码辅助排版，DeepSeek V4.1 Flash 用于参考文献核查与内部一致性复核”，不再出现 Kimi。')

H('三、总体说明')
P('v17 保留 v15 的全部主分析数字（172/24/3、λGC 0.737、D = 0.0935、24 个名义配对），只修正计算与表述：BF43 加 (Q − 1) 项后共定位改为混合；病因谱统一为 12 谱/7 对并把随机基线提为主证据；删除事后功效与似然比；反向 MR 补到 24/24；补充表与 STROBE 同步。我们没有重跑主分析，也没有改变任何主分析结论的方向；改动最多的是共定位解释与“消失”的措辞。')
P('如老师认可，我们将以 v17 英文稿、中文稿、S1–S13、STROBE-MR 清单与 Cover Letter 作为投稿包提交。')

doc.save(OUT)
print('saved', OUT)
