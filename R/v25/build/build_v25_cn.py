# -*- coding: utf-8 -*-
"""Build v25 Chinese manuscript from tagged text (tables and references reused from v24)."""
import copy, os, re
from docx import Document
from docx.shared import Pt, Mm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

BASE = r"E:\学弟的专刊投稿\cross_axis_MR"
SRC = os.path.join(BASE, r"v24_OriginalResearch\cross_axis_MR_OriginalResearch_中文稿_v24.docx")
FIGDIR = os.path.join(BASE, r"03_figures\v25")
OUTDIR = os.path.join(BASE, r"v25_OriginalResearch")
BODY = os.path.join(BASE, r"200_revision_round12\v25_body_cn.txt")

NAVY = RGBColor(0x1F, 0x3A, 0x5F)
INK = RGBColor(0x1A, 0x1A, 0x1A)
GREY = RGBColor(0x55, 0x55, 0x55)

items = []
with open(BODY, encoding="utf-8") as f:
    for ln in f:
        ln = ln.rstrip("\n")
        if not ln.strip():
            continue
        tag, _, rest = ln[1:].partition("|")
        items.append((tag, rest))

chars = 0
on = False
for tag, txt in items:
    if tag == "H1" and txt.startswith("1 引言"):
        on = True
    if tag == "H1" and txt.startswith("5 结论"):
        chars += len(txt)
        on = False
        continue
    if on and tag in ("P", "EQ"):
        chars += len(re.sub(r"\s", "", txt))

doc = Document(SRC)
tables = [copy.deepcopy(t._tbl) for t in doc.tables]
refs, started = [], False
for p in doc.paragraphs:
    t = p.text.strip()
    if p.style.name.startswith("Heading") and t in ("参考文献", "References"):
        started = True
        continue
    if started and t:
        refs.append(t)

body = doc.element.body
for child in list(body):
    if child.tag == qn("w:sectPr"):
        continue
    body.remove(child)

def para(text="", size=10.5, bold=False, align="just", before=0, after=5,
         color=INK, ls=1.25, indent=True):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.alignment = {"just": WD_ALIGN_PARAGRAPH.JUSTIFY, "center": WD_ALIGN_PARAGRAPH.CENTER,
                    "left": WD_ALIGN_PARAGRAPH.LEFT}[align]
    pf.space_before = Pt(before); pf.space_after = Pt(after)
    pf.line_spacing = ls
    pf.first_line_indent = Mm(7.4 if indent else 0)
    if text:
        r = p.add_run(text)
        r.font.name = "Times New Roman"
        r._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
        r.font.size = Pt(size); r.bold = bold
        r.font.color.rgb = color
    return p

def heading(text, level):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_before = Pt(12 if level == 1 else 8)
    pf.space_after = Pt(4)
    pf.line_spacing = 1.0
    r = p.add_run(text)
    r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
    r.font.size = Pt(12.5 if level == 1 else 11)
    r.bold = True
    r.font.color.rgb = NAVY

for tag, txt in items:
    if tag == "META":
        para(txt, size=9.5, color=GREY, after=2, align="left", indent=False)
    elif tag == "TITLE":
        para(txt, size=15, bold=True, align="center", after=4, indent=False, ls=1.15)
    elif tag == "TITLEEN":
        para(txt, size=10, align="center", after=8, color=GREY, indent=False, ls=1.1)
    elif tag == "AUTH":
        para(txt, size=11, align="center", after=2, indent=False)
    elif tag == "AFF":
        para(txt, size=9.5, align="center", after=2, color=GREY, indent=False)
    elif tag == "CORR":
        para(txt, size=9.5, align="center", after=6, color=GREY, indent=False)
    elif tag == "COUNT":
        para(txt.replace("{CN}", f"{chars:,}"), size=9.5, align="left", after=2, color=GREY, indent=False)
    elif tag == "ABSHEAD":
        heading("摘要", 1)
    elif tag == "KW2":
        para(txt, size=9.5, align="left", after=10, color=GREY, indent=False)
    elif tag == "H1":
        heading(txt, 1)
    elif tag == "H2":
        heading(txt, 2)
    elif tag == "P":
        para(txt)
    elif tag == "EQ":
        para(txt, size=10, align="center", after=5, before=2, indent=False)
    elif tag == "FIG":
        doc.add_picture(os.path.join(FIGDIR, txt.strip() + ".png"), width=Mm(165))
        lp = doc.paragraphs[-1]
        lp.alignment = WD_ALIGN_PARAGRAPH.CENTER
        lp.paragraph_format.space_before = Pt(8)
        lp.paragraph_format.space_after = Pt(3)
        lp.paragraph_format.keep_with_next = True
    elif tag == "CAP":
        m = re.match(r"(图 \d+\.)(.*)", txt, re.S)
        p = doc.add_paragraph()
        pf = p.paragraph_format
        pf.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        pf.space_before = Pt(0); pf.space_after = Pt(9); pf.line_spacing = 1.0
        pf.keep_together = True
        r1 = p.add_run(m.group(1) + " ")
        r1.font.name = "Times New Roman"; r1.font.size = Pt(8.5); r1.bold = True
        r1._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
        r2 = p.add_run(m.group(2).strip())
        r2.font.name = "Times New Roman"; r2.font.size = Pt(8.5)
        r2._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    elif tag in ("TAB1", "TAB2", "TAB3"):
        pcap = para(txt, size=9.5, bold=True, align="left", before=8, after=3, indent=False)
        pcap.paragraph_format.keep_with_next = True
        pcap._p.addnext(tables[int(tag[-1]) - 1])
    elif tag in ("TAB1NOTE", "TAB2NOTE", "TAB3NOTE"):
        para(txt, size=8.5, after=10, color=GREY, indent=False, ls=1.0)
    else:
        para(txt)

heading("参考文献", 1)
for r in refs:
    para(r, size=8.5, after=2, align="left", indent=False, ls=1.0)

os.makedirs(OUTDIR, exist_ok=True)
out = os.path.join(OUTDIR, "cross_axis_MR_OriginalResearch_中文稿_v25.docx")
doc.save(out)
print("saved", out, "chars", chars, "refs", len(refs))