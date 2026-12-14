# -*- coding: utf-8 -*-
"""Build v25 English manuscript (Original Research, 8 figures) from tagged text."""
import copy, os, re
from docx import Document
from docx.shared import Pt, Mm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn

BASE = r"E:\学弟的专刊投稿\cross_axis_MR"
SRC = os.path.join(BASE, r"v24_OriginalResearch\cross_axis_MR_OriginalResearch_英文稿_v24.docx")
FIGDIR = os.path.join(BASE, r"03_figures\v25")
OUTDIR = os.path.join(BASE, r"v25_OriginalResearch")
PARTS = [r"200_revision_round12\v25_body_en.txt",
         r"200_revision_round12\v25_body_en2.txt",
         r"200_revision_round12\v25_body_en3.txt"]

NAVY = RGBColor(0x1F, 0x3A, 0x5F)
INK = RGBColor(0x1A, 0x1A, 0x1A)
GREY = RGBColor(0x55, 0x55, 0x55)

lines = []
for p in PARTS:
    with open(os.path.join(BASE, p), encoding="utf-8") as f:
        for ln in f:
            ln = ln.rstrip("\n")
            if ln.strip():
                lines.append(ln)

def parse(ln):
    if not ln.startswith("#"):
        return ("P", ln)
    tag, _, rest = ln[1:].partition("|")
    return (tag, rest)

items = [parse(l) for l in lines]

# ---- word count of main text (Introduction .. Conclusion) ----
wc, on = 0, False
for tag, txt in items:
    if tag == "H1" and txt.startswith("1 Introduction"):
        on = True
    if tag == "H1" and txt.startswith("5 Conclusion"):
        on = False
        wc += len(txt.split())
        continue
    if on and tag in ("P", "EQ"):
        wc += len(txt.split())
WORDS = wc + 60  # section headings

doc = Document(SRC)
tables = [copy.deepcopy(t._tbl) for t in doc.tables]
refs = []
started = False
for p in doc.paragraphs:
    if p.style.name.startswith("Heading") and p.text.strip().lower() == "references":
        started = True
        continue
    if started and p.text.strip():
        refs.append(p.text.strip())

body = doc.element.body
for child in list(body):
    if child.tag == qn("w:sectPr"):
        continue
    body.remove(child)

def para(text="", size=11, bold=False, italic=False, align="just", before=0, after=6,
         color=INK, ls=1.15, indent=0):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.alignment = {"just": WD_ALIGN_PARAGRAPH.JUSTIFY, "center": WD_ALIGN_PARAGRAPH.CENTER,
                    "left": WD_ALIGN_PARAGRAPH.LEFT}[align]
    pf.space_before = Pt(before); pf.space_after = Pt(after)
    pf.line_spacing = ls
    pf.first_line_indent = Mm(indent)
    if text:
        r = p.add_run(text)
        r.font.name = "Times New Roman"
        r._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
        r.font.size = Pt(size); r.bold = bold; r.italic = italic
        r.font.color.rgb = color
    return p

def heading(text, level):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_before = Pt(12 if level == 1 else 9)
    pf.space_after = Pt(4)
    pf.line_spacing = 1.0
    r = p.add_run(text)
    r.font.name = "Times New Roman"
    r._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    r.font.size = Pt(13 if level == 1 else 11.5)
    r.bold = True
    r.font.color.rgb = NAVY
    return p

def add_table(idx, note=None):
    body.append(tables[idx])
    if note:
        para(note, size=8.5, after=10, color=GREY)

for tag, txt in items:
    if tag == "META":
        para(txt, size=10, color=GREY, after=2, align="left")
    elif tag == "TITLE":
        para(txt, size=15.5, bold=True, align="center", after=8)
    elif tag == "AUTH":
        para(txt, size=11, align="center", after=2)
    elif tag == "AFF":
        para(txt, size=9.5, align="center", after=2, color=GREY)
    elif tag == "CORR":
        para(txt, size=9.5, align="center", after=4, color=GREY)
    elif tag == "RUN":
        para(txt, size=9.5, align="left", after=2, color=GREY)
    elif tag == "KW":
        para(txt, size=9.5, align="left", after=2, color=GREY)
    elif tag == "COUNT":
        para(txt.replace("5,0XX", f"{WORDS:,}"), size=9.5, align="left", after=2, color=GREY)
    elif tag == "TABC":
        para(txt, size=9.5, align="left", after=2, color=GREY)
    elif tag == "ABSHEAD":
        heading("Abstract", 1)
    elif tag == "KW2":
        para(txt, size=9.5, align="left", after=10, color=GREY)
    elif tag == "H1":
        heading(txt, 1)
    elif tag == "H2":
        heading(txt, 2)
    elif tag == "P":
        para(txt)
    elif tag == "EQ":
        para(txt, size=10.5, align="center", after=6, before=2)
    elif tag == "FIG":
        n = txt.strip()
        doc.add_picture(os.path.join(FIGDIR, n + ".png"), width=Mm(170))
        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
        doc.paragraphs[-1].paragraph_format.space_before = Pt(10)
        doc.paragraphs[-1].paragraph_format.space_after = Pt(3)
        doc.paragraphs[-1].paragraph_format.keep_with_next = True
    elif tag == "CAP":
        m = re.match(r"(Figure \d+\.)(.*)", txt, re.S)
        p = doc.add_paragraph()
        pf = p.paragraph_format
        pf.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        pf.space_before = Pt(0); pf.space_after = Pt(10); pf.line_spacing = 1.0
        pf.keep_together = True
        r1 = p.add_run(m.group(1) + " ")
        r1.font.name = "Times New Roman"; r1.font.size = Pt(8.5); r1.bold = True
        r2 = p.add_run(m.group(2).strip())
        r2.font.name = "Times New Roman"; r2.font.size = Pt(8.5)
    elif tag in ("TAB1", "TAB2", "TAB3"):
        pcap = para(txt, size=9.5, bold=True, align="left", before=8, after=3)
        pcap.paragraph_format.keep_with_next = True
        pcap._p.addnext(tables[int(tag[-1]) - 1])
    elif tag in ("TAB1NOTE", "TAB2NOTE", "TAB3NOTE"):
        para(txt, size=8.5, after=10, color=GREY)
    else:
        para(txt)

heading("References", 1)
for r in refs:
    para(r, size=9, after=3, align="left", ls=1.0)

os.makedirs(OUTDIR, exist_ok=True)
out = os.path.join(OUTDIR, "cross_axis_MR_OriginalResearch_英文稿_v25.docx")
doc.save(out)
print("saved", out, "words", WORDS, "tables", len(tables), "refs", len(refs))
