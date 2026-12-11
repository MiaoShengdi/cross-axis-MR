from docx import Document
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
p=r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\cross_axis_MR_BRR_英文稿_v17.docx'
doc=Document(p)
text=("No variant fell below the conventional F threshold, but F in a selected instrument set is not proof of strength: median F [19] was 21.05 and the minimum 14.59 across 2,804 variant–taxon records. Steiger filtering [39] passed 3,797 of 3,798 pairs. Three published associations were tested and none replicated; because power for effects of the published magnitude was low, the replication exercise is uninformative and reported only for completeness. At p < 5 × 10⁻⁸, 27 taxa and 30 records remain (486 pairs) but only 2 are estimable; at 1 × 10⁻⁶, 175 taxa and 336 records (3,150 pairs), 13 estimable and 5 nominal; at 1 × 10⁻⁵, all 211 taxa and 2,804 records (3,798 pairs) remain. The 1 × 10⁻⁵ threshold is therefore a documented compromise (Supplementary Table S13).")
para=doc.paragraphs[70]
run=para.add_run(text); run.font.name='Times New Roman'; run._element.rPr.rFonts.set(qn('w:eastAsia'),'宋体'); run.font.size=Pt(11)
para.alignment=WD_ALIGN_PARAGRAPH.JUSTIFY
doc.save(p)
print('restored')
