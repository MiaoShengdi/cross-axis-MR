from docx import Document
from docx.shared import Pt
p=r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\cross_axis_MR_BRR_英文稿_v17.docx'
d=Document(p)
desired=['Shengdi Miao: Conceptualization; Funding acquisition; Methodology; Project administration; Supervision; Writing – review & editing.',
'Jinxin Wu: Data curation; Funding acquisition; Investigation; Validation; Writing – review & editing.',
'Yong Zhang: Conceptualization; Funding acquisition; Resources; Supervision; Writing – review & editing.']
paras=[p for p in d.paragraphs if p.text.strip().startswith(('Shengdi Miao:','Jinxin Wu:','Yong Zhang:'))]
assert len(paras)==3, len(paras)
for para,text in zip(paras,desired):
    for r in list(para.runs): r._element.getparent().remove(r._element)
    r=para.add_run(text); r.font.name='Times New Roman'; r.font.size=Pt(11)
d.save(p)
print([p.text[:20] for p in paras])
