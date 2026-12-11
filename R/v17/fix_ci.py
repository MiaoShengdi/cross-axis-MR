from docx import Document
for p in [r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\cross_axis_MR_BRR_英文稿_v17.docx',r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\cross_axis_MR_BRR_中文稿_v17.docx']:
    d=Document(p)
    for para in d.paragraphs:
        if '0.016–0.088' in para.text:
            for r in para.runs:
                r.text=r.text.replace('0.016–0.088','0.016–0.087')
    d.save(p)
print('ok')
