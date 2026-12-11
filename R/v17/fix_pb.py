from docx import Document
p=r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\cross_axis_MR_BRR_英文稿_v17.docx'
doc=Document(p)
for para in doc.paragraphs:
    para.paragraph_format.page_break_before=False
    para.paragraph_format.keep_with_next=False
    if para.text.strip().startswith('No variant fell below'):
        for r in list(para.runs): r._element.getparent().remove(r._element)
        new=para.text.replace('Three published associations were tested and none replicated; at a median power of 0.089 the likelihood ratio of observing zero of three is 0.76, so the exercise is uninformative and reported only for completeness.','Three published associations were tested and none replicated; because power for effects of the published magnitude was low, the replication exercise is uninformative and reported only for completeness.')
        run=para.add_run(new); run.font.name='Times New Roman'; run.font.size=__import__('docx').shared.Pt(11)
doc.save(p)
print('fixed')
