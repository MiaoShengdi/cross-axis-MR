from docx import Document
img=r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\Figure3_rebuilt.png'
blob=open(img,'rb').read()
for p in [r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\cross_axis_MR_BRR_英文稿_v17.docx',r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\cross_axis_MR_BRR_中文稿_v17.docx']:
    d=Document(p)
    part=d.part.related_parts['rId10']
    part._blob=blob
    d.save(p)
print(len(blob))
