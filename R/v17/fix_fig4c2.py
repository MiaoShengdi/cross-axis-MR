from PIL import Image, ImageDraw, ImageFont
import os
from docx import Document
base_dir=os.path.abspath(os.path.join(os.path.dirname(__file__),'..','..'))
base=Image.open(os.path.join(base_dir,'BRR_v15_投稿版','Figures','Figure4.png')).convert('RGB')
d=ImageDraw.Draw(base)
d.rectangle([195,1145,660,1195],fill='white')
font=ImageFont.truetype(r'C:\Windows\Fonts\arial.ttf',18)
d.text((210,1147),'PP.H4 at p12 = 1e-5',font=font,fill=(40,40,40))
d.text((210,1168),'BF43 in Table S11',font=font,fill=(40,40,40))
out=os.path.join(base_dir,'200_revision_round9','Figure4_revised.png')
base.save(out,dpi=(300,300))
# replace image 4 in docx
p=os.path.join(base_dir,'BRR_v17_第三轮修订版','cross_axis_MR_BRR_英文稿_v17.docx')
doc=Document(p)
shape=doc.inline_shapes[3]
rId=shape._inline.graphic.graphicData.pic.blipFill.blip.embed
part=doc.part.related_parts[rId]
with open(out,'rb') as f: part._blob=f.read()
doc.save(p)
print('done')
