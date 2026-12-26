from PIL import Image
import os, shutil
base=r'E:\学弟的专刊投稿\cross_axis_MR\v36_第六轮修订版'
src=os.path.join(base,'_work36','figs36')
dst=os.path.join(base,'Figures_TIF')
mapping=[('Figure1_v36.png','Figure1.tif'),('Figure6_v36.png','Figure6.tif'),('Figure7_v36.png','Figure7.tif')]
for s,t in mapping:
 im=Image.open(os.path.join(src,s)).convert('RGB')
 out=os.path.join(dst,t); im.save(out,format='TIFF',compression='tiff_lzw',dpi=(300.0,300.0))
 print(t, im.size, os.path.getsize(out))
for n in [2,3,4,5,8]:
 f=os.path.join(dst,f'Figure{n}.tif'); im=Image.open(f); print(n,im.size,im.info.get('dpi'),os.path.getsize(f))
