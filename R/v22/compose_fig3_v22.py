from PIL import Image, ImageDraw, ImageFont
import numpy as np, os
src=r'E:\学弟的专刊投稿\cross_axis_MR\v22_OriginalResearch\Figures'
dst=r'E:\学弟的专刊投稿\cross_axis_MR\v22_OriginalResearch\Figures6'
os.makedirs(dst,exist_ok=True)
DPI=300
cells={
 'F4A':('Figure4.png',(36,40,1098,873)),'F4B':('Figure4.png',(1210,40,2155,873)),
 'F4C':('Figure4.png',(60,962,940,1785)),'F4D':('Figure4.png',(968,962,2110,1785)),
 'F4E':('Figure4.png',(60,1877,2065,2716)),
}
white={'F4A':(24,2,88,62),'F4B':(18,5,58,52),'F4C':(14,0,55,45),
 'F4D':(0,0,72,58),'F4E':(34,0,71,43)}
extra_white={'F3C':[(862,20,912,76)],'F2D':[(310,5,710,70)],'F6D':[(0,772,140,804)],'F6B':[(40,180,220,218)]}
def trim(a,pad=5):
    m=(a.min(axis=2)<250)
    ys,xs=m.nonzero()
    return a[max(0,ys.min()-pad):ys.max()+1+pad, max(0,xs.min()-pad):xs.max()+1+pad]
def prep(k):
    fn,box=cells[k]
    im=Image.open(os.path.join(src,fn)).convert('RGB').crop(box)
    a=np.array(im)
    if k in white:
        x0,y0,x1,y1=white[k]
        if x1>x0: a[y0:y1,x0:x1]=255
    for (x0,y0,x1,y1) in extra_white.get(k,[]): a[y0:y1,x0:x1]=255
    return Image.fromarray(trim(a))
P={k:prep(k) for k in cells}
W=int(7.05*DPI)
HDR=42; GX=16; GY=24; M=8
LAY={'Figure3':[[('F4A',2.30),('F4B',2.30),('F4C',2.28)],[('F4D',3.50),('F4E',3.50)]]}
font=ImageFont.truetype('C:/Windows/Fonts/arialbd.ttf',40)
for fig,rows in LAY.items():
    items=[]
    for row in rows:
        placed=[]
        for k,w in row:
            im=P[k]; wpx=int(w*DPI); hpx=int(im.height*wpx/im.width)
            placed.append((k,Image.fromarray(np.array(im.resize((wpx,hpx),Image.LANCZOS))),wpx,hpx))
        items.append(placed)
    H=M; rh=[]
    for placed in items:
        h=max(p[3] for p in placed); hh=HDR+h; rh.append(hh); H+=hh+GY
    H+=M-GY
    cv=Image.new('RGB',(W,H),'white'); dr=ImageDraw.Draw(cv)
    y=M; letters='ABCDEFGH'; n=0
    for placed,hh in zip(items,rh):
        tw=sum(p[2] for p in placed)+GX*(len(placed)-1)
        x=(W-tw)//2
        for k,im,wpx,hpx in placed:
            dr.text((x+2,y+2),letters[n],font=font,fill=(0,0,0)); n+=1
            cv.paste(im,(x,y+HDR)); x+=wpx+GX
        y+=hh+GY
    cv.save(os.path.join(dst,fig+'.png'),dpi=(DPI,DPI))
    print(fig,cv.size,'in:',round(cv.width/DPI,2),'x',round(cv.height/DPI,2))
