from PIL import Image, ImageDraw, ImageFont
import numpy as np, os
src=r'E:\学弟的专刊投稿\cross_axis_MR\v18_OriginalResearch\Figures'
dst=r'E:\学弟的专刊投稿\cross_axis_MR\v18_OriginalResearch\Figures6'
os.makedirs(dst,exist_ok=True)
DPI=300
cells={
 'F1':('Figure1.png',(50,0,2125,1112)),
 'F2A':('Figure2.png',(0,0,1001,1000)),'F2B':('Figure2.png',(1090,0,2076,1000)),
 'F2C':('Figure2.png',(0,1000,1001,2432)),'F2D':('Figure2.png',(1090,990,2076,2432)),
 'F3A':('Figure3.png',(0,53,965,1631)),'F3B':('Figure3.png',(1090,53,2085,1631)),
 'F3C':('Figure3.png',(0,1690,1001,2645)),'F3D':('Figure3.png',(1000,1690,2075,2645)),
 'F4A':('Figure4.png',(36,40,1098,873)),'F4B':('Figure4.png',(1210,40,2155,873)),
 'F4C':('Figure4.png',(60,962,940,1785)),'F4D':('Figure4.png',(968,962,2110,1785)),
 'F4E':('Figure4.png',(60,1877,2065,2716)),
 'F5A':('Figure5.png',(0,57,1006,1049)),'F5B':('Figure5.png',(1083,0,1777,1049)),
 'F6A':('Figure6.png',(20,50,981,1039)),'F6B':('Figure6.png',(955,50,2055,1039)),
 'F6C':('Figure6.png',(20,1100,1019,2005)),'F6D':('Figure6.png',(960,1100,2010,2005)),
 'F6E':('Figure6.png',(60,2088,2005,2775)),
 'F8A':('Figure8.png',(60,67,1045,1046)),'F8B':('Figure8.png',(1045,67,2085,1046)),
 'F8C':('Figure8.png',(60,1229,1040,2331)),
 'F9A':('Figure9.png',(20,95,1000,1101)),'F9B':('Figure9.png',(1120,45,2032,1101)),
 'F9C':('Figure9.png',(60,1150,2054,2356)),
}
white={'F2A':(95,29,143,77),'F2B':(71,29,113,77),'F2C':(95,7,150,66),'F2D':(68,8,120,64),'F3A':(43,0,91,45),'F3B':(42,11,84,59),
 'F3C':(65,0,107,46),'F3D':(0,0,0,0),'F4A':(24,2,88,62),'F4B':(18,5,58,52),'F4C':(14,0,55,45),
 'F4D':(0,0,72,58),'F4E':(34,0,71,43),'F6A':(54,0,102,44),'F6B':(175,0,240,52),'F6C':(82,9,125,58),
 'F6D':(88,0,155,58),'F6E':(41,0,80,44),'F9A':(10,0,85,72),'F9B':(0,40,55,125),'F9C':(0,25,32,105),
 'F5B':(0,45,40,100),'F5A':(0,0,110,92)}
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
P['F7']=Image.fromarray(trim(np.array(Image.open(r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\Figure7_reverse_forest_compact.png').convert('RGB'))))
P['F6B']=Image.fromarray(trim(np.array(Image.open(r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\panels\F6B_new.png').convert('RGB'))))
P['CB']=Image.fromarray(np.array(Image.open(r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\panels\cb_spearman.png').convert('RGB')))
W=int(7.05*DPI)
HDR=42; GX=16; GY=24; M=8
LAY={
 'Figure1':[[('F1',7.05)],[('F2A',2.24),('F2B',2.20),('F2C',2.22)]],
 'Figure2':[[('F3A',2.15),('F3B',2.25),('F2D',2.20)],[('F3C',2.30),('F3D',2.90)]],
 'Figure3':[[('F4A',2.30),('F4B',2.30),('F4C',2.28)],[('F4D',3.50),('F4E',3.50)]],
 'Figure4':[[('F5A',2.25),('F5B',1.86),('CB',0.50),('F6C',2.25)],[('F6D',3.45),('F8C',3.35)]],
 'Figure5':[[('F6E',5.10),('F8B',1.90)],[('F6A',2.28),('F6B',2.35),('F8A',2.25)]],
 'Figure6':[[('F7',7.05)],[('F9A',1.85),('F9B',1.80),('F9C',2.95)]],
}
font=ImageFont.truetype('C:/Windows/Fonts/arialbd.ttf',40)
log={}
for fig,rows in LAY.items():
    items=[]
    for row in rows:
        placed=[]
        for k,w in row:
            im=P[k]; wpx=int(w*DPI); hpx=int(im.height*wpx/im.width)
            placed.append((k,Image.fromarray(np.array(im.resize((wpx,hpx),Image.LANCZOS))),wpx,hpx))
        items.append(placed)
    H=M
    rh=[]
    for placed in items:
        h=max(p[3] for p in placed); hh=HDR+h; rh.append(hh); H+=hh+GY
    H+=M-GY
    cv=Image.new('RGB',(W,H),'white'); dr=ImageDraw.Draw(cv)
    y=M; letters='ABCDEFGH'
    n=0
    for placed,hh in zip(items,rh):
        tw=sum(p[2] for p in placed)+GX*(len(placed)-1)
        x=(W-tw)//2
        for k,im,wpx,hpx in placed:
            if not k.startswith('CB'):
                dr.text((x+2,y+2),letters[n],font=font,fill=(0,0,0)); n+=1
            cv.paste(im,(x,y+HDR))
            x+=wpx+GX
        y+=hh+GY
    print(' rows:',fig,[ (p[0],p[3]) for row in items for p in row], rh)
    cv.save(os.path.join(dst,fig+'.png'),dpi=(DPI,DPI))
    log[fig]=(cv.width,cv.height,round(cv.height/DPI,2))
    print(fig,cv.size,'in:',round(cv.width/DPI,2),'x',round(cv.height/DPI,2))





















