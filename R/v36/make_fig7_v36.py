# -*- coding: utf-8 -*-
import os, sys
sys.path.insert(0, r"E:\学弟的专刊投稿\cross_axis_MR\200_revision_round12")
import make_figs_v25 as m
import fig_style_v9 as fs
import numpy as np, pandas as pd, openpyxl
import matplotlib as mpl
from matplotlib.patches import Rectangle
BASE=m.BASE; RES=m.RES; plt=m.plt
OUT=r"E:\学弟的专刊投稿\cross_axis_MR\v36_第六轮修订版\_work36\figs36"
fs.OUT=OUT; m.OUT=OUT
xlsx=r"E:\学弟的专刊投稿\cross_axis_MR\v36_第六轮修订版\Supplementary_Tables_S1-S18_v36.xlsx"
wb=openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
ws=wb['S11b BF43 leading']; rows=list(ws.iter_rows(values_only=True)); hdr=list(rows[2]); ncol=len(rows[3])
d=pd.DataFrame([r[:ncol] for r in rows[3:] if r[0]], columns=hdr[:ncol])
d['p12']=d['p12'].astype(float); d['PP.H4']=d['PP.H4'].astype(float); d['BF43_corrected']=d['BF43_corrected'].astype(float)
d['key']=d['exposure'].astype(str)+'|'+d['pheno'].astype(str)+'|'+d['gene'].astype(str)
d['sfx']=d['pheno'].str.replace('K11_','',regex=False).str.replace('L12_','',regex=False).replace({'PSORI_VULG':'PV','PSORIASIS':'PSO'})
# ADD2 appears twice
gp=d[['gene_name','pheno']].drop_duplicates(); dup=set(gp.loc[gp.duplicated('gene_name',keep=False),'gene_name'])
d['lab']=[f"{g} ({s})" if g in dup else g for g,s in zip(d.gene_name,d.sfx)]
d['short']=d['lab']

d4=d[np.isclose(d.p12,1e-4)].copy()
d5=d[np.isclose(d.p12,1e-5)].set_index(['gene','pheno'])
c=d4.copy(); c['pp']=[float(d5.loc[(r.gene,r.pheno),'PP.H4']) for r in c.itertuples()]
c['bf']=c['BF43_corrected']
c=c.sort_values('pp').reset_index(drop=True)

fig=plt.figure(figsize=(180/25.4,120/25.4))
axA=fig.add_axes([0.105,0.130,0.360,0.750])
for i,r in c.iterrows():
    col="#1D4ED8" if r.pp>0.5 else "#64748B"
    axA.plot([0,r.pp],[i,i],color=m.lighten(col,0.55),lw=2.4,solid_capstyle="round",zorder=2)
    if r.pp>0.5: m.glow(axA,r.pp,i,col,s=55,n=2,alpha0=0.18,z=3)
    axA.scatter([r.pp],[i],s=36,facecolor=("#1D4ED8" if r.pp>0.5 else "white"),edgecolor=col,marker=("o" if r.pp>0.5 else "s"),linewidth=1.0,zorder=5)
    axA.text(r.pp+0.022,i,f"{r.pp:.2f}",va="center",ha="left",fontsize=6.0,color=m.INK)
    bcol="#1D4ED8" if r.bf>10 else (m.INK if r.bf>1 else m.SLATE)
    axA.text(1.43,i,f"{r.bf:.2f}",va="center",ha="right",fontsize=6.0,color=bcol,fontweight=("bold" if r.bf>3 else "normal"))
axA.axvline(0.5,color=m.MUTED,lw=0.9,ls=(0,(3,3)),zorder=1)
axA.set_yticks(range(len(c))); axA.set_yticklabels(c.short,fontsize=6.8)
axA.set_xlim(0,1.45); axA.set_xticks([0,0.25,0.5,0.75,1.0])
axA.set_xlabel("PP.H4 (p12 = 1e-5)")
axA.set_ylim(-0.7,len(c)-0.3)
m.style_axes(axA,grid="x"); axA.tick_params(axis="y",length=0)
axA.text(0.0,1.015,"12 selected at p12 = 1e-4; shown at 1e-5",transform=axA.transAxes,fontsize=5.5,color=m.SLATE,va="bottom",ha="left")
axA.text(1.43,1.015,"BF43",transform=axA.get_xaxis_transform(),fontsize=6.0,color=m.SLATE,va="bottom",ha="right",fontweight="bold")
m.panel(axA,"A",x=-0.26,y=1.04)

axB=fig.add_axes([0.555,0.130,0.360,0.750])
top5=c.sort_values('pp',ascending=False).key.head(5).tolist()
priors=[1e-6,1e-5,1e-4,1e-3]
t7d=pd.read_csv(os.path.join(RES,"Table7_coloc_sensitivity.csv"))
rows_lab,mat=[],np.full((len(top5),6),np.nan)
for i,k in enumerate(top5):
    sub=d[d.key==k]
    rows_lab.append(sub.short.iloc[0])
    for j,p in enumerate(priors):
        v=sub[np.isclose(sub.p12,p)].pp if False else sub[np.isclose(sub.p12,p)]['PP.H4']
        if len(v): mat[i,j]=float(v.iloc[0])
    ex,ph,ge=k.split('|')
    for j,sc in [(4,'drop_top_snp'),(5,'window_250kb')]:
        v=t7d[(t7d.pheno.astype(str)==ph)&(t7d.gene.astype(str)==ge)&(t7d.scenario==sc)]['PP.H4']
        if len(v): mat[i,j]=float(v.iloc[0])
cmap=mpl.colors.LinearSegmentedColormap.from_list("pp",["#EDF4FA","#C6DBEF","#6BAED6","#2171B5","#08306B"])
norm=mpl.colors.Normalize(0,1)
axB.imshow(np.ma.masked_invalid(mat),cmap=cmap,norm=norm,aspect="auto",zorder=1)
for j in range(1,6): axB.axvline(j-0.5,color="white",lw=0.9,zorder=2)
for i in range(1,len(rows_lab)): axB.axhline(i-0.5,color="white",lw=0.9,zorder=2)
axB.add_patch(Rectangle((-0.5,-0.5),6,len(rows_lab),fill=False,lw=0.6,edgecolor=m.MUTED,zorder=3))
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]):
        if np.isfinite(mat[i,j]):
            axB.text(j,i,f"{mat[i,j]:.2f}",ha="center",va="center",fontsize=6.0,color=m.text_on(cmap(norm(mat[i,j]))),zorder=3)
axB.set_xticks(range(6)); axB.set_xticklabels(["1e-6","1e-5","1e-4","1e-3","drop\nSNP","±250\nkb"],fontsize=6.4)
axB.set_yticks(range(len(rows_lab))); axB.set_yticklabels(rows_lab,fontsize=6.6)
axB.set_xlim(-0.5,5.5); axB.set_ylim(len(rows_lab)-0.5,-1.05); axB.tick_params(length=0)
for s in axB.spines.values(): s.set_visible(False)
axB.axvline(3.5,color=m.INK,lw=1.1,zorder=4)
axB.text(1.5,-0.78,"prior p12",ha="center",va="center",fontsize=6.3,color=m.SLATE)
axB.text(4.5,-0.78,"robustness\n(p12 = 1e-4)",ha="center",va="center",fontsize=6.0,color=m.SLATE,linespacing=1.25)
axB.set_xlabel("Prior p12 / sensitivity scenario",labelpad=6,fontsize=6.3)
m.panel(axB,"B",x=-0.28,y=1.05)
cax=fig.add_axes([0.930,0.300,0.011,0.400])
mpl.colorbar.ColorbarBase(cax,cmap=cmap,norm=norm,orientation="vertical",ticks=[0,0.5,1.0])
cax.tick_params(labelsize=5.4,length=1.6,pad=1.6)
fig.text(0.9355,0.273,"PP.H4",fontsize=5.8,ha="center",va="center")
for s in cax.spines.values(): s.set_linewidth(0.5); s.set_color(m.MUTED)
m.save(fig,"Figure7_v36",180,120)
print('fig7 done')
print(c[['short','pp','bf']].to_string())
print(np.round(mat,2))


