import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
from matplotlib.patches import Rectangle
plt.rcParams['font.family']='Arial'
plt.rcParams['font.size']=7.2
plt.rcParams['axes.linewidth']=0.7
plt.rcParams['xtick.major.width']=0.7
plt.rcParams['ytick.major.width']=0.7
plt.rcParams['pdf.fonttype']=42
p=r'E:\学弟的专刊投稿\cross_axis_MR\02_results\matrix_Z.csv'
df=pd.read_csv(p).set_index('id.exposure')
axis={'K11_IBS':'Gut','K11_IBD_STRICT':'Gut','K11_UC_STRICT2':'Gut','K11_CD_STRICT2':'Gut','K11_COELIAC':'Gut','L12_ATOPIC':'Skin','L12_PSORIASIS':'Skin','L12_PSORI_VULG':'Skin','L12_URTICARIA':'Skin','L12_ACNE':'Skin','L12_ROSACEANAS':'Skin','F5_DEPRESSIO':'Brain','KRA_PSY_ANXIETY_EXMORE':'Brain','G6_MIGRAINE':'Brain','NAFLD':'Metab','CIRRHOSIS_BROAD':'Metab','T2D':'Metab','E4_OBESITY':'Metab'}
spec={'K11_IBD_STRICT':'IBD','K11_UC_STRICT2':'IBD','K11_CD_STRICT2':'IBD','K11_COELIAC':'Coeliac','K11_IBS':'IBS','L12_PSORIASIS':'Psoriasis','L12_PSORI_VULG':'Psoriasis','L12_ATOPIC':'Atopic','L12_URTICARIA':'Urticaria','L12_ACNE':'Acne','L12_ROSACEANAS':'Rosacea','F5_DEPRESSIO':'Mood','KRA_PSY_ANXIETY_EXMORE':'Mood','G6_MIGRAINE':'Migraine','NAFLD':'Liver','CIRRHOSIS_BROAD':'Liver','T2D':'Metabolic','E4_OBESITY':'Metabolic'}
cols=list(df.columns); R=df.corr(method='spearman')
axes=['Gut','Skin','Brain','Metab']; colors={'Gut':'#1b7f79','Skin':'#3b6fb6','Brain':'#7d3cbf','Metab':'#c46a1a'}
fig=plt.figure(figsize=(7.2,9.3),dpi=300)
gs=fig.add_gridspec(3,2,left=0.095,right=0.955,top=0.955,bottom=0.055,wspace=0.60,hspace=0.38,width_ratios=[1.02,1.0],height_ratios=[1,1,1.03])
# A
axA=fig.add_subplot(gs[0,0])
M=np.zeros((4,4))
for i,a in enumerate(axes):
    for j,b in enumerate(axes):
        vals=[R.loc[x,y] for x in cols if axis[x]==a for y in cols if axis[y]==b and x!=y]
        M[i,j]=np.mean(vals) if vals else np.nan
np.fill_diagonal(M,[0.1842,0.0558,0.3523,0.1500])
im=axA.imshow(M,cmap='Blues',vmin=0,vmax=0.36,aspect='equal')
for i in range(4):
    for j in range(4):
        axA.text(j,i,f'{M[i,j]:.2f}',ha='center',va='center',fontsize=7.8,color='white' if M[i,j]>0.22 else '#2c3e50')
axA.set_xticks(range(4)); axA.set_yticks(range(4)); axA.set_xticklabels(axes,fontsize=7.2); axA.set_yticklabels(axes,fontsize=7.2)
axA.tick_params(length=0)
for s in axA.spines.values(): s.set_visible(False)
for i,a in enumerate(axes):
    axA.plot([-0.60,-0.60],[i-0.42,i+0.42],color=colors[a],lw=4,clip_on=False)
    axA.plot([i-0.42,i+0.42],[3.60,3.60],color=colors[a],lw=4,clip_on=False)
cb=fig.colorbar(im,ax=axA,fraction=0.046,pad=0.04); cb.ax.tick_params(labelsize=6.3); cb.outline.set_visible(False)
axA.text(-0.20,1.04,'A',transform=axA.transAxes,fontsize=13,fontweight='bold',ha='left',va='bottom')
# B
obs=0.09349421108006369
labels_axis=np.array([axis[c] for c in cols])
def D_from_labels(lab):
    same=[]; diff=[]
    for i in range(len(cols)):
        for j in range(i+1,len(cols)):
            r=R.iloc[i,j]
            if lab[i]==lab[j]: same.append(r)
            else: diff.append(r)
    return np.mean(same)-np.mean(diff)
null = pd.read_csv(r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\axis_null_seed20261209.csv')['D_null'].to_numpy()
perm_p = (1 + np.sum(null >= obs)) / (len(null) + 1)
assert len(null) == 10000 and abs(perm_p - 0.00119988) < 1e-8
axB=fig.add_subplot(gs[0,1])
axB.hist(null,bins=55,color='#b9a0e6',edgecolor='white',linewidth=0.2)
axB.axvline(obs,color='#2c3e50',ls=(0,(4,3)),lw=1.0)
axB.set_xlabel('D under permuted axis labels',fontsize=7.2,labelpad=2)
axB.set_ylabel('Count',fontsize=7.2,labelpad=2)
axB.text(0.04,0.93,'$D$ = 0.0935\n$P_{perm}$ = 0.0012',transform=axB.transAxes,fontsize=7.0,va='top')
axB.annotate('observed $D$',xy=(obs,axB.get_ylim()[1]*0.15),xytext=(obs+0.012,axB.get_ylim()[1]*0.38),fontsize=6.4,arrowprops=dict(arrowstyle='-',lw=0.7,color='#2c3e50'))
for s in ['top','right']: axB.spines[s].set_visible(False)
axB.tick_params(labelsize=6.8,length=2)
axB.text(-0.18,1.04,'B',transform=axB.transAxes,fontsize=13,fontweight='bold',ha='left',va='bottom')
# C
axC=fig.add_subplot(gs[1,0])
groups={'ss':[], 'sd':[], 'dd':[]}
for i,a in enumerate(cols):
    for b in cols[i+1:]:
        r=R.loc[a,b]
        if axis[a]==axis[b] and spec[a]==spec[b]: groups['ss'].append(r)
        elif axis[a]==axis[b]: groups['sd'].append(r)
        else: groups['dd'].append(r)
gdata=[groups['ss'],groups['sd'],groups['dd']]; gcolors=['#8fb3e8','#e8a06a','#9aa7b4']
rng2=np.random.default_rng(1)
for k,(vals,col) in enumerate(zip(gdata,gcolors)):
    x=np.full(len(vals),k)+rng2.uniform(-0.15,0.15,len(vals))
    axC.scatter(x,vals,s=10,color=col,edgecolor='white',linewidth=0.3,zorder=3)
    axC.plot([k-0.26,k+0.26],[np.median(vals)]*2,color='#111111',lw=2.2,zorder=4)
axC.axhline(np.mean(groups['dd']),color='#555555',ls=(0,(2,2)),lw=0.8)
axC.set_xticks([0,1,2]); axC.set_xticklabels(['Same axis,\nsame spectrum','Same axis,\ndiff. spectrum','Different\naxes'],fontsize=7.0)
axC.set_ylabel('Correlation of MR Z scores',fontsize=7.2,labelpad=2)
axC.set_ylim(-0.13,0.86); axC.set_xlim(-0.45,2.45)
axC.text(0.03,0.95,'n = 7',transform=axC.transAxes,fontsize=6.5)
axC.text(0.35,0.95,'n = 27',transform=axC.transAxes,fontsize=6.5)
axC.text(0.72,0.95,'n = 119',transform=axC.transAxes,fontsize=6.5)
for s in ['top','right']: axC.spines[s].set_visible(False)
axC.tick_params(labelsize=6.8,length=2)
axC.text(-0.18,1.04,'C',transform=axC.transAxes,fontsize=13,fontweight='bold',ha='left',va='bottom')
# D
axD=fig.add_subplot(gs[1,1])
pos=axD.get_position(); axD.set_position([pos.x0-0.018,pos.y0,pos.width-0.008,pos.height])
labelsD=['All 18 endpoints','Remove 4 nested pairs','16-endpoint set','− mood (16)','− liver (16)','− mood, liver (14)','− brain (15)','− gut (13)','− skin (12)','− metabolic (14)','One per spectrum (12)']
valsD=[0.0935,0.0415,0.0509,0.0883,0.0951,0.0906,0.0953,0.0674,0.1256,0.0927,-0.0148]
loD=[0.0577,0.0054,0.0163,0.0493,0.0556,0.0457,0.0550,0.0284,0.0784,0.0488,-0.0556]
hiD=[0.1307,0.0798,0.0880,0.1292,0.1366,0.1384,0.1368,0.1089,0.1740,0.1382,0.0276]
pD=['0.0012','0.023','0.017','0.0016','0.0037','0.0086','0.0019','0.0341','0.0027','0.0107','0.708']
y=np.arange(len(labelsD))[::-1]
axD.add_patch(Rectangle((0.090,-0.6),0.025,len(labelsD)+0.2,facecolor='#dfe9f3',edgecolor='none',zorder=0))
axD.axvline(0.103,color='#2f3e4e',ls=(0,(4,3)),lw=0.9,zorder=1)
axD.axvline(0,color='#7f8c8d',ls=(0,(3,3)),lw=0.7,zorder=1)
for yi,v,l,h in zip(y,valsD,loD,hiD):
    if abs(v+0.0148)<1e-6:
        axD.plot([l,h],[yi,yi],color='#c9a0dc',lw=2.0,solid_capstyle='round',zorder=2)
        axD.plot(v,yi,marker='D',ms=5.4,mfc='white',mec='#8e44ad',mew=1.3,zorder=3)
        axD.plot(0.0113,yi,marker='|',ms=4.3,color='#8e44ad',mew=1.0,zorder=3)
    else:
        axD.plot([l,h],[yi,yi],color='#8fa9bd',lw=2.0,solid_capstyle='round',zorder=2)
        axD.plot(v,yi,'o',ms=5.0,mfc='#2f5d7c',mec='#2f5d7c',zorder=3)
axD.set_yticks(y); axD.set_yticklabels(labelsD,fontsize=6.3)
axD.set_xlim(-0.06,0.18); axD.set_ylim(-0.7,len(labelsD)-0.3)
axD.set_xticks([0,0.05,0.10,0.15]); axD.set_xticklabels(['0.00','0.05','0.10','0.15'],fontsize=6.3)
axD.set_xlabel('D (95% bootstrap CI)',fontsize=7.0,labelpad=2)
for s in ['top','right']: axD.spines[s].set_visible(False)
axD.tick_params(axis='y',length=0,pad=2); axD.tick_params(axis='x',length=2,pad=1)
for yi,pv in zip(y,pD):
    axD.text(1.03,yi,pv,transform=axD.get_yaxis_transform(),ha='left',va='center',fontsize=6.1,clip_on=False)
axD.text(1.03,len(labelsD)-0.55,'$P_{perm}$',transform=axD.get_yaxis_transform(),ha='left',va='bottom',fontsize=6.7,clip_on=False)
axD.text(0.085,len(labelsD)-0.55,'outcome-only\nbaseline 0.103',ha='right',va='bottom',fontsize=5.5)
axD.text(-0.47,1.04,'D',transform=axD.transAxes,fontsize=13,fontweight='bold',ha='left',va='bottom')
# E
axE=fig.add_subplot(gs[2,:])
valsE=[]; cE=[]
for c in cols:
    within=[R.loc[c,x] for x in cols if x!=c and axis[x]==axis[c]]
    between=[R.loc[c,x] for x in cols if axis[x]!=axis[c]]
    valsE.append(np.mean(within)-np.mean(between)); cE.append(colors[axis[c]])
ypos=np.arange(len(cols))[::-1]
for xi,yi,ci in zip(valsE,ypos,cE):
    axE.plot([0,xi],[yi,yi],color='#d5dde3',lw=1.9,solid_capstyle='round',zorder=1)
    axE.plot(xi,yi,'o',ms=4.4,color=ci,zorder=2)
axE.axvline(0,color='#2c3e50',ls=(0,(3,3)),lw=0.8)
axE.set_yticks([]); axE.set_xlabel('Within − between mean correlation',fontsize=7.2,labelpad=2)
axE.set_xlim(-0.13,0.42); axE.set_ylim(-0.7,len(cols)-0.3)
for s in ['top','right']: axE.spines[s].set_visible(False)
axE.tick_params(labelsize=6.4,length=2)
axE.text(-0.06,1.04,'E',transform=axE.transAxes,fontsize=13,fontweight='bold',ha='left',va='bottom')
for a in axes:
    idx=[i for i,c in enumerate(cols) if axis[c]==a]
    ymid=np.mean([ypos[i] for i in idx])
    axE.plot([-0.145,-0.135],[ymid,ymid],color=colors[a],lw=3.0,clip_on=False)
    axE.text(-0.155,ymid,a,transform=axE.get_yaxis_transform(),ha='right',va='center',fontsize=6.6)
    axE.text(0.405,ymid,f'{sum(1 for i in idx if valsE[i]>0)}/{len(idx)}',ha='right',va='center',fontsize=6.3)
axE.text(0.405,len(cols)-0.5,'15/18 > 0',ha='right',va='bottom',fontsize=6.3,fontweight='bold')
fig.savefig(r'E:\学弟的专刊投稿\cross_axis_MR\v22_OriginalResearch\Figure3_axis_source_v22.png',dpi=300,facecolor='white')
print('saved')
