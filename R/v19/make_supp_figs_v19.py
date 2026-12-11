import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

plt.rcParams.update({'font.family':'Arial','font.size':7.0,'axes.linewidth':0.65,
                     'xtick.major.width':0.65,'ytick.major.width':0.65,
                     'pdf.fonttype':42,'ps.fonttype':42})
out=r'E:\学弟的专刊投稿\cross_axis_MR\v18_OriginalResearch\Figures'
colors={'Gut':'#1b7f79','Skin':'#3b6fb6','Metab':'#c46a1a'}

labels=['FAM163B/ABO – T2D','ADAMTS13 – T2D','PRPSAP1 – rosacea','ADD2 – psoriasis vulgaris','ADD2 – psoriasis','ENSG00000183733 – psoriasis vulgaris','CARD8-AS1 – Crohn disease','RASIP1 – Crohn disease','FUT2 – Crohn disease','LINC00094 – T2D','NTN5 – Crohn disease','SURF1 – T2D']
vals=[15.178857,4.885177,4.189114,3.708350,3.263223,3.150571,2.877882,2.186759,2.031231,1.474891,1.176045,0.777689]
axis=['Metab','Metab','Skin','Skin','Skin','Skin','Gut','Gut','Gut','Metab','Gut','Metab']
fig,ax=plt.subplots(figsize=(7.0,4.2),dpi=300)
fig.subplots_adjust(left=0.395,right=0.975,top=0.93,bottom=0.17)
y=np.arange(len(vals))[::-1]
ax.barh(y,vals,color=[colors[a] for a in axis],height=0.68,edgecolor='white',linewidth=0.5,zorder=2)
ax.set_xscale('log'); ax.set_xlim(0.6,22)
ax.axvline(1,color='#777777',ls=(0,(4,3)),lw=0.8,zorder=1)
ax.axvline(3,color='#777777',ls=(0,(1,2)),lw=0.9,zorder=1)
ax.set_yticks(y); ax.set_yticklabels(labels,fontsize=6.4)
for yy,v in zip(y,vals): ax.text(v*1.07,yy,f'{v:.2f}',va='center',fontsize=6.1,color='#333333')
ax.set_xlabel('Corrected BF43 (log scale)',fontsize=7.0)
ax.text(1.04,11.55,'BF43 = 1',fontsize=6.1,color='#555555',va='bottom')
ax.text(3.12,11.55,'BF43 = 3',fontsize=6.1,color='#555555',va='bottom')
ax.set_ylim(-0.6,11.9)
ax.spines[['top','right']].set_visible(False)
ax.tick_params(axis='both',length=2.2,width=0.6,labelsize=6.3,pad=1.5)
handles=[Patch(facecolor=colors[a],edgecolor='none',label=a) for a in ['Gut','Skin','Metab']]
ax.legend(handles=handles,frameon=False,fontsize=6.0,loc='lower right',handlelength=1.1,handletextpad=0.3,borderpad=0.2,labelspacing=0.25)
fig.savefig(out+r'\FigureS1_BF43.png',dpi=300,facecolor='white')
fig.savefig(out+r'\FigureS1_BF43.pdf',facecolor='white')
plt.close(fig)

df=pd.read_csv(r'E:\学弟的专刊投稿\cross_axis_MR\02_results\MR_primary.csv')
ns=df['nsnp'].astype(int)
fig,ax=plt.subplots(figsize=(7.0,3.8),dpi=300)
fig.subplots_adjust(left=0.115,right=0.975,top=0.93,bottom=0.18)
bins=np.arange(2.5,22.6,1)
ax.hist(ns,bins=bins,color='#cfe0df',edgecolor='white',linewidth=0.65,zorder=2)
ax.axvline(11,color='#1b7f79',ls=(0,(4,3)),lw=1.0,zorder=3)
ax.set_xlabel('Number of instruments per taxon–endpoint pair',fontsize=7.0)
ax.set_ylabel('Pairs',fontsize=7.0)
ax.set_xlim(2,22); ax.set_xticks(range(3,22,2))
ax.spines[['top','right']].set_visible(False)
ax.tick_params(axis='both',length=2.2,width=0.6,labelsize=6.3,pad=1.5)
ymax=ax.get_ylim()[1]
ax.text(11.25,ymax*0.96,'median = 11',fontsize=6.3,color='#1b7f79',va='top')
ax.text(3.0,ymax*0.82,'1,206 / 3,798 pairs (31.8%)\nused <10 instruments',fontsize=6.2,color='#444444',va='top')
fig.savefig(out+r'\FigureS2_instruments.png',dpi=300,facecolor='white')
fig.savefig(out+r'\FigureS2_instruments.pdf',facecolor='white')
plt.close(fig)
print('supp figs done',ns.median(),(ns<10).sum(),len(ns))
