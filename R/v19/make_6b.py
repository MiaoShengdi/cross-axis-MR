import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
plt.rcParams.update({'font.family':'Arial','font.size':6.4,'axes.linewidth':0.7,'xtick.major.width':0.7,
                     'ytick.major.width':0.7,'pdf.fonttype':42,'ps.fonttype':42,'hatch.linewidth':1.1})
W,H=2.35,1.52
fig=plt.figure(figsize=(W,H),dpi=300)
ax=fig.add_axes([0.40,0.20,0.56,0.68])
vals=[206,172]
ax.barh([1,0],vals,height=0.52,color=['#c9dfee','#f7e3d8'],edgecolor=['#2f6f9f','#d9551b'],linewidth=1.0,zorder=3)
ax.barh([0],[172],height=0.52,color='none',edgecolor='#d9551b',linewidth=0.9,hatch='///',zorder=4)
for y,v in zip([1,0],vals):
    ax.text(v+8,y,f'{v}',va='center',ha='left',fontsize=6.6,fontweight='bold',color='#222222')
ax.set_yticks([1,0]); ax.set_yticklabels(['Fixed effect','Q-inflated\nfixed effect'],fontsize=6.2)
ax.set_ylim(-0.55,1.62); ax.set_xlim(0,300)
ax.set_xlabel('Pairs, nominal $P$ < 0.05',fontsize=6.2,labelpad=2)
ax.tick_params(axis='x',labelsize=6.0,pad=1.5); ax.tick_params(axis='y',length=0,pad=2)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.xaxis.grid(True,ls=':',lw=0.5,color='#d5d5d5',zorder=0); ax.set_axisbelow(True)
ax.text(300,1.52,'FDR < 0.05 in both: 0',ha='right',va='bottom',fontsize=6.2,color='#7a1fa2')
fig.savefig(r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\panels\F6B_new.png',dpi=300,facecolor='white')
print('ok')
