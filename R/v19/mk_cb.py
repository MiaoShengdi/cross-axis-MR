import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
plt.rcParams.update({'font.family':'Arial','font.size':6.0,'pdf.fonttype':42})
fig=plt.figure(figsize=(0.50,2.30),dpi=300)
ax=fig.add_axes([0.38,0.07,0.13,0.80])
ax.imshow(np.linspace(0,1,256).reshape(-1,1),aspect='auto',cmap='RdBu_r',extent=[0,1,0.65,-0.30])
ax.set_xticks([]); ax.set_yticks([-0.2,0.0,0.2,0.4,0.6])
ax.set_yticklabels(['−0.2','0.0','0.2','0.4','0.6'],fontsize=6.0)
ax.tick_params(axis='y',length=2,width=0.6,pad=1.2)
for s in ax.spines.values(): s.set_linewidth(0.6)
fig.text(0.02,0.955,'Spearman r',fontsize=6.0)
fig.savefig(r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\panels\cb_spearman.png',dpi=300,facecolor='white')
print('ok')
