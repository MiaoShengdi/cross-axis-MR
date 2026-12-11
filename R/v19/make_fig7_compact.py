import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd, numpy as np
plt.rcParams.update({'font.family':'Arial','font.size':7.0,'axes.linewidth':0.7,'xtick.major.width':0.7,
                     'ytick.major.width':0.7,'pdf.fonttype':42,'ps.fonttype':42})
p=r'E:\学弟的专刊投稿\cross_axis_MR\BRR_v17_第三轮修订版\Supplementary_Tables_S1-S13_v17.xlsx'
df=pd.read_excel(p,sheet_name='S12 reverse MR',header=2).dropna(subset=['pheno']).copy()
df=df.rename(columns={'exposure':'taxon','pheno':'disease'})
GUT={'K11_IBS','K11_IBD_STRICT','K11_UC_STRICT2','K11_CD_STRICT2','K11_COELIAC'}
BRAIN={'F5_DEPRESSIO','KRA_PSY_ANXIETY_EXMORE','G6_MIGRAINE'}
METAB={'NAFLD','CIRRHOSIS_BROAD','T2D','E4_OBESITY'}
def axof(x):
    if x in GUT: return 'Gut'
    if x in BRAIN: return 'Brain'
    if x in METAB: return 'Metab'
    return 'Skin'
labels={'K11_IBS':'IBS','K11_IBD_STRICT':'IBD','K11_UC_STRICT2':'UC','K11_CD_STRICT2':'CD','K11_COELIAC':'Coeliac',
        'L12_ATOPIC':'Atopic','L12_PSORIASIS':'Psoriasis','L12_PSORI_VULG':'Psor. vulg.','L12_URTICARIA':'Urticaria','L12_ACNE':'Acne','L12_ROSACEANAS':'Rosacea',
        'F5_DEPRESSIO':'Depression','KRA_PSY_ANXIETY_EXMORE':'Anxiety','G6_MIGRAINE':'Migraine',
        'NAFLD':'NAFLD','CIRRHOSIS_BROAD':'Cirrhosis','T2D':'T2D','E4_OBESITY':'Obesity'}
colors={'Gut':'#1b7f79','Skin':'#3b6fb6','Brain':'#7d3cbf','Metab':'#c46a1a'}
short={'RuminococcaceaeUCG010':'Ruminococc. UCG010','Eubacterium fissicatena group':'Eubact. fissicatena','RuminococcaceaeUCG011':'Ruminococc. UCG011','Veillonellaceae':'Veillonellaceae','CandidatusSoleaferrea':'Cand. Soleaferrea','FamilyXIII':'Family XIII','Actinomyces':'Actinomyces','RuminococcaceaeUCG013':'Ruminococc. UCG013','Butyricimonas':'Butyricimonas','Ruminococcus torques group':'Ruminococcus torques','LachnospiraceaeNC2004group':'Lachnospir. NC2004','MollicutesRF9':'Mollicutes RF9','unknowngenus':'Unknown genus','Ruminococcus gauvreauii group':'R. gauvreauii','Enterobacteriaceae':'Enterobacteriaceae','Enterobacteriales':'Enterobacteriales','Negativicutes':'Negativicutes','Selenomonadales':'Selenomonadales','Bacteroidaceae':'Bacteroidaceae','Bacteroides':'Bacteroides','Slackia':'Slackia','unknownfamily':'Unknown family'}
df['axis']=df.disease.map(axof); df['dl']=df.disease.map(labels).fillna(df.disease)
df['tl']=df.taxon.map(short).fillna(df.taxon)
col1=df[df.axis.isin(['Gut','Brain'])].sort_values('p').reset_index(drop=True)
col2=df[df.axis.isin(['Skin','Metab'])].sort_values('p').reset_index(drop=True)
W,H=7.05,1.92; pitch=0.088; bottom=0.42
np_=len(col2)-len(col1)
col1=pd.concat([col1,pd.DataFrame({'taxon':['']*np_,'disease':['']*np_,'beta':[np.nan]*np_,'lci':[np.nan]*np_,
    'uci':[np.nan]*np_,'p':[np.nan]*np_,'axis':['']*np_,'dl':['']*np_,'tl':['']*np_})],ignore_index=True)
fig=plt.figure(figsize=(W,H),dpi=300)
ax1=fig.add_axes([1.45/W,bottom/H,1.90/W,len(col2)*pitch/H])
ax2=fig.add_axes([4.65/W,bottom/H,1.90/W,len(col2)*pitch/H])
for ax,d in [(ax1,col1),(ax2,col2)]:
    y=np.arange(len(d))
    for yi,r in d.iterrows():
        if pd.isna(r.beta): continue
        c=colors[r.axis]
        ax.plot([r.lci,r.uci],[yi,yi],color=c,lw=0.95,alpha=0.85,zorder=2)
        ax.scatter(r.beta,yi,s=20,color=c,edgecolor='white',linewidth=0.4,zorder=3)
        ax.text(0.322,yi,f'{r.p:.3f}',va='center',ha='right',fontsize=5.2,color='#333333')
    ax.axvline(0,color='#666666',lw=0.8,ls='--',zorder=1)
    ax.set_yticks(y); ax.set_yticklabels([(f'{r.tl} → {r.dl}' if r.tl else '') for _,r in d.iterrows()],fontsize=5.2)
    for tick,r in zip(ax.get_yticklabels(),d.itertuples()):
        tick.set_color(colors[r.axis] if r.axis else '#ffffff')
    ax.set_xlim(-0.35,0.32); ax.set_ylim(len(d)-0.4,-0.55)
    ax.tick_params(axis='x',labelsize=5.4,pad=1.5); ax.tick_params(axis='y',length=0,pad=2)
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.set_xlabel('Reverse-direction β (log-OR of disease on taxon)',fontsize=5.8,labelpad=1.5)
out=r'E:\学弟的专刊投稿\cross_axis_MR\200_revision_round9\Figure7_reverse_forest_compact.png'
fig.savefig(out,dpi=300,facecolor='white')
print('ok',len(col1),len(col2))

