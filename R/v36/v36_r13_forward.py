import pandas as pd, numpy as np, math
from scipy.stats import norm
b=r'E:\学弟的专刊投稿\cross_axis_MR\v36_第六轮修订版\_work36\R13'
v=pd.read_csv(b+r'\r13_variant_long_combined.csv')
q=pd.read_csv(b+r'\r13_forward_pc_querylist.csv',dtype={'chr':str})
e=pd.read_csv(r'E:\学弟的专刊投稿\cross_axis_MR\gh_clone\00_exposure\exposure_clean.csv')
e['exp2']=e.exposure.str.lstrip('.')
# build exposure lookup
el=e[['SNP','exp2','effect_allele.exposure','other_allele.exposure','beta.exposure','se.exposure','pval.exposure']].rename(columns={'SNP':'rsid','exp2':'label','effect_allele.exposure':'ea_x','other_allele.exposure':'oa_x','beta.exposure':'bx','se.exposure':'sx','pval.exposure':'px'})
q['label2']=q.label.str.lstrip('.')
tmp=v.variant.str.split(':',expand=True); v['chr']=tmp[0]; v[['pos','ref','alt']]=tmp[1].str.split('-',expand=True)
rows=[]
for (ep,lab),g in q.groupby(['endpoint','label2']):
 m=g.merge(v[v.phenocode==ep],left_on='SNP',right_on='rsid',how='inner').merge(el,left_on=['SNP','label2'],right_on=['rsid','label'],how='left')
 m['by']=np.where((m.alt.str.upper()==m.ea_x.str.upper())&(m.ref.str.upper()==m.oa_x.str.upper()),m.beta,
          np.where((m.alt.str.upper()==m.oa_x.str.upper())&(m.ref.str.upper()==m.ea_x.str.upper()),-m.beta,np.nan))
 m=m.dropna(subset=['by','bx','sx','se']); m=m[m.se>0]
 n=len(m)
 if n==0: rows.append({'exposure':lab,'pheno':ep,'n':0,'OR':np.nan,'lci':np.nan,'uci':np.nan,'p':np.nan}); continue
 if n==1:
  b1=m.bx.iloc[0]/m.by.iloc[0]; s1=abs(m.sx.iloc[0]/m.by.iloc[0]); pv=2*(1-norm.cdf(abs(b1/s1)))
 else:
  w=m.by**2/m.sx**2; b1=(w*(m.bx/m.by)).sum()/w.sum(); s1=math.sqrt(1/w.sum()); Q=(w*(m.bx/m.by-b1)**2).sum(); df=n-1
  if df>0 and Q>df: s1=s1*math.sqrt(Q/df)
  pv=2*(1-norm.cdf(abs(b1/s1)))
 rows.append({'exposure':lab,'pheno':ep,'n':n,'OR':math.exp(b1),'lci':math.exp(b1-1.96*s1),'uci':math.exp(b1+1.96*s1),'p':pv})
r=pd.DataFrame(rows)
# attach R12 primary OR/p for comparison
mp=pd.read_csv(r'E:\学弟的专刊投稿\cross_axis_MR\gh_clone\02_results\never_use.csv') if False else None
# match nominal pairs
nom=pd.read_csv(r'E:\学弟的专刊投稿\cross_axis_MR\gh_clone\02_results\nominal_pairs.csv'); nom['clean']=nom.exposure.str.lstrip('.')
nom=nom[['clean','pheno','nsnp','OR','pval']].rename(columns={'clean':'exposure','OR':'OR_R12','pval':'p_R12','nsnp':'n_R12'})
r=r.merge(nom,on=['exposure','pheno'],how='left').sort_values('p')
r.to_csv(b+r'\r13_forward_pairs_v36.csv',index=False)
print(r[['exposure','pheno','n','OR','lci','uci','p']].round(4).to_string(index=False)); print('P<0.05',(r.p<0.05).sum(),'min P',r.p.min())
# save all variant-level harmonised? no


