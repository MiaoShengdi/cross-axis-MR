import pandas as pd, numpy as np, math
from scipy.stats import norm
b=r'E:\学弟的专刊投稿\cross_axis_MR\v36_第六轮修订版\_work36\R13'
pk=pd.read_csv(b+r'\r13_reverse_peak_candidates.csv')
sub=pd.read_csv(b+r'\r13_reverse_mibiogen_subset.csv')
nom=pd.read_csv(r'E:\学弟的专刊投稿\cross_axis_MR\gh_clone\02_results\nominal_pairs.csv')
gc=pd.read_csv(b+r'\nominal_taxon_gcst.csv')
n2g=gc.set_index('id.exposure')['GCST'].to_dict()
rows=[]; seen=set()
for _,p in nom.iterrows():
 key=(p['id.exposure'],p['pheno'])
 if key in seen: continue
 seen.add(key)
 g=n2g.get(p['id.exposure'])
 if not g: continue
 d=pk[pk.endpoint==p['pheno']].copy()
 s=sub[(sub.GCST==g)][['rsid','ea','oa','beta','se','p']].rename(columns={'beta':'bm','se':'sm','p':'pm','ea':'ea_m','oa':'oa_m'})
 m=d.merge(s,on='rsid')
 m['bd']=np.where((m.alt.str.upper()==m.ea_m.str.upper())&(m.ref.str.upper()==m.oa_m.str.upper()),m.beta,
          np.where((m.alt.str.upper()==m.oa_m.str.upper())&(m.ref.str.upper()==m.ea_m.str.upper()),-m.beta,np.nan))
 pal=(m.alt.str.upper()==m.oa_m.str.upper())&(m.ref.str.upper()==m.ea_m.str.upper())&(m.alt.str.upper()!=m.ref.str.upper())
 m=m[~pal].dropna(subset=['bd','bm','sm','se']); m=m[m.se>0]
 rec={'id.exposure':p['id.exposure'],'exposure':p['exposure'],'pheno':p['pheno'],'n':len(m),'beta':np.nan,'se':np.nan,'p':np.nan}
 if len(m)==1:
  bd=m.bd.iloc[0]; bm=m.bm.iloc[0]; sm=m.sm.iloc[0]; beta=bm/bd; se=abs(sm/bd); pv=2*(1-norm.cdf(abs(beta/se)))
  rec.update(n=1,beta=beta,se=se,p=pv)
 elif len(m)>1:
  w=m.bd**2/m.sm**2; beta=(w*(m.bm/m.bd)).sum()/w.sum(); se=math.sqrt(1/w.sum())
  Q=(w*(m.bm/m.bd-beta)**2).sum(); df=len(m)-1
  if df>0 and Q>df: se=se*math.sqrt(Q/df)
  pv=2*(1-norm.cdf(abs(beta/se))); rec.update(n=len(m),beta=beta,se=se,p=pv)
 rows.append(rec)
r=pd.DataFrame(rows).sort_values('p'); r.to_csv(b+r'\r13_reverse_MR_v36.csv',index=False)
print(r[['exposure','pheno','n','beta','se','p']].to_string(index=False)); print('min P',r.p.min(),'P<0.05',(r.p<0.05).sum(),'of',len(r))
