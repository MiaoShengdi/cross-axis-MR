import pandas as pd, requests, json, time, os
from concurrent.futures import ThreadPoolExecutor, as_completed
root=r'E:\学弟的专刊投稿\cross_axis_MR\v36_第六轮修订版\_work36\R13'
q=pd.read_csv(os.path.join(root,'r13_forward_pc_querylist.csv'),dtype={'chr':str})
rs=sorted(q[q.source!='positive_BMI'].SNP.dropna().unique())
done=set(x.strip() for x in open(os.path.join(root,'r13_done_rs.txt')).read().split()) if os.path.exists(os.path.join(root,'r13_done_rs.txt')) else set()
todo=[r for r in rs if r not in done]; print('target',len(rs),'todo',len(todo),flush=True)
phs=['K11_IBS','K11_IBD_STRICT','K11_UC_STRICT2','K11_CD_STRICT2','K11_COELIAC','L12_ATOPIC','L12_PSORIASIS','L12_PSORI_VULG','L12_URTICARIA','L12_ACNE','L12_ROSACEANAS','F5_DEPRESSIO','KRA_PSY_ANXIETY_EXMORE','G6_MIGRAINE','NAFLD','CIRRHOSIS_BROAD','T2D','E4_OBESITY']
out=os.path.join(root,'r13_variant_long_t1.csv')
s=requests.Session(); s.headers.update({'User-Agent':'Mozilla/5.0'})
def one(r):
 for attempt in range(4):
  try:
   a=s.get('https://r13.finngen.fi/api/autocomplete',params={'query':r},timeout=20).json(); v=None
   for it in a:
    if it.get('display','').split()[0]==r: v=it['variant']; break
   if not v: return r,[]
   j=s.get('https://r13.finngen.fi/api/variant/'+v,timeout=45).json(); rows=[]
   for x in j.get('results',[]):
    if x.get('phenocode') in phs: rows.append({'rsid':r,'variant':v,'phenocode':x['phenocode'],'beta':x.get('beta'),'se':x.get('sebeta'),'pval':x.get('pval'),'mlogp':x.get('mlogp'),'maf':x.get('maf'),'n_case':x.get('n_case'),'n_control':x.get('n_control')})
   return r,rows
  except Exception as e: time.sleep(1+attempt*2)
 return r,[]
fo=open(out,'w',newline='',encoding='utf-8'); first=True; ok=open(os.path.join(root,'r13_done_t1.txt'),'w')
with ThreadPoolExecutor(max_workers=24) as ex:
 futs={ex.submit(one,r):r for r in todo}; n=0
 for f in as_completed(futs):
  r,rows=f.result(); n+=1
  if rows:
   pd.DataFrame(rows).to_csv(fo,header=first,index=False); first=False
  fo.flush(); ok.write(r+'\n'); ok.flush()
  if n%25==0: print('done',n,'/',len(todo),flush=True)
print('ALLDONE',flush=True)
