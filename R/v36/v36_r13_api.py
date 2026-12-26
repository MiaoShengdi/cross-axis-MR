import pandas as pd, requests, json, time, os, sys
from concurrent.futures import ThreadPoolExecutor, as_completed
root=r'E:\学弟的专刊投稿\cross_axis_MR\v36_第六轮修订版\_work36\R13'
q=pd.read_csv(os.path.join(root,'r13_forward_pc_querylist.csv'),dtype={'chr':str})
rs=sorted(q.SNP.dropna().unique())
phs=['K11_IBS','K11_IBD_STRICT','K11_UC_STRICT2','K11_CD_STRICT2','K11_COELIAC','L12_ATOPIC','L12_PSORIASIS','L12_PSORI_VULG','L12_URTICARIA','L12_ACNE','L12_ROSACEANAS','F5_DEPRESSIO','KRA_PSY_ANXIETY_EXMORE','G6_MIGRAINE','NAFLD','CIRRHOSIS_BROAD','T2D','E4_OBESITY']
out=os.path.join(root,'r13_variant_long.csv'); cache=os.path.join(root,'r13_done_rs.txt')
done=set(open(cache).read().split()) if os.path.exists(cache) else set()
todo=[r for r in rs if r not in done]
print('total',len(rs),'todo',len(todo),flush=True)
s=requests.Session(); s.headers.update({'User-Agent':'Mozilla/5.0'})
def one(r):
    for attempt in range(3):
        try:
            a=s.get('https://r13.finngen.fi/api/autocomplete',params={'query':r},timeout=30).json()
            v=None
            for it in a:
                if it.get('display','').split()[0]==r: v=it['variant']; break
            if not v: return r,None,[]
            j=s.get('https://r13.finngen.fi/api/variant/'+v,timeout=60).json()
            rows=[]
            for x in j.get('results',[]):
                if x.get('phenocode') in phs:
                    rows.append({'rsid':r,'variant':v,'phenocode':x['phenocode'],'beta':x.get('beta'),'se':x.get('sebeta'),'pval':x.get('pval'),'mlogp':x.get('mlogp'),'maf':x.get('maf'),'n_case':x.get('n_case'),'n_control':x.get('n_control')})
            return r,j.get('variant',{}).get('rsids'),rows
        except Exception as e:
            time.sleep(2+attempt*3)
    return r,'ERROR',[]
fo=open(out,'a',newline='',encoding='utf-8')
first=not os.path.exists(out)
with ThreadPoolExecutor(max_workers=16) as ex:
    futs={ex.submit(one,r):r for r in todo}
    n=0
    for f in as_completed(futs):
        r,rsids,rows=f.result(); n+=1
        if rows:
            df=pd.DataFrame(rows)
            df.to_csv(fo,header=first,index=False); first=False
        with open(cache,'a') as cf: cf.write(r+'\n')
        fo.flush()
        if n%25==0: print('done',n,'/',len(todo),flush=True)
print('ALLDONE',flush=True)
