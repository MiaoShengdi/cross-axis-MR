import pandas as pd, numpy as np, math
res=pd.read_csv("02_results/reverse_MR_results.csv")
snp=pd.read_csv("02_results/reverse_MR_snp_level.csv")
pairs=[("Slackia","L12_ROSACEANAS"),("Negativicutes","L12_ROSACEANAS"),("Selenomonadales","L12_ROSACEANAS"),("Actinomyces","L12_ROSACEANAS"),("Bacteroidaceae","L12_ACNE"),("Bacteroides","L12_ACNE")]
rows=[]
for tax,ph in pairs:
    d=snp[(snp.exposure==tax)&(snp.pheno==ph)]
    assert len(d)==1, (tax,ph,len(d))
    r=d.iloc[0]
    beta=r.by/r.bx
    se=abs(r.sy/r.bx)
    p=math.erfc(abs(beta/se)/math.sqrt(2))
    lci=beta-1.96*se; uci=beta+1.96*se
    base=res[(res.exposure==tax)&(res.pheno==ph)].iloc[0]
    rows.append(dict(exposure=tax,pheno=ph,n_instrument_raw=int(base.n_instrument_raw),n_after_prune=int(base.n_after_prune),n_harmonised=1,forward_OR=base.forward_OR,forward_p=base.forward_p,method="Wald ratio",beta=beta,se=se,p=p,Q=np.nan,Q_df=np.nan,Q_p=np.nan,egger_beta=np.nan,egger_se=np.nan,egger_int=np.nan,egger_int_p=np.nan,sign_consistent=1,F_median=(r.bx/r.sx)**2,F_min=(r.bx/r.sx)**2,lci=lci,uci=uci,rsid=r.rsid,bx=r.bx,sx=r.sx,by=r.by,sy=r.sy))
out=pd.DataFrame(rows)
print(out[["exposure","pheno","beta","se","p","lci","uci","F_median","rsid"]].to_string(index=False))
import os
os.makedirs(os.path.join("02_results", "v15"), exist_ok=True)
out.to_csv(os.path.join("02_results", "v15", "reverse_wald_single.csv"), index=False, encoding="utf-8-sig")
