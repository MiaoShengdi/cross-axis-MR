import pandas as pd, numpy as np, json, itertools, openpyxl
root=r"E:/学弟的专刊投稿/cross_axis_MR"
prim=pd.read_csv(root+"/02_results/v12/MR_primary.csv")
ph=["K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC",
    "L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS",
    "F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE","NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY"]
axis=dict(zip(ph,["Gut"]*5+["Skin"]*6+["Brain"]*3+["Metab"]*4))
sp=dict(zip(ph,["IBS","IBD","IBD","IBD","CEL","AD","PSO","PSO","URT","ACNE","ROS","MDD","ANX","MIG","NAFLD","NAFLD","T2D","T2D"]))
prim["Z"]=prim.b/prim.se
Z=prim.pivot(index="id.exposure",columns="pheno",values="Z")[ph]
R=Z.corr(method="spearman").values
iu=np.triu_indices(18,1); o1=np.array([ph[i] for i in iu[0]]); o2=np.array([ph[j] for j in iu[1]]); r=R[iu]
sa=np.array([axis[a]==axis[b] for a,b in zip(o1,o2)])
ss=np.array([sp[a]==sp[b] for a,b in zip(o1,o2)])
D=r[sa].mean()-r[~sa].mean()
out={}
out["D"]=round(D,4); out["within"]=round(r[sa].mean(),4); out["between"]=round(r[~sa].mean(),4)
out["A"]=[]
for a in ["Gut","Skin","Brain","Metab"]:
    m=np.array([axis[x]==a and axis[y]==a for x,y in zip(o1,o2)])
    m2=np.array([m[i] and sp[o1[i]]!=sp[o2[i]] for i in range(len(r))])
    out["A"].append([a,int(m.sum()),round(float(r[m].mean()),4),round(float(r[m2].mean()),4),round(float(r[m2].mean()-r[m].mean()),4)])
allm2=sa&~ss
out["A"].append(["All axes",int(sa.sum()),round(float(r[sa].mean()),4),round(float(r[allm2].mean()),4),round(float(r[allm2].mean()-r[sa].mean()),4)])
# B contributions
contrib=[]
for i in range(len(r)):
    rr=np.delete(r,i); ss2=np.delete(sa,i)
    d2=rr[ss2].mean()-rr[~ss2].mean()
    contrib.append((o1[i],o2[i],axis[o1[i]],r[i],bool(ss[i]),d2,D-d2,D-d2))
contrib.sort(key=lambda x:-abs(x[5]))
tot=sum(abs(c[5]) for c in contrib)
out["B"]=[[a,b,ax_,round(rr,4),sp_,round(d2,4),round(c,4),round(100*c/tot,1)] for a,b,ax_,rr,sp_,d2,c,_ in contrib[:20]]
# D per phenotype
out["Dp"]=[]
for p in ph:
    m=np.array([(x==p or y==p) and axis[x]==axis[y] for x,y in zip(o1,o2)])
    mb=np.array([(x==p or y==p) and axis[x]!=axis[y] for x,y in zip(o1,o2)])
    out["Dp"].append([p,p,axis[p],round(float(r[m].mean()),4),round(float(r[mb].mean()),4),round(float(r[m].max()),4),round(float(r[m].mean()-r[mb].mean()),4),bool(r[m].mean()>r[mb].mean())])
# E leave-one-out for 6 dup pairs
out["E"]=[]
for i in np.where(ss)[0]:
    keep=np.ones(len(r),bool); keep[i]=False
    rr=r[keep]; s2=sa[keep]; s3=ss[keep]
    # fit both model via lstsq
    X=np.c_[np.ones(len(rr)),s2.astype(float),s3.astype(float)]
    beta=np.linalg.lstsq(X,rr,rcond=None)[0]; resid=rr-X@beta
    r2=1-(resid@resid)/((rr-rr.mean())@(rr-rr.mean()))
    out["E"].append([f"{o1[i]} - {o2[i]}",round(float(r[i]),3),round(float(beta[1]),4),round(float(beta[2]),4),round(float(r2),4)])
keep=~ss; X=np.c_[np.ones(keep.sum()),sa[keep].astype(float),ss[keep].astype(float)]
rr=r[keep]; beta=np.linalg.lstsq(X,rr,rcond=None)[0]; resid=rr-X@beta
out["E"].append(["Drop all 6 duplicated pairs (n = 147)",None,round(float(beta[1]),4),0.0,round(float(1-(resid@resid)/((rr-rr.mean())@(rr-rr.mean()))),4)])
# K
def Dkeep(keep):
    idx=[i for i,(a,b) in enumerate(zip(o1,o2)) if a in keep and b in keep]
    rr=r[idx]; s=np.array([axis[o1[i]]==axis[o2[i]] for i in idx]); return float(rr[s].mean()-rr[~s].mean()),len(keep)
out["K"]={"obs":[0.0935,18],"Gut removed":[round(Dkeep([p for p in ph if axis[p]!="Gut"])[0],4),13],
 "Skin removed":[round(Dkeep([p for p in ph if axis[p]!="Skin"])[0],4),12],
 "Brain removed":[round(Dkeep([p for p in ph if axis[p]!="Brain"])[0],4),15],
 "Metab removed":[round(Dkeep([p for p in ph if axis[p]!="Metab"])[0],4),14],
 "Gut+skin vs systemic":[round(float(r[[ (axis[x] in ("Gut","Skin"))==(axis[y] in ("Gut","Skin")) for x,y in zip(o1,o2)]].mean()-r[[ (axis[x] in ("Gut","Skin"))!=(axis[y] in ("Gut","Skin")) for x,y in zip(o1,o2)]].mean()),4),11]}
drop_pairs={tuple(sorted(x)) for x in [("K11_IBD_STRICT","K11_UC_STRICT2"),("K11_IBD_STRICT","K11_CD_STRICT2"),("K11_UC_STRICT2","K11_CD_STRICT2"),("L12_PSORIASIS","L12_PSORI_VULG")]}
idx=[i for i,(a,b) in enumerate(zip(o1,o2)) if tuple(sorted((a,b))) not in drop_pairs]
out["K"]["4 pairs removed"]=[round(float(r[idx][sa[idx]].mean()-r[idx][~sa[idx]].mean()),4),18]
keep16=[p for p in ph if p not in ("K11_IBD_STRICT","L12_PSORI_VULG")]
out["K"]["16-set"]=[round(Dkeep(keep16)[0],4),16]
# 24 combos 13-set
sets={"IBD":["K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2"],"PSO":["L12_PSORIASIS","L12_PSORI_VULG"],
      "MOOD":["F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE"],"LIVER":["NAFLD","CIRRHOSIS_BROAD"]}
fixed=[p for p in ph if not any(p in v for v in sets.values())]
J=[]
for combo in itertools.product(*sets.values()):
    keep=fixed+list(combo)+["T2D","E4_OBESITY"]
    J.append([combo[0],combo[1],combo[2],combo[3],round(Dkeep(keep)[0],4)])
out["J"]=J
# 48 combos 12-set
sets2=dict(sets); sets2["METAB"]=["T2D","E4_OBESITY"]
fixed2=[p for p in ph if not any(p in v for v in sets2.values())]
J2=[]
for combo in itertools.product(*sets2.values()):
    keep=fixed2+list(combo)
    J2.append([*combo,round(Dkeep(keep)[0],4)])
out["J2"]=J2
# F cross-axis recurrence
Pm=prim.pivot(index="id.exposure",columns="pheno",values="pval")[ph]
axv=np.array([axis[p] for p in ph])
def recur(thr,B=2000):
    H=(Pm.values<thr)
    def count(M):
        c=w=0
        for i in range(M.shape[0]):
            a=set(axv[M[i]])
            if len(a)>=2: c+=1
            if any(M[i][axv==x].sum()>=2 for x in a): w+=1
        return c,w
    oc,ow=count(H); rng=np.random.default_rng(20261210); nc=[];nw=[]
    for _ in range(B):
        M=np.empty_like(H)
        for j in range(H.shape[1]): M[:,j]=H[rng.permutation(H.shape[0]),j]
        c,w=count(M); nc.append(c);nw.append(w)
    return [oc,round(float(np.mean(nc)),1),int(np.percentile(nc,2.5)),int(np.percentile(nc,97.5)),round(float(np.mean(np.array(nc)>=oc)),3),
            ow,round(float(np.mean(nw)),1),int(np.percentile(nw,2.5)),int(np.percentile(nw,97.5)),round(float(np.mean(np.array(nw)>=ow)),3)]
out["F"]={"p05":recur(0.05),"p01":recur(0.01)}
json.dump(out,open(root+"/02_results/v12/s5_values.json","w"),ensure_ascii=False,indent=1)
print(json.dumps({k:(v if k in ("D","within","between","K") else (len(v) if isinstance(v,list) else v)) for k,v in out.items()},ensure_ascii=False,indent=1))
print("J2 range",min(x[-1] for x in J2),max(x[-1] for x in J2),np.median([x[-1] for x in J2]))
print("J range",min(x[-1] for x in J),max(x[-1] for x in J))
