import numpy as np, pandas as pd
z=pd.read_csv("02_results/matrix_Z.csv").set_index("id.exposure")
PH=["K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC","L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS","F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE","NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY"]
AX={p:("Gut" if i<5 else "Skin" if i<11 else "Brain" if i<14 else "Metabolic") for i,p in enumerate(PH)}
RANKS=z[PH].rank(axis=0).values
def dstat(vals,sm): return vals[sm].mean()-vals[~sm].mean()
def run(label,cols,drop=None,seed=20261210,P=10000):
    rng=np.random.default_rng(seed); idx=[PH.index(c) for c in cols]
    r=np.corrcoef(RANKS[:,idx].T); ax=np.array([AX[c] for c in cols]); iu=np.triu_indices(len(cols),1)
    vals=r[iu]; sm=(ax[:,None]==ax[None,:])[iu]
    if drop:
        keep=np.array([not ((cols[i],cols[j]) in drop or (cols[j],cols[i]) in drop) for i,j in zip(*iu)]); vals,sm=vals[keep],sm[keep]
    obs=dstat(vals,sm); cnt=0
    for _ in range(P):
        av=rng.permutation(ax); s=(av[:,None]==av[None,:])[iu]
        if drop: s=s[keep]
        if dstat(vals,s)>=obs: cnt+=1
    print(label,round(obs,4),(cnt+1)/(P+1))
run("remove4",PH,{("K11_IBD_STRICT","K11_UC_STRICT2"),("K11_IBD_STRICT","K11_CD_STRICT2"),("K11_UC_STRICT2","K11_CD_STRICT2"),("L12_PSORIASIS","L12_PSORI_VULG")})
run("16",[p for p in PH if p not in ("K11_IBD_STRICT","L12_PSORI_VULG")])
fixed=[p for p in PH if p not in ("K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","L12_PSORIASIS","L12_PSORI_VULG","F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY")]
run("12",fixed+["K11_IBD_STRICT","L12_PSORIASIS","F5_DEPRESSIO","CIRRHOSIS_BROAD","T2D"])
