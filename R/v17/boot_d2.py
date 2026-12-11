import pandas as pd, numpy as np
p=r'E:\学弟的专刊投稿\cross_axis_MR\02_results\matrix_Z.csv'
df=pd.read_csv(p).set_index('id.exposure')
axis={'K11_IBS':'Gut','K11_IBD_STRICT':'Gut','K11_UC_STRICT2':'Gut','K11_CD_STRICT2':'Gut','K11_COELIAC':'Gut','L12_ATOPIC':'Skin','L12_PSORIASIS':'Skin','L12_PSORI_VULG':'Skin','L12_URTICARIA':'Skin','L12_ACNE':'Skin','L12_ROSACEANAS':'Skin','F5_DEPRESSIO':'Brain','KRA_PSY_ANXIETY_EXMORE':'Brain','G6_MIGRAINE':'Brain','NAFLD':'Metab','CIRRHOSIS_BROAD':'Metab','T2D':'Metab','E4_OBESITY':'Metab'}
cols=list(df.columns); lab=np.array([axis[c] for c in cols])
def D(mat):
    R=pd.DataFrame(mat).corr(method='spearman').values; same=[];diff=[]
    for i in range(len(cols)):
        for j in range(i+1,len(cols)):
            (same if lab[i]==lab[j] else diff).append(R[i,j])
    return np.mean(same)-np.mean(diff)
print('D',D(df.values))
rng=np.random.default_rng(42); bs=[]
for _ in range(5000):
    idx=rng.integers(0,len(df),len(df)); bs.append(D(df.values[idx,:]))
print('boot',np.percentile(bs,[2.5,97.5]))
