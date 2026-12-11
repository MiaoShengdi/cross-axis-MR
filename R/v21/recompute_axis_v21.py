import pandas as pd, numpy as np, itertools, json
from scipy.stats import spearmanr
from scipy import stats
p=r'E:\学弟的专刊投稿\cross_axis_MR\02_results\matrix_Z.csv'
df=pd.read_csv(p)
print(df.shape, df.columns.tolist()[:5])
df=df.set_index('id.exposure')
print(df.shape)
# endpoint metadata
axis={
'K11_IBS':'Gut','K11_IBD_STRICT':'Gut','K11_UC_STRICT2':'Gut','K11_CD_STRICT2':'Gut','K11_COELIAC':'Gut',
'L12_ATOPIC':'Skin','L12_PSORIASIS':'Skin','L12_PSORI_VULG':'Skin','L12_URTICARIA':'Skin','L12_ACNE':'Skin','L12_ROSACEANAS':'Skin',
'F5_DEPRESSIO':'Brain','KRA_PSY_ANXIETY_EXMORE':'Brain','G6_MIGRAINE':'Brain',
'NAFLD':'Metab','CIRRHOSIS_BROAD':'Metab','T2D':'Metab','E4_OBESITY':'Metab'}
spectrum={
'K11_IBD_STRICT':'IBD','K11_UC_STRICT2':'IBD','K11_CD_STRICT2':'IBD','K11_COELIAC':'Coeliac','K11_IBS':'IBS',
'L12_PSORIASIS':'Psoriasis','L12_PSORI_VULG':'Psoriasis','L12_ATOPIC':'Atopic','L12_URTICARIA':'Urticaria','L12_ACNE':'Acne','L12_ROSACEANAS':'Rosacea',
'F5_DEPRESSIO':'Mood','KRA_PSY_ANXIETY_EXMORE':'Mood','G6_MIGRAINE':'Migraine',
'NAFLD':'Liver','CIRRHOSIS_BROAD':'Liver','T2D':'Metabolic','E4_OBESITY':'Metabolic'}
cols=[c for c in df.columns]
print('missing meta', set(cols)-set(axis))
R=df[cols].corr(method='spearman')
def D_for(cols_sub):
    Rsub=R.loc[cols_sub,cols_sub]
    same=[]; diff=[]
    for i,a in enumerate(cols_sub):
        for b in cols_sub[i+1:]:
            r=Rsub.loc[a,b]
            if axis[a]==axis[b]: same.append(r)
            else: diff.append(r)
    return np.mean(same)-np.mean(diff), np.mean(same), np.mean(diff), len(same), len(diff)
print('all18 D', D_for(cols))
# 16 phenotype remove IBD union and psoriasis vulgaris
c16=[c for c in cols if c not in ['K11_IBD_STRICT','L12_PSORI_VULG']]
print('16 D', D_for(c16))
# 12 spectrum representative combinations
spec_groups={}
for c in cols: spec_groups.setdefault(spectrum[c],[]).append(c)
print(spec_groups)
base=[]
for s,members in spec_groups.items():
    if len(members)==1: base.append(members[0])
combos=[]
for choices in itertools.product(*[members for s,members in spec_groups.items() if len(members)>1]):
    combos.append(base+list(choices))
print('n combos',len(combos))
Ds=[D_for(c)[0] for c in combos]
print('12 D range',min(Ds),max(Ds),'median',np.median(Ds),'n',len(Ds))
# regression all 18
pairs=[]; same_axis=[]; same_spec=[]
for i,a in enumerate(cols):
    for b in cols[i+1:]:
        pairs.append((a,b)); same_axis.append(1 if axis[a]==axis[b] else 0); same_spec.append(1 if spectrum[a]==spectrum[b] else 0)
y=np.array([R.loc[a,b] for a,b in pairs]); X=np.column_stack([np.ones(len(y)),same_axis,same_spec])
beta,res,rank,sv=np.linalg.lstsq(X,y,rcond=None)
resid=y-X@beta; n=len(y); k=X.shape[1]
s2=resid@resid/(n-k); cov=s2*np.linalg.inv(X.T@X); se=np.sqrt(np.diag(cov)); t=beta/se; pval=2*stats.t.sf(np.abs(t),n-k)
r2=1-(resid@resid)/((y-y.mean())@(y-y.mean()))
print('7-pair regression beta',beta,'se',se,'p',pval,'r2',r2)
# 6-pair scheme: split T2D and obesity into separate spectra
spectrum6=dict(spectrum); spectrum6['T2D']='T2D'; spectrum6['E4_OBESITY']='Obesity'
same_spec6=[1 if spectrum6[a]==spectrum6[b] else 0 for a,b in pairs]
X6=np.column_stack([np.ones(len(y)),same_axis,same_spec6])
beta6,_,_,_=np.linalg.lstsq(X6,y,rcond=None); resid6=y-X6@beta6; r26=1-(resid6@resid6)/((y-y.mean())@(y-y.mean()))
s26=resid6@resid6/(n-k); cov6=s26*np.linalg.inv(X6.T@X6); se6=np.sqrt(np.diag(cov6)); t6=beta6/se6; p6=2*stats.t.sf(np.abs(t6),n-k)
print('6-pair regression beta',beta6,'se',se6,'p',p6,'r2',r26)
# count duplicate pairs
dup=[(a,b) for a,b in pairs if (axis[a]==axis[b] and spectrum[a]==spectrum[b])]
print('dup7',len(dup),dup)
