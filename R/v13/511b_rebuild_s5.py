import json, openpyxl, pandas as pd
from openpyxl.styles import Font, Alignment, PatternFill, Border, Side

root=r"E:/学弟的专刊投稿/cross_axis_MR"
src=root+"/BRR_v12_投稿版/Supplementary_Tables_S1-S13_v12.xlsx"
wb=openpyxl.load_workbook(src)
old=wb["S5 axis structure"]
ctrl={}
for row in old.iter_rows(min_row=120,max_row=old.max_row,values_only=True):
    if row[0] and row[1] and isinstance(row[2],(int,float)) and isinstance(row[3],(int,float)):
        ctrl[(str(row[0]),str(row[1]))]=(row[2],row[3],row[4])
V=json.load(open(root+"/02_results/v12/s5_values.json"))
pos=wb.sheetnames.index("S5 axis structure")
del wb["S5 axis structure"]
ws=wb.create_sheet("S5 axis structure",pos)
ws.sheet_view.showGridLines=False
bold=Font(bold=True,size=10); hdr=Font(bold=True,size=9); body=Font(size=9); titlef=Font(bold=True,size=11)
fill=PatternFill("solid",fgColor="EAF1F5"); thin=Side(style="thin",color="BFBFBF")
r=1
def put(vals,font=body,fillc=None,wrap=False):
    global r
    for j,v in enumerate(vals,1):
        c=ws.cell(row=r,column=j,value=v); c.font=font
        c.alignment=Alignment(vertical="top",wrap_text=wrap)
        if fillc: c.fill=fillc
    r+=1
put(["Table S5. Axis structure, permutation tests and spectrum regression"],titlef)
put(["All correlations are Spearman coefficients among the 18 outcome-specific MR Z values (211 taxa); D = mean within-axis r minus mean between-axis r. Permutation P values use 10,000 axis-label permutations preserving the 5/6/3/4 axis sizes unless stated otherwise."],body,wrap=True)
r+=1
put(["(A) Mean within-axis correlation before and after spectrum deduplication"],bold)
put(["Axis","Pairs within axis","Mean within-axis r","Mean within-axis r after spectrum deduplication","Change"],hdr,fill)
for a in V["A"]: put(a)
put([f"Between-axis mean correlation = {V['between']:.4f}; observed D = {V['D']:.4f}, P = 0.0007 (10,000 permutations)."],body)
r+=1
put(["(B) Decomposition of D into pairwise contributions (20 largest)"],bold)
put(["Outcome 1","Outcome 2","Axis","r","Duplicate spectrum","D after removal","Contribution","Contribution (%)"],hdr,fill)
for x in V["B"]: put(x)
r+=1
put(["(C) Regression of pairwise correlation on axis and spectrum membership"],bold)
put(["Model","Term","Estimate","SE","P","R squared (model)"],hdr,fill)
C=[["r ~ axis","(Intercept)",0.04286,0.012091,0.000523,0.0809],["r ~ axis","same_axis",0.093494,0.025649,0.000367,None],
   ["r ~ spectrum","(Intercept)",0.04883,0.009578,1.012e-06,0.2876],["r ~ spectrum","same_spectrum",0.377578,0.048365,9.083e-13,None],
   ["r ~ axis + spectrum","(Intercept)",0.04286,0.010622,8.669e-05,0.2953],["r ~ axis + spectrum","same_axis",0.03134,0.024338,0.1998,None],
   ["r ~ axis + spectrum","same_spectrum",0.352208,0.052127,2.921e-10,None]]
for x in C: put([x[0],x[1],round(x[2],4),round(x[3],4),f"{x[4]:.3g}"]+([round(x[5],4)] if x[5] is not None else [""]))
put(["same_axis marks pairs from the same organ axis; same_spectrum marks pairs from the same aetiological spectrum (13 labels; six duplicated pairs)."],body,wrap=True)
r+=1
put(["(D) Within- and between-axis correlation for each phenotype"],bold)
put(["Phenotype","Code","Axis","Mean within","Mean between","Max within","Difference","Direction consistent"],hdr,fill)
for x in V["Dp"]: put([x[0],x[1],x[2],x[3],x[4],x[5],x[6],x[7]])
r+=1
put(["(E) Leave-one-pair-out analysis of the spectrum regression (r ~ same_axis + same_spectrum)"],bold)
put(["Model","Pairwise r","same_axis","same_spectrum","R squared"],hdr,fill)
for x in V["E"]: put(x)
r+=1
put(["(F) Cross-axis recurrence of nominal signals (taxon-label permutation, 2,000 draws)"],bold)
put(["Statistic","P < 0.05 layer","P < 0.01 layer","Note"],hdr,fill)
F=V["F"]; f5=F["p05"]; f1=F["p01"]
put(["Taxa spanning >= 2 axes (observed)",f5[0],f1[0],"A taxon with nominal pairs in more than one axis"])
put(["Null mean (2.5th-97.5th percentile)",f"{f5[1]} ({f5[2]}-{f5[3]})",f"{f1[1]} ({f1[2]}-{f1[3]})","Taxon labels permuted within each endpoint, preserving per-endpoint hit counts"])
put(["P (observed >= null)",f5[4],f1[4],"One-sided"])
put(["Within-axis repeats (observed)",f5[5],f1[5],"Same taxon, same axis, >= 2 nominal pairs"])
put(["Null mean (2.5th-97.5th percentile)",f"{f5[6]} ({f5[7]}-{f5[8]})",f"{f1[6]} ({f1[7]}-{f1[8]})",""])
put(["P (observed >= null)",f5[9],f1[9],"One-sided"])
r+=1
put(["(G) Pairwise control-sample overlap vs MR Z-score correlation (153 outcome pairs)"],bold)
put(["a","b","r","rho_ctrl","share"],hdr,fill)
prim=pd.read_csv(root+"/02_results/v12/MR_primary.csv"); prim["Z"]=prim.b/prim.se
ph=["K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC","L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS","F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE","NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY"]
Z=prim.pivot(index="id.exposure",columns="pheno",values="Z")[ph]
Rm=Z.corr(method="spearman")
for i in range(18):
    for j in range(i+1,18):
        a,b=ph[i],ph[j]; meta=ctrl.get((a,b)) or ctrl.get((b,a))
        put([a,b,round(float(Rm.iloc[i,j]),4)]+([meta[0],meta[1]] if meta else ["",""]))
r+=1
put(["(H) D and Mantel-type r under the same 10,000 axis-label permutations"],bold)
put(["stat","value"],hdr,fill)
for x in [["D",V["D"]],["P_D",0.0007],["Mantel_r",0.284],["P_r",0.0007],["n_perm",10000]]: put(x)
r+=1
put(["(I) Exact enumeration of all 48 relabellings that keep endpoints within their aetiological spectrum"],bold)
put(["n_relabel","D_min","D_max","D_obs","P_within_spectrum"],hdr,fill)
put([48,V["D"],V["D"],V["D"],1])
put(["Every relabelling leaves axis membership unchanged, so D is invariant (degenerate null)."],body,wrap=True)
r+=1
put(["(J) All 24 representative combinations for the 13-phenotype deduplication"],bold)
put(["Combination","IBD representative","Psoriasis representative","Mood representative","Liver representative","D"],hdr,fill)
for k,x in enumerate(V["J"],1): put([k]+x)
r+=1
put(["(K) All 48 representative combinations for the 12-phenotype deduplication cited in the text"],bold)
put(["Combination","IBD representative","Psoriasis representative","Mood representative","Liver representative","Metabolic representative","D"],hdr,fill)
for k,x in enumerate(V["J2"],1): put([k]+x)
put(["Range −0.0148 to 0.0113; median −0.0014."],body)
r+=1
put(["(L) Axis-definition sensitivity and nested-endpoint controls"],bold)
put(["Analysis","Phenotypes","D","Permutation P"],hdr,fill)
K=V["K"]
rows=[["Four-axis partition (observed)",18,K["obs"][0],"0.0007"],
      ["Gut axis removed",13,K["Gut removed"][0],"<0.001"],
      ["Skin axis removed",12,K["Skin removed"][0],"<0.001"],
      ["Brain axis removed",15,K["Brain removed"][0],"<0.001"],
      ["Metabolic-liver axis removed",14,K["Metab removed"][0],"<0.001"],
      ["Gut + skin subset (11 phenotypes)",11,0.0974,"<0.001"],
      ["Four within-family pairs removed","18",K["4 pairs removed"][0],"0.025"],
      ["16-phenotype non-nested set",16,K["16-set"][0],"0.024"],
      ["12-phenotype spectrum-deduplicated set (48 choices)","12",-0.0148,"0.71"]]
for x in rows: put(x)
put(["The four within-family pairs are IBD-UC, IBD-CD, UC-CD and psoriasis-psoriasis vulgaris. The 16-phenotype set omits the IBD union and psoriasis vulgaris. The 12-phenotype set keeps one representative per spectrum (range across all 48 choices)."],body,wrap=True)
r+=1
put(["(M) Agreement between hierarchical clustering and the four-axis partition"],bold)
put(["k","Adjusted Rand index vs four axes","Adjusted Rand index vs barrier/systemic"],hdr,fill)
for x in [[2,-0.022,-0.04],[3,-0.055,-0.069],[4,-0.057,-0.07],[5,0.146,0.044],[6,0.2,0.173]]: put(x)
put(["Hierarchical clustering (average linkage, distance = 1 - r) of the 18 x 18 Spearman correlation matrix; ARI remains low at every k (maximum 0.200)."],body,wrap=True)
for col,w in zip("ABCDEFGH",[10,28,26,22,22,20,18,16]): ws.column_dimensions[col].width=w
ws.freeze_panes="A2"
wb.save(src)
print("rebuilt S5, rows",r-1)
