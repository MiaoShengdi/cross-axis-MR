import pandas as pd, openpyxl
from openpyxl.styles import Font
xp=r"E:/学弟的专刊投稿/cross_axis_MR/BRR_v12_投稿版/Supplementary_Tables_S1-S13_v12.xlsx"
d=pd.read_csv(r"E:/学弟的专刊投稿/cross_axis_MR/02_results/Table4_coloc.csv")
wb=openpyxl.load_workbook(xp)
ws=wb["S11 colocalisation"]
r0=ws.max_row+2
ws.cell(r0,1,"(D) Full posterior table: all 588 gene-endpoint combinations at p12 = 1e-4 (p1 = p2 = 1e-4)").font=Font(bold=True)
ws.cell(r0+1,1,"BF43 = (PP.H4/PP.H3)/(p12/(p1*p2)); at these priors the denominator is 1e4. Median PP.H4 = 0.078; twelve combinations exceed 0.5.")
hdr=["gene","gene_name","exposure","pheno","axis","tissue","nsnps","PP.H0","PP.H1","PP.H2","PP.H3","PP.H4","BF43","top_snp"]
for j,h in enumerate(hdr,1): ws.cell(r0+2,j,h).font=Font(bold=True)
bf=(d["PP.H4"]/d["PP.H3"])/1e4
for k,(_,row) in enumerate(d.iterrows()):
    vals=[row["gene"],row["gene_name"],row["exposure"],row["pheno"],row["axis"],row["tissue"],row["nsnps"],row["PP.H0"],row["PP.H1"],row["PP.H2"],row["PP.H3"],row["PP.H4"],float(bf.iloc[k]),row["top_snp"]]
    for j,v in enumerate(vals,1): ws.cell(r0+3+k,j,v)
wb.save(xp)
print("appended",len(d),"rows; last row",ws.max_row,"median",round(float(d["PP.H4"].median()),4))
