## 06d_coloc_bf.R -- prior-free BF43 from coloc posteriors
## BF43 = (PP.H4/PP.H3) / (p12/(p1*p2)), p1 = p2 = 1e-4
## Input : 02_results/Table7_coloc_sensitivity.csv
## Output: 02_results/Table21_coloc_bf.csv
suppressPackageStartupMessages(library(data.table))
DIR <- getwd()
f <- file.path(DIR, "02_results", "Table7_coloc_sensitivity.csv")
if (!file.exists(f)) stop("Run 05_coloc.R first: missing ", f)
d <- fread(f)
d[, prior := suppressWarnings(as.numeric(sub("^p12=", "", scenario)))]
d <- d[!is.na(prior)]
d[, BF43 := (PP.H4 / PP.H3) / (prior / (1e-4 * 1e-4))]
out <- d[order(gene, prior), .(exposure, pheno, tissue, gene, prior, PP.H3, PP.H4, BF43)]
fwrite(out, file.path(DIR, "02_results", "Table21_coloc_bf.csv"))
print(out[gene == "ENSG00000196990"])
cat("\nBF43 range across priors for FAM163B:",
    signif(range(out[gene == "ENSG00000196990", BF43]), 3), "\n")
