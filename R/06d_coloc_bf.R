## 06d_coloc_bf.R -- BF43 from unrounded coloc posteriors
## BF43 = (PP.H4 / PP.H3) * (p1 * p2 / p12), with p1 = p2 = 1e-4
##
## Input : 02_results/v12/Table7b_coloc_BF.csv  (12 combinations x 4 priors,
##         unrounded PP.H0-H4, archived output of 408_coloc_sensitivity_v12.R)
## Output: 02_results/Table21_coloc_bf.csv
##
## Table7_coloc_sensitivity.csv stores PP.H3 and PP.H4 rounded to three
## decimals. Computing BF43 from it gives 0.001221 at p12 = 1e-3 instead of
## the correct 0.001176, so that file is not used here. If the unrounded
## archive is absent the script stops rather than silently falling back.

suppressPackageStartupMessages(library(data.table))
DIR <- getwd()

f <- file.path(DIR, "02_results", "v12", "Table7b_coloc_BF.csv")
if (!file.exists(f)) f <- file.path(DIR, "02_results", "Table7b_coloc_BF.csv")
if (!file.exists(f)) {
  stop("missing the unrounded coloc archive (Table7b_coloc_BF.csv); ",
       "run 408_coloc_sensitivity_v12.R first")
}

d <- fread(f)
d[, BF43_check := (PP.H4 / PP.H3) * (1e-4 * 1e-4 / p12)]
if (max(abs(d$BF43 - d$BF43_check)) > 1e-6) {
  stop("BF43 in the archive does not match (PP.H4/PP.H3) * (p1*p2/p12)")
}

out <- d[, .(exposure, pheno, tissue, gene, prior = p12, PP.H3, PP.H4, BF43)]
setorder(out, gene, prior)
fwrite(out, file.path(DIR, "02_results", "Table21_coloc_bf.csv"))

print(out[gene == "ENSG00000196990"])
cat("\nBF43 range across priors for FAM163B:",
    signif(range(out[gene == "ENSG00000196990", BF43]), 3), "\n")
cat("BF43 range across all", nrow(out), "rows:",
    signif(range(out$BF43), 3), "\n")