## 12b_BF43.R -- prior-free BF43 from archived coloc posteriors
## Input : 02_results/coloc_results_archived.csv (written by 12_coloc_eqtlcat.R)
## Output: 02_results/Table_S11_BF43.csv
##
## BF43 = (PP.H4 / PP.H3) * (p1 * p2 / p12)
## In coloc::coloc.abf the H3 prior is p1 * p2 and the H4 prior is p12.
## The posterior H4:H3 odds divided by p12/(p1*p2) give a Bayes factor
## that does not depend on the prior.

suppressMessages(library(data.table))

root <- Sys.getenv("CROSS_AXIS_ROOT", getwd())
f <- file.path(root, "02_results", "coloc_results_archived.csv")
if (!file.exists(f)) {
  f <- file.path(root, "02_results", "Table4_coloc.csv")
  message("using Table4_coloc.csv as the archived posterior table")
}
if (!file.exists(f)) stop("Missing ", f, "; run R/12_coloc_eqtlcat.R first.")

d <- fread(f)
p1 <- 1e-4; p2 <- 1e-4; p12 <- 1e-4
d[, BF43 := (PP.H4 / PP.H3) * (p1 * p2 / p12)]
setorder(d, -PP.H4)

out <- d[, .(pheno, exposure, axis, tissue, gene, nsnps,
             PP.H3, PP.H4, BF43, top_snp)]
fwrite(out, file.path(root, "02_results", "Table_S11_BF43.csv"))
cat("BF43 written for", nrow(out), "gene-endpoint combinations\n")
cat("Top rows:\n")
print(head(out, 3))