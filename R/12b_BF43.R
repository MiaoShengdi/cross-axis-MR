## 12b_BF43.R -- prior-free BF43 from archived coloc posteriors
## Input : 02_results/coloc_results_archived.csv (written by 12_coloc_eqtlcat.R)
## Output: 02_results/Table_S11_BF43.csv
##
## BF43 = (PP.H4 / PP.H3) * (p1 * p2 * (nsnps - 1) / p12)
## The (nsnps - 1) term is the coloc prior for H3: any one of the
## nsnps - 1 non-lead variants can be the distinct causal variant.
## Omitting it inflates the evidence for H3 by a factor of nsnps - 1.

suppressMessages(library(data.table))

root <- Sys.getenv("CROSS_AXIS_ROOT", getwd())
f <- file.path(root, "02_results", "coloc_results_archived.csv")
if (!file.exists(f)) stop("Missing ", f, "; run R/12_coloc_eqtlcat.R first.")

d <- fread(f)
p1 <- 1e-4; p2 <- 1e-4; p12 <- 1e-4
d[, BF43 := (PP.H4 / PP.H3) * (p1 * p2 * (nsnps - 1) / p12)]
setorder(d, -PP.H4)

out <- d[, .(pheno, exposure, axis, tissue, gene, nsnps,
             PP.H3, PP.H4, BF43, top_snp)]
fwrite(out, file.path(root, "02_results", "Table_S11_BF43.csv"))
cat("BF43 written for", nrow(out), "gene-endpoint combinations\n")
cat("Top rows:\n")
print(head(out, 3))