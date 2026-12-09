## 12_dedup_ledger.R  --  how many independent tests does the 3,798-pair matrix hold?
##
## Taxonomic entries of one instrument set (order, family, genus) return
## identical estimates, so the matrix over-counts. The merge key used throughout
## the paper is EXACT equality of (endpoint, beta, SE, P). This script prints the
## ledger behind the 3,478 figure and, for transparency, the same count when the
## printed odds ratios and confidence limits are rounded first: readers who
## collapse on the printed values rather than on beta/SE obtain slightly
## different totals, and this table is what those differences should be checked
## against. The P < 0.05 and P < 0.01 counts (145 and 21) are identical under
## every variant below.
##
## Input : 02_results/MR_primary.csv
## Output: 02_results/Table12_dedup_ledger.csv

source("R/00_config.R")
suppressMessages(library(data.table))

prim <- fread(file.path(OUT, "MR_primary.csv"))
for (cc in c("b", "se", "pval", "OR", "OR_lci", "OR_uci"))
  prim[[cc]] <- as.numeric(prim[[cc]])

EXACT <- c("pheno", "b", "se", "pval")

ledger <- function(d, key, label) {
  ind <- unique(d, by = key)
  data.table(
    scenario          = label,
    merge_key         = paste(key, collapse = " + "),
    duplicate_rows    = nrow(d) - nrow(ind),
    independent_tests = nrow(ind),
    duplicate_share   = round((nrow(d) - nrow(ind)) / nrow(d) * 100, 2),
    p05 = sum(ind$pval < 0.05),
    p01 = sum(ind$pval < 0.01),
    p001 = sum(ind$pval < 0.001)
  )
}

round_ci <- function(d, digits) {
  out <- copy(d)
  out[, c("OR", "OR_lci", "OR_uci") :=
        lapply(.SD, function(x) round(x, digits)),
      .SDcols = c("OR", "OR_lci", "OR_uci")]
  out
}

led <- rbind(
  ledger(prim, EXACT, "beta/SE/P, full precision (used in the paper)"),
  ledger(round_ci(prim, 4), c("pheno", "OR", "OR_lci", "OR_uci"),
         "printed OR and CI rounded to 4 decimals"),
  ledger(round_ci(prim, 3), c("pheno", "OR", "OR_lci", "OR_uci"),
         "printed OR and CI rounded to 3 decimals")
)

fwrite(led, file.path(OUT, "Table12_dedup_ledger.csv"))
print(led)
cat("\nrows in the primary table:", nrow(prim),
    "; independent tests:", led$independent_tests[1], "\n")
