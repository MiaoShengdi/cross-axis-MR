## 05_coloc.R  --  colocalisation for the nominal pairs, with prior sensitivity
## Input : 02_results/MR_primary.csv, data/raw/regions/*.tsv
##         (each file holds eQTL summary statistics for one gene region;
##          see data/README.md for how the regions were retrieved)
## Output: 02_results/Table4_coloc_repro.csv,
##         02_results/Table7_coloc_sensitivity_repro.csv
##
## This is a reduced reimplementation for the nominal pairs. The archived
## Table4_coloc.csv was produced by 12_coloc_eqtlcat.R, which uses GTEx v8
## tissue sample sizes and selects genes with min p<1e-5 inside each window.
## 05_coloc.R uses the median eQTL N from the region files and centres the
## window on the median eQTL position; the archived Table 7 sensitivity run
## (408_coloc_sensitivity_v12.R) centres on the exposure lead variant. Neither
## file is overwritten here: the outputs carry the _repro suffix and are a
## transparent, runnable check on direction and prior sensitivity, not a
## line-by-line reproduction of Tables 4 and 7.
## The case fraction is not fixed at 0.5: it is ncase/(ncase+nctrl) for each
## endpoint, because the 18 endpoints range from 0.5% to 17% cases.

source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(coloc)
})

REG <- file.path(RAW, "regions")
prim <- with_axis(fread(file.path(OUT, "MR_primary.csv")))

## Nominal pairs only: this is the set for which colocalisation is informative.
## nominal_pairs.csv holds the 24 pairs at P < 0.01; fall back to the top 24 by
## P if the file is missing, so that 05 can also be run on its own.
nom_f <- file.path(OUT, "nominal_pairs.csv")
nom <- if (file.exists(nom_f)) {
  fread(nom_f)[order(pval)]
} else {
  prim[pval < 0.05][order(pval)][1:min(.N, 24)]
}
nom <- nom[1:min(.N, 24)]

run_coloc <- function(eqtl, gwas, p12 = 1e-4, drop_top = FALSE, window_kb = 500,
                      n_case = NA_real_, n_ctrl = NA_real_) {
  eqtl <- copy(eqtl); gwas <- copy(gwas)

  if (drop_top) {
    top <- eqtl[order(pval.eqtl)][1, snp]
    eqtl <- eqtl[snp != top]; gwas <- gwas[snp != top]
  }
  if (!is.null(window_kb)) {
    mid <- median(eqtl$pos)
    eqtl <- eqtl[abs(pos - mid) <= window_kb * 1000]
  }

  sh <- merge(eqtl[, .(snp, beta.eqtl, se.eqtl, maf.eqtl, n.eqtl)],
              gwas[, .(snp, beta.gwas, se.gwas, maf.gwas)], by = "snp")
  sh <- sh[is.finite(beta.eqtl) & is.finite(se.eqtl) &
             is.finite(beta.gwas) & is.finite(se.gwas)]
  if (nrow(sh) < 20) return(NULL)

  d1 <- list(beta = sh$beta.eqtl, varbeta = sh$se.eqtl^2,
             snp = sh$snp, position = seq_len(nrow(sh)),
             type = "quant", N = median(sh$n.eqtl, na.rm = TRUE),
             MAF = pmin(sh$maf.eqtl, 1 - sh$maf.eqtl))
  n_total <- n_case + n_ctrl
  d2 <- list(beta = sh$beta.gwas, varbeta = sh$se.gwas^2,
             snp = sh$snp, position = seq_len(nrow(sh)),
             type = "cc",
             N  = n_total,
             s  = n_case / n_total,
             MAF = pmin(sh$maf.gwas, 1 - sh$maf.gwas))

  r <- try(suppressMessages(coloc.abf(d1, d2, p12 = p12)), silent = TRUE)
  if (inherits(r, "try-error")) return(NULL)

  out <- as.data.table(as.list(r$summary))
  out[, nsnps := nrow(sh)]
  out
}

res <- list(); sens <- list()

for (i in seq_len(nrow(nom))) {
  p    <- nom[i]
  pat  <- paste0(p$exposure, "_", p$pheno, "_*.tsv")
  fs   <- Sys.glob(file.path(REG, pat))
  if (!length(fs)) next

  gwas_f <- file.path(DIR, "01_outcome_filtered", paste0(p$pheno, ".csv"))
  if (!file.exists(gwas_f)) next
  ncc <- NCC[match(p$pheno, pheno)]
  if (is.na(ncc$ncase)) next
  gwas <- fread(gwas_f)
  setnames(gwas, c("SNP","beta","se","pval","eaf"),
                c("snp","beta.gwas","se.gwas","pval.gwas","maf.gwas"),
                skip_absent = TRUE)

  for (f in fs) {
    eqtl <- fread(f)
    need <- c("snp","beta","se","pval","maf","n")
    if (!all(need %in% names(eqtl))) next
    setnames(eqtl, c("beta","se","pval","maf","n"),
                   c("beta.eqtl","se.eqtl","pval.eqtl","maf.eqtl","n.eqtl"))
    g <- sub("_.*$", "", basename(f))

    base <- run_coloc(eqtl, gwas, p12 = 1e-4,
                     n_case = ncc$ncase, n_ctrl = ncc$nctrl)   ## analysis prior
    if (is.null(base)) next
    res[[length(res) + 1]] <- cbind(
      data.table(gene = g, exposure = p$exposure, pheno = p$pheno,
                 axis = AXIS_OF[[p$pheno]]), base)

    ## prior and window sensitivity
    for (pv in c(1e-6, 1e-5, 1e-4, 1e-3)) {
      r <- run_coloc(eqtl, gwas, p12 = pv,
                     n_case = ncc$ncase, n_ctrl = ncc$nctrl)
      if (!is.null(r)) sens[[length(sens) + 1]] <- data.table(
        gene = g, exposure = p$exposure, pheno = p$pheno,
        scenario = paste0("p12=", pv), PP.H4 = r$PP.H4, nsnps = r$nsnps)
    }
    for (sc in c("drop_top_snp", "window_250kb")) {
      r <- run_coloc(eqtl, gwas, p12 = 1e-4,
                     drop_top = sc == "drop_top_snp",
                     window_kb = if (sc == "window_250kb") 250 else 500,
                     n_case = ncc$ncase, n_ctrl = ncc$nctrl)
      if (!is.null(r)) sens[[length(sens) + 1]] <- data.table(
        gene = g, exposure = p$exposure, pheno = p$pheno,
        scenario = sc, PP.H4 = r$PP.H4, nsnps = r$nsnps)
    }
  }
}

if (length(res))  fwrite(rbindlist(res, fill = TRUE),  file.path(OUT, "Table4_coloc_repro.csv"))
if (length(sens)) fwrite(rbindlist(sens, fill = TRUE), file.path(OUT, "Table7_coloc_sensitivity_repro.csv"))

cat("genes tested:", length(res), "\n")