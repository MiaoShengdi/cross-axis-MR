## 07_export_tables.R  --  supplementary tables and the threshold sensitivity
##
## Input : 02_results/MR_primary.csv, exposure_clean.csv, Table4_coloc.csv,
##         01_outcome_filtered/<PHENO>.csv
## Output: 02_results/TableS2_all_pairs.csv        all 3,798 pairs
##         02_results/nominal_pairs.csv            the 25 pairs at P < 0.01 (input of 10)
##         02_results/Table1_nominal_pairs.csv     same, ordered by P
##         02_results/Table2_evidence_tiers.csv    MR + colocalisation tiers
##         02_results/Table23_threshold_sensitivity.csv
##         Supplementary_Tables_S1-S7.xlsx          optional, needs openxlsx

source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})

prim <- with_axis(fread(file.path(OUT, "MR_primary.csv")))

## ---------- the full matrix -------------------------------------------------
s2 <- prim[order(pval), .(id.exposure, id.outcome, exposure, pheno, axis, nsnp,
                          b, se, z = b / se, pval, OR, OR_lci, OR_uci,
                          Q, Q_df, Q_pval, se_inflation,
                          egger_int, egger_int_p,
                          p_fdr_within, p_fdr_global)]
fwrite(s2, file.path(OUT, "TableS2_all_pairs.csv"))

## ---------- the two nominal layers -----------------------------------------
nom01 <- prim[pval < 0.01][order(pval)]
fwrite(nom01, file.path(OUT, "nominal_pairs.csv"))          # consumed by 10
fwrite(nom01[, .(exposure, pheno, axis, nsnp, OR, OR_lci, OR_uci,
                 pval, p_fdr_within, p_fdr_global, Q, Q_df, Q_pval, egger_int_p)],
       file.path(OUT, "Table1_nominal_pairs.csv"))
## candidate pairs in the form Figure 2C expects
fwrite(nom01[, .(exposure, pheno, axis, nsnp, b, se, pval, OR)],
       file.path(OUT, "Table1_candidate_pairs.csv"))

## ---------- evidence tiers --------------------------------------------------
coloc_f <- file.path(OUT, "Table4_coloc.csv")
if (file.exists(coloc_f)) {
  cl <- fread(coloc_f)
  best <- cl[, .(PP.H4 = max(PP.H4, na.rm = TRUE),
                 gene = gene[which.max(PP.H4)]), by = .(exposure, pheno)]
  tier <- merge(nom01, best, by = c("exposure", "pheno"), all.x = TRUE)
  tier[, tier := fifelse(!is.na(PP.H4) & PP.H4 > 0.8, "Tier 1",
                  fifelse(!is.na(PP.H4) & PP.H4 > 0.5, "Tier 2", "Tier 3"))]
  fwrite(tier[, .(exposure, pheno, axis, OR, pval, PP.H4, gene, tier)],
         file.path(OUT, "Table2_evidence_tiers.csv"))
}

## ---------- instrument-threshold sensitivity --------------------------------
## Re-run the IVW estimate with instruments taken at 1e-5, 1e-6 and 5e-8.
## The archived exposure file is the 1e-5 set (largest p = 9.9976e-06), so a
## 1e-4 row cannot be formed from it; the published ladder (Table S13) starts at
## 1e-5 and re-selects instruments from the raw MiBioGen file in
## v12/403_threshold_v12.R.
ex <- fread(file.path(OUT, "exposure_clean.csv"))
ex[, `:=`(mr_keep.exposure = TRUE, pval_origin.exposure = "reported")]

run_threshold <- function(thr) {
  ex_t <- ex[pval.exposure < thr]
  if (!nrow(ex_t)) return(NULL)
  out <- list()
  for (ph in PHENOS) {
    f <- file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv"))
    if (!file.exists(f)) next
    o <- fread(f)
    setnames(o, c("SNP", "beta", "se", "pval", "effect_allele", "other_allele"),
                  c("SNP", "beta.outcome", "se.outcome", "pval.outcome",
                    "effect_allele.outcome", "other_allele.outcome"))
    o[, `:=`(id.outcome = ph, outcome = ph, mr_keep.outcome = TRUE)]
    dat <- try(harmonise_data(ex_t, o, action = 2), silent = TRUE)
    if (inherits(dat, "try-error")) next
    dat <- dat[dat$mr_keep, ]
    if (!nrow(dat)) next
    out[[ph]] <- dat[, {
      f2 <- ivw_mre(beta.exposure, se.exposure, beta.outcome, se.outcome)
      .(exposure = exposure[1], pheno = ph, nsnp = f2$nsnp, OR = exp(f2$b),
        pval = f2$pval)
    }, by = id.exposure]
  }
  if (!length(out)) return(NULL)
  r <- rbindlist(out)
  r[, threshold := thr]
  r
}

thr_tab <- rbindlist(lapply(c(1e-5, 1e-6, 5e-8), run_threshold), fill = TRUE)
if (nrow(thr_tab)) {
  summ <- thr_tab[, .(pairs_estimated = .N, nominal = sum(pval < 0.05),
                      min_p = min(pval), median_nsnp = median(nsnp)),
                  by = threshold][order(-threshold)]
  fwrite(summ, file.path(OUT, "Table23_threshold_sensitivity.csv"))
  cat("threshold sensitivity:\n"); print(summ)
}

## ---------- optional composite workbook -------------------------------------
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  add <- function(name, dt) {
    openxlsx::addWorksheet(wb, substr(name, 1, 31))
    openxlsx::writeData(wb, substr(name, 1, 31), dt)
  }
  add("S1 power", fread(file.path(OUT, "Table28_power.csv")))
  add("S2 all pairs", s2)
  add("S3 nominal pairs", nom01)
  add("S4 axis structure", fread(file.path(OUT, "Table21b_pair_level.csv")))
  add("S4E sample overlap", fread(file.path(OUT, "Table17_sample_overlap.csv")))
  add("S6 robustness", fread(file.path(OUT, "Table8_robust_estimators.csv")))
  add("S6E se inflation", fread(file.path(OUT, "Table27_se_inflation_audit.csv")))
  add("S7 reverse MR", fread(file.path(OUT, "reverse_MR_results.csv")))
  openxlsx::saveWorkbook(wb, file.path(DIR, "Supplementary_Tables_S1-S7.xlsx"), overwrite = TRUE)
  cat("workbook written\n")
} else {
  message("openxlsx not installed: CSV tables written, workbook skipped")
}

cat("tables written to", OUT, "\n")
