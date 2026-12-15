## 415_robust_estimators_v12.R — weighted median, weighted mode and MR-Egger
## for the 24 pairs at P < 0.01 (Table S7 columns b_wm, b_mode, b_egger).
## MR-RAPS is added by 301_mr_raps_round5.R.
##
## Input : 02_results/exposure_clean.csv (or 00_exposure/exposure_clean.csv),
##         01_outcome_filtered/<PHENO>.csv, 02_results/MR_primary.csv
## Output: 02_results/v12/Table9_robust_estimators_v12.csv

source("R/00_config.R")
suppressMessages({library(data.table); library(TwoSampleMR)})

ex_f <- file.path(OUT, "exposure_clean.csv")
if (!file.exists(ex_f)) ex_f <- file.path(DIR, "00_exposure", "exposure_clean.csv")
if (!file.exists(ex_f)) stop("missing exposure_clean.csv")

ex <- fread(ex_f)
exposure_dat <- as.data.frame(ex[, c("SNP", "exposure", "id.exposure",
  "effect_allele.exposure", "other_allele.exposure", "eaf.exposure",
  "beta.exposure", "se.exposure", "pval.exposure", "samplesize.exposure")])

prim <- fread(file.path(OUT, "MR_primary.csv"))
cand <- prim[pval < 0.01]
pheno <- unique(cand$pheno)

hush <- function(code) {
  con <- file(nullfile(), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({sink(type = "message"); sink(); close(con)}, add = TRUE)
  force(code)
}

out <- list()
for (ph in pheno) {
  od <- fread(file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv")))
  out_dat <- format_data(as.data.frame(od), type = "outcome", snp_col = "SNP",
    beta_col = "beta", se_col = "se", effect_allele_col = "effect_allele",
    other_allele_col = "other_allele", eaf_col = "eaf", pval_col = "pval")
  dat <- hush(harmonise_data(exposure_dat, out_dat, action = 2))
  sub <- cand[pheno == ph]
  for (i in seq_len(nrow(sub))) {
    d <- dat[dat$id.exposure == sub$id.exposure[i] & dat$mr_keep, ]
    if (!nrow(d)) next
    wm <- tryCatch(hush(mr(d, method_list = "mr_weighted_median")), error = function(e) NULL)
    wmod <- tryCatch(hush(mr(d, method_list = "mr_weighted_mode")), error = function(e) NULL)
    eg <- tryCatch(hush(mr(d, method_list = "mr_egger_regression")), error = function(e) NULL)
    out[[length(out) + 1]] <- data.table(
      id.exposure = sub$id.exposure[i], exposure = sub$exposure[i], pheno = ph,
      nsnp = nrow(d),
      b_ivw = sub$b[i], b_wm = if (is.null(wm)) NA else wm$b,
      p_wm = if (is.null(wm)) NA else wm$pval,
      b_mode = if (is.null(wmod)) NA else wmod$b,
      p_mode = if (is.null(wmod)) NA else wmod$pval,
      b_egger = if (is.null(eg)) NA else eg$b,
      p_egger = if (is.null(eg)) NA else eg$pval)
  }
}

res <- rbindlist(out)
dir.create(file.path(OUT, "v12"), showWarnings = FALSE)
fwrite(res, file.path(OUT, "v12", "Table9_robust_estimators_v12.csv"))
res[, atten := abs(b_wm) / abs(b_ivw)]
res[, closer := abs(b_wm) < abs(b_ivw)]
cat("n pairs:", nrow(res), "\n")
cat("WM P<0.05:", sum(res$p_wm < 0.05, na.rm = TRUE),
    " P<0.01:", sum(res$p_wm < 0.01, na.rm = TRUE),
    " min P:", signif(min(res$p_wm, na.rm = TRUE), 3), "\n")
cat("Mode P<0.05:", sum(res$p_mode < 0.05, na.rm = TRUE),
    " min P:", signif(min(res$p_mode, na.rm = TRUE), 3), "\n")
cat("Egger P<0.05:", sum(res$p_egger < 0.05, na.rm = TRUE),
    " min P:", signif(min(res$p_egger, na.rm = TRUE), 3), "\n")
cat("median |b_WM|/|b_IVW|:", round(median(res$atten, na.rm = TRUE), 3),
    " closer to null:", sum(res$closer, na.rm = TRUE), "/", nrow(res), "\n")