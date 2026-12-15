## 301_mr_raps_round5.R -- MR-RAPS sensitivity for the full 211 x 18 matrix
##
## Reported in Table S7 (b_raps / se_raps / p_raps columns). Requires mr.raps;
## the weighted median, weighted mode and MR-Egger columns of Table S7 come from
## 415_robust_estimators_v12.R.
##
## Input : 02_results/exposure_clean.csv, 01_outcome_filtered/<PHENO>.csv
## Output: 02_results/Table8_mr_raps_round5.csv
##         02_results/301_mr_raps_round5_summary.txt
##
## Pairs with fewer than three harmonised variants are skipped, matching the
## MR-Egger requirement in 415_robust_estimators_v12.R.

source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
  library(mr.raps)
})

ex_f <- file.path(OUT, "exposure_clean.csv")
if (!file.exists(ex_f)) ex_f <- file.path(DIR, "00_exposure", "exposure_clean.csv")
if (!file.exists(ex_f)) stop("missing exposure_clean.csv")

ex <- fread(ex_f)
exposure_dat <- as.data.frame(ex[, c("SNP", "exposure", "id.exposure",
  "effect_allele.exposure", "other_allele.exposure", "eaf.exposure",
  "beta.exposure", "se.exposure", "pval.exposure", "samplesize.exposure")])

hush <- function(code) {
  con <- file(nullfile(), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({sink(type = "message"); sink(); close(con)}, add = TRUE)
  force(code)
}

out <- list()
for (ph in PHENOS) {
  f <- file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv"))
  if (!file.exists(f)) next
  od <- fread(f)
  if (!nrow(od)) next

  out_dat <- format_data(as.data.frame(od), type = "outcome",
    snp_col = "SNP", beta_col = "beta", se_col = "se",
    effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    eaf_col = "eaf", pval_col = "pval")
  dat <- hush(harmonise_data(exposure_dat, out_dat, action = 2))
  dat <- dat[dat$mr_keep, ]
  if (!nrow(dat)) next

  for (tx in unique(dat$id.exposure)) {
    d <- dat[dat$id.exposure == tx, ]
    if (nrow(d) < 3) next
    r <- tryCatch(
      suppressWarnings(hush(mr.raps(d, diagnostics = FALSE,
        over.dispersion = TRUE, loss.function = "huber"))),
      error = function(e) NULL)
    if (is.null(r) || is.null(r$beta.hat)) next
    out[[length(out) + 1]] <- data.table(
      id.exposure = tx, exposure = d$exposure[1], pheno = ph, nsnp = nrow(d),
      b_raps = r$beta.hat, se_raps = r$beta.se,
      p_raps = 2 * pnorm(-abs(r$beta.hat / r$beta.se)),
      tau2_raps = r$tau2.hat)
  }
  cat("done", ph, "\n")
}

tab <- rbindlist(out, fill = TRUE)
fwrite(tab, file.path(OUT, "Table8_mr_raps_round5.csv"))

prim <- fread(file.path(OUT, "MR_primary.csv"))
mm <- merge(prim[, .(id.exposure, exposure, pheno, b_ivw = b, p_ivw = pval)],
  tab, by = c("id.exposure", "pheno"))

sink(file.path(OUT, "301_mr_raps_round5_summary.txt"))
cat("=== MR-RAPS ===\n")
cat("matched pairs:", nrow(mm), "/", nrow(prim), "\n")
cat("direction consistency:", round(100 * mean(sign(mm$b_ivw) == sign(mm$b_raps), na.rm = TRUE), 1), "%\n")
cat("P<0.05: IVW", sum(mm$p_ivw < 0.05), "-> RAPS", sum(mm$p_raps < 0.05), "\n")
cat("P<0.01: IVW", sum(mm$p_ivw < 0.01), "-> RAPS", sum(mm$p_raps < 0.01), "\n")
cat("global BH FDR<0.05 RAPS:", sum(p.adjust(mm$p_raps, "BH") < 0.05), "\n\n")
cand <- mm[p_ivw < 0.01][order(p_ivw)]
print(cand[, .(exposure, pheno, nsnp, b_ivw = round(b_ivw, 3),
  p_ivw = signif(p_ivw, 2), b_raps = round(b_raps, 3),
  p_raps = signif(p_raps, 2))], nrows = 30)
sink()
cat("raps rows", nrow(tab), "\n")