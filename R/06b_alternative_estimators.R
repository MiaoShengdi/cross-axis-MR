## 06b_alternative_estimators.R  --  exploratory estimator matrix, not reported
##
## This script re-estimates every pair at P < 0.05 (166 pairs) with weighted
## mode and trimmed IVW. It is retained as an exploratory check and does not
## generate a manuscript table. The estimator table that is reported
## (Table S7, 24 nominal pairs) comes from R/v12/415_robust_estimators_v12.R
## (weighted median, weighted mode, MR-Egger) and R/v12/301_mr_raps_round5.R
## (robust adjusted profile score).
##
## MR-PRESSO is not carried forward here: the matrix-wide studentised-residual
## screen is in R/v12/215_presso_radial_sim.R and the global test on the nominal
## pairs is in R/v12/567_presso_v12.R. Its outlier test needs an adequate
## instrument count (range 3-21), so the global statistic was unstable for many
## pairs. Trimmed IVW and the weighted mode take over its robustness role.
##
## Input : 02_results/exposure_clean.csv, 01_outcome_filtered/<PHENO>.csv,
##         02_results/MR_primary.csv
## Output: 02_results/Table8_robust_estimators.csv (166 pairs, exploratory)

source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})

ex <- fread(file.path(OUT, "exposure_clean.csv"))
ex[, `:=`(mr_keep.exposure = TRUE, pval_origin.exposure = "reported")]
prim <- fread(file.path(OUT, "MR_primary.csv"))
nom <- prim[pval < 0.05, .(id.exposure, pheno)]

rows <- list()

for (ph in unique(nom$pheno)) {
  f <- file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv"))
  if (!file.exists(f)) next
  o <- fread(f)
  setnames(o, c("SNP", "beta", "se", "pval", "effect_allele", "other_allele"),
                c("SNP", "beta.outcome", "se.outcome", "pval.outcome",
                  "effect_allele.outcome", "other_allele.outcome"))
  o[, `:=`(id.outcome = ph, outcome = ph, mr_keep.outcome = TRUE)]

  dat <- try(harmonise_data(ex, o, action = 2), silent = TRUE)
  if (inherits(dat, "try-error")) next
  dat <- dat[dat$mr_keep, ]
  if (!nrow(dat)) next

  ## weighted mode, both weighting schemes TwoSampleMR offers
  wm <- try(mr_weighted_mode(dat), silent = TRUE)

  for (id in unique(dat$id.exposure)) {
    if (!nom[, any(id.exposure == id & pheno == ph)]) next
    d <- dat[dat$id.exposure == id, ]
    if (nrow(d) < 4) next

    fit3 <- ivw_trimmed(d$beta.exposure, d$se.exposure,
                        d$beta.outcome, d$se.outcome, drop = 3L)
    fit2 <- ivw_trimmed(d$beta.exposure, d$se.exposure,
                        d$beta.outcome, d$se.outcome, drop = 2L)
    if (is.null(fit3)) next

    ## TwoSampleMR returns one row per pair for the weighted mode; when the
    ## simple and the default weighting differ, the second row is kept as well.
    wm_id <- if (!inherits(wm, "try-error")) wm[wm$id.exposure == id, ] else NULL
    mode_w <- if (!is.null(wm_id) && nrow(wm_id) >= 1) wm_id$b[1] else NA_real_
    se_mode_w <- if (!is.null(wm_id) && nrow(wm_id) >= 1) wm_id$se[1] else NA_real_

    rows[[length(rows) + 1]] <- data.table(
      id.exposure = id,
      exposure = d$exposure[1],
      pheno = ph,
      nsnp = nrow(d),
      b_ivw = prim[id.exposure == id & pheno == ph, b],
      p_ivw = prim[id.exposure == id & pheno == ph, pval],
      b_mode_w = mode_w,
      se_mode_w = se_mode_w,
      b_mode_s = if (!is.null(wm_id) && nrow(wm_id) >= 2) wm_id$b[2] else NA_real_,
      se_mode_s = if (!is.null(wm_id) && nrow(wm_id) >= 2) wm_id$se[2] else NA_real_,
      b_trim3 = fit3$b, se_trim3 = fit3$se, p_trim3 = fit3$pval,
      b_trim2 = fit2$b, se_trim2 = fit2$se, p_trim2 = fit2$pval,
      n_kept_3 = fit3$nsnp
    )
  }
  message(ph, " done")
}

est <- rbindlist(rows, fill = TRUE)
est[, `:=`(
  p_mode_w = 2 * pnorm(-abs(b_mode_w / se_mode_w)),
  p_mode_s = 2 * pnorm(-abs(b_mode_s / se_mode_s)),
  same_dir_mode_w = sign(b_mode_w) == sign(b_ivw),
  same_dir_mode_s = sign(b_mode_s) == sign(b_ivw),
  same_dir_trim3 = sign(b_trim3) == sign(b_ivw)
)]

fwrite(est, file.path(OUT, "Table8_robust_estimators.csv"))

cat("pairs with alternative estimates:", nrow(est), "\n")
cat("sign agreement, weighted mode:", round(100 * mean(est$same_dir_mode_w, na.rm = TRUE), 1),
    "% | trimmed IVW:", round(100 * mean(est$same_dir_trim3, na.rm = TRUE), 1), "%\n")
