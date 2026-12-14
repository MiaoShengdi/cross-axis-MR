## 03_run_mr.R  --  the full 211 x 18 design
## Input : 02_results/exposure_clean.csv ; 01_outcome_filtered/*.csv
## Output: 02_results/MR_long.csv    (one row per pair per method)
##         02_results/MR_primary.csv (IVW with Cochran-Q-inflated SE)
##         02_results/MR_primary_rucker.csv (Rücker-Q sensitivity)
##
## The estimator is multiplicative random-effects IVW. TwoSampleMR::mr()
## splits the harmonised table by id.exposure and id.outcome, so each row is
## one taxon-endpoint pair, not a pooled estimate across taxa. The standard
## error is inflated by sqrt(max(1, Q_ivw / df)); the uncorrected SE is kept
## in se_fixed. This is the script that generated the archived MR_primary.csv;
## 402_mr_scan_v12.R in 200_revision_round6 is the same analysis with the
## original absolute paths and is retained for provenance.

source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})

ex <- fread(file.path(OUT, "exposure_clean.csv"))
ex[, `:=`(chr.exposure = NULL, pos.exposure = NULL, rank = NULL)]
ex[, `:=`(mr_keep.exposure = TRUE, pval_origin.exposure = "reported")]
exposure_dat <- as.data.frame(ex)

methods <- c("mr_ivw", "mr_ivw_mre", "mr_weighted_median", "mr_egger_regression")

hush <- function(code) {
  con <- file(nullfile(), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  force(code)
}

pick_het <- function(het, method_label, value_cols) {
  if (is.null(het) || nrow(het) == 0) return(NULL)
  h <- as.data.table(het)[method == method_label]
  if (nrow(h) == 0) return(NULL)
  h <- unique(h, by = "id.exposure")
  h[, ..value_cols]
}

run_one <- function(ph) {
  f <- file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv"))
  if (!file.exists(f)) return(NULL)
  od <- fread(f)
  if (nrow(od) == 0) return(NULL)

  out_dat <- format_data(as.data.frame(od), type = "outcome",
                         snp_col = "SNP", beta_col = "beta", se_col = "se",
                         effect_allele_col = "effect_allele",
                         other_allele_col = "other_allele",
                         eaf_col = "eaf", pval_col = "pval")

  dat <- hush(harmonise_data(exposure_dat, out_dat, action = 2))
  n_ambig <- sum(!dat$mr_keep)
  dat <- dat[dat$mr_keep, ]
  if (nrow(dat) == 0) return(NULL)

  res <- as.data.frame(hush(mr(dat, method_list = methods)))
  if (nrow(res) == 0) return(NULL)

  het <- tryCatch(as.data.frame(hush(mr_heterogeneity(dat))), error = function(e) NULL)
  ple <- tryCatch(as.data.frame(hush(mr_pleiotropy_test(dat))), error = function(e) NULL)

  ## Join Q by id.exposure, never by the display name: 211 identifiers
  ## collapse to 197 names and 15 names are shared by several taxa.
  q_ivw <- pick_het(het, "Inverse variance weighted",
                    c("id.exposure", "Q", "Q_df", "Q_pval"))
  if (!is.null(q_ivw)) setnames(q_ivw, c("Q", "Q_df", "Q_pval"),
                                c("Q_ivw", "Q_df_ivw", "Q_p_ivw"))
  q_egg <- pick_het(het, "MR Egger",
                    c("id.exposure", "Q", "Q_df", "Q_pval"))
  if (!is.null(q_egg)) setnames(q_egg, c("Q", "Q_df", "Q_pval"),
                                c("Q_rucker", "Q_df_rucker", "Q_p_rucker"))

  res <- as.data.table(res)
  res[, pheno := ph]
  res[, n_ambig := n_ambig]
  if (!is.null(q_ivw)) res <- merge(res, q_ivw, by = "id.exposure", all.x = TRUE, sort = FALSE)
  if (!is.null(q_egg)) res <- merge(res, q_egg, by = "id.exposure", all.x = TRUE, sort = FALSE)
  if (!is.null(ple)) {
    p <- as.data.table(ple)[, .(id.exposure, egger_int = egger_intercept, egger_int_p = pval)]
    p <- unique(p, by = "id.exposure")
    res <- merge(res, p, by = "id.exposure", all.x = TRUE, sort = FALSE)
  }

  res[, c("id.exposure","id.outcome","outcome","exposure","method","nsnp",
          "b","se","pval","pheno","n_ambig",
          "Q_ivw","Q_df_ivw","Q_p_ivw","Q_rucker","Q_df_rucker","Q_p_rucker",
          "egger_int","egger_int_p")]
}

res_list <- lapply(PHENOS, function(p) {
  r <- tryCatch(run_one(p), error = function(e) {
    message("ERROR ", p, ": ", conditionMessage(e)); NULL
  })
  message("done: ", p)
  r
})

long <- rbindlist(res_list, fill = TRUE)
if (nrow(long) == 0) stop("no results")
fwrite(long, file.path(OUT, "MR_long.csv"))

## ---- primary estimate: IVW with Cochran-Q-inflated SE --------------------
fe <- long[method == "Inverse variance weighted"]
fe[, phi_ivw := pmax(1, Q_ivw / Q_df_ivw)]
fe[is.na(phi_ivw) | is.nan(phi_ivw), phi_ivw := 1]
fe[, se_mre := se * sqrt(phi_ivw)]
fe[, p_mre := 2 * pnorm(-abs(b / se_mre))]

fe[, phi_rucker := pmax(1, Q_rucker / Q_df_rucker)]
fe[is.na(phi_rucker) | is.nan(phi_rucker), phi_rucker := 1]

prim <- fe[, .(id.exposure, id.outcome, outcome, exposure, pheno, nsnp,
               b, se = se_mre, pval = p_mre,
               Q_ivw, Q_df_ivw, Q_p_ivw, Q_rucker, Q_df_rucker, Q_p_rucker,
               phi_ivw, phi_rucker, se_fixed = se, egger_int, egger_int_p, n_ambig)]
prim[, primary_method := "IVW, Cochran-Q-inflated SE (df = L-1)"]
## Compatibility columns used by 06, 08d and 11; keep the same names as the
## archived MR_primary.csv.
prim[, `:=`(Q = Q_ivw, Q_df = Q_df_ivw, se_inflation = phi_ivw)]

## Single-instrument pairs are Wald ratios and have no Q; add them explicitly.
wald <- long[method == "Wald ratio"]
wald_add <- wald[!(paste(wald$id.exposure, wald$pheno) %in% paste(prim$id.exposure, prim$pheno))]
if (nrow(wald_add) > 0) {
  wald_add <- wald_add[, .(id.exposure, id.outcome, outcome, exposure, pheno, nsnp,
                           b, se, pval, Q_ivw = NA_real_, Q_df_ivw = NA_real_, Q_p_ivw = NA_real_,
                           Q_rucker = NA_real_, Q_df_rucker = NA_real_, Q_p_rucker = NA_real_,
                           phi_ivw = 1, se_fixed = se, egger_int = NA_real_, egger_int_p = NA_real_,
                           n_ambig, primary_method = "Wald ratio")]
  prim <- rbind(prim, wald_add, fill = TRUE)
}

prim[, p_fdr_global := p.adjust(pval, method = "BH")]
prim[, p_fdr_within := p.adjust(pval, method = "BH"), by = pheno]
prim[, `:=`(OR = exp(b), OR_lci = exp(b - 1.96 * se), OR_uci = exp(b + 1.96 * se))]
setorder(prim, pval)

## ---- Rücker-Q sensitivity ------------------------------------------------
prim_r <- copy(prim)
prim_r[, `:=`(se = se_fixed * sqrt(phi_rucker),
              pval = 2 * pnorm(-abs(b / (se_fixed * sqrt(phi_rucker)))),
              se_inflation = phi_rucker)]
prim_r[, p_fdr_global := p.adjust(pval, method = "BH")]
prim_r[, p_fdr_within := p.adjust(pval, method = "BH"), by = pheno]
prim_r[, `:=`(OR = exp(b), OR_lci = exp(b - 1.96 * se), OR_uci = exp(b + 1.96 * se))]
prim_r[, primary_method := "IVW, Rücker-Q-inflated SE (df = L-2)"]
setorder(prim_r, pval)
fwrite(prim_r, file.path(OUT, "MR_primary_rucker.csv"))

## phi_rucker is a sensitivity column, not part of the primary table.
prim[, phi_rucker := NULL]
fwrite(prim, file.path(OUT, "MR_primary.csv"))

cat("pairs:", nrow(prim),
    " nominal p<0.05:", sum(prim$pval < 0.05),
    " fdr<0.05:", sum(prim$p_fdr_global < 0.05), "\n")