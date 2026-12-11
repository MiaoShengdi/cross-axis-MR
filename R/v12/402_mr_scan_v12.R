## ============================================================
## 402_mr_scan_v12.R  — v12 主扫描（修正版）
## ------------------------------------------------------------
## 相对 03_mr_scan.R 的两处修改（第二轮审稿 三.1 + 四.1）：
##   1. 异质性与多效性结果按 id.exposure + pheno 连接，不再按分类单元名称
##      match()。原写法对 15 个重名条目（12 unknowngenus + 3 unknownfamily）
##      全部套用第一个条目的 Q，影响 270 行。
##   2. 主分析 SE 膨胀改用 IVW 自身残差的 Cochran Q /(L-1)（mr_heterogeneity
##      的 "Inverse variance weighted" 行），不再用 MR-Egger 的 Rücker Q。
##      Rücker Q 版本另存为敏感性结果。
## 输入 00_exposure/exposure_clean.csv
##      01_outcome_filtered/<pheno>.csv
## 输出 02_results/v12/MR_long.csv
##      02_results/v12/MR_primary.csv          Cochran Q 膨胀（主分析）
##      02_results/v12/MR_primary_rucker.csv   Rücker Q 膨胀（敏感性）
##      02_results/v12/runinfo_v12.txt
## ============================================================

suppressMessages({
  library(data.table); library(TwoSampleMR); library(future); library(future.apply)
})
options(stringsAsFactors = FALSE)

root <- "E:/学弟的专刊投稿/cross_axis_MR"
OUT  <- file.path(root, "02_results/v12")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
N_WORKER <- 6

ex <- fread(file.path(root, "00_exposure/exposure_clean.csv"))
ex[, `:=`(chr.exposure = NULL, pos.exposure = NULL, rank = NULL)]
exposure_dat <- as.data.frame(ex)

pheno <- c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC",
           "L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS",
           "F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE",
           "NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY")

methods <- c("mr_ivw", "mr_ivw_mre", "mr_weighted_median", "mr_egger_regression")

hush <- function(code) {
  con <- file(nullfile(), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  force(code)
}

## 从 mr_heterogeneity 结果里按方法取一列，并按 id.exposure 连接
pick_het <- function(het, method_label, value_cols) {
  if (is.null(het) || nrow(het) == 0) return(NULL)
  h <- as.data.table(het)[method == method_label]
  if (nrow(h) == 0) return(NULL)
  h <- unique(h, by = "id.exposure")
  h[, ..value_cols]
}

run_one <- function(ph) {
  f <- file.path(root, "01_outcome_filtered", paste0(ph, ".csv"))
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

  ## ---- 关键修正：按 id.exposure 连接，不用名称 match ----
  q_ivw <- pick_het(het, "Inverse variance weighted",
                    c("id.exposure", "Q", "Q_df", "Q_pval"))
  setnames(q_ivw, c("Q", "Q_df", "Q_pval"),
           c("Q_ivw", "Q_df_ivw", "Q_p_ivw"))
  q_egg <- pick_het(het, "MR Egger",
                    c("id.exposure", "Q", "Q_df", "Q_pval"))
  setnames(q_egg, c("Q", "Q_df", "Q_pval"),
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

plan(multisession, workers = N_WORKER)
t0 <- Sys.time()
res_list <- future_lapply(pheno, function(p) {
  r <- tryCatch(run_one(p), error = function(e) { message("ERROR ", p, ": ", conditionMessage(e)); NULL })
  message("done: ", p)
  r
}, future.seed = TRUE)
plan(sequential)
elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)

long <- rbindlist(res_list, fill = TRUE)
if (nrow(long) == 0) stop("没有任何结果")
fwrite(long, file.path(OUT, "MR_long.csv"))

## ---------------- 主结果 ----------------
fe <- long[method == "Inverse variance weighted"]
fe[, phi_ivw := pmax(1, Q_ivw / Q_df_ivw)]
fe[is.na(phi_ivw) | is.nan(phi_ivw), phi_ivw := 1]
fe[, se_mre := se * sqrt(phi_ivw)]
fe[, p_mre  := 2 * pnorm(-abs(b / se_mre))]

fe[, phi_rucker := pmax(1, Q_rucker / Q_df_rucker)]
fe[is.na(phi_rucker) | is.nan(phi_rucker), phi_rucker := 1]
fe[, se_mre_rucker := se * sqrt(phi_rucker)]
fe[, p_mre_rucker  := 2 * pnorm(-abs(b / se_mre_rucker))]

prim <- fe[, .(id.exposure, id.outcome, outcome, exposure, pheno, nsnp,
               b, se = se_mre, pval = p_mre,
               Q_ivw, Q_df_ivw, Q_p_ivw, Q_rucker, Q_df_rucker, Q_p_rucker,
               phi_ivw, se_fixed = se, egger_int, egger_int_p, n_ambig)]
prim[, primary_method := "IVW, Cochran-Q-inflated SE (df = L-1)"]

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
fwrite(prim, file.path(OUT, "MR_primary.csv"))

## ---------------- Rücker Q 敏感性表 ----------------
prim_r <- copy(prim)
prim_r[, `:=`(se = se_fixed * sqrt(phi_rucker),
              pval = 2 * pnorm(-abs(b / (se_fixed * sqrt(phi_rucker)))))]
prim_r[, p_fdr_global := p.adjust(pval, method = "BH")]
prim_r[, p_fdr_within := p.adjust(pval, method = "BH"), by = pheno]
prim_r[, `:=`(OR = exp(b), OR_lci = exp(b - 1.96 * se), OR_uci = exp(b + 1.96 * se))]
prim_r[, primary_method := "IVW, Rücker-Q-inflated SE (df = L-2)"]
setorder(prim_r, pval)
fwrite(prim_r, file.path(OUT, "MR_primary_rucker.csv"))

lambda <- function(p) median(qchisq(p, df = 1, lower.tail = FALSE)) / 0.4549

sink(file.path(OUT, "runinfo_v12.txt"))
cat("完成时间:", format(Sys.time()), "\n")
cat("总用时(分钟):", elapsed, " worker:", N_WORKER, "\n")
cat("long 行数:", nrow(long), " 主表行数:", nrow(prim), "\n\n")
for (nm in c("prim", "prim_r")) {
  d <- get(nm)
  cat("==", nm, "==\n")
  cat("P<0.05:", d[pval < 0.05, .N],
      " P<0.01:", d[pval < 0.01, .N],
      " P<0.001:", d[pval < 0.001, .N],
      " within-FDR<0.05:", d[p_fdr_within < 0.05, .N],
      " global-FDR<0.05:", d[p_fdr_global < 0.05, .N], "\n")
  cat("lambda GC:", round(lambda(d$pval), 4), "\n\n")
}
cat("重名条目核查（unknowngenus, K11_IBD_STRICT）:\n")
print(prim[exposure == "unknowngenus" & pheno == "K11_IBD_STRICT",
           .(id.exposure, nsnp, Q_ivw = round(Q_ivw, 3), Q_df_ivw,
             Q_rucker = round(Q_rucker, 3), Q_df_rucker, pval = signif(pval, 3))])
cat("\n结局内 FDR<0.05 条目:\n")
print(prim[p_fdr_within < 0.05,
           .(exposure, pheno, nsnp, OR = round(OR, 3), pval = signif(pval, 3),
             fdr = signif(p_fdr_within, 3))][order(pval)])
sink()

cat("v12 主扫描完成，用时", elapsed, "分钟；主表", nrow(prim), "行\n")
