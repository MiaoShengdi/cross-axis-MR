## 402b_build_primary_v12.R — rebuild primary tables from MR_long.csv (no re-scan)
suppressMessages({ library(data.table) })
root <- "E:/学弟的专刊投稿/cross_axis_MR"
OUT  <- file.path(root, "02_results/v12")

long <- fread(file.path(OUT, "MR_long.csv"))
cat("long rows:", nrow(long), "\n")

fe <- long[method == "Inverse variance weighted"]
fe[, phi_ivw := pmax(1, Q_ivw / Q_df_ivw)]
fe[is.na(phi_ivw) | is.nan(phi_ivw), phi_ivw := 1]
fe[, phi_rucker := pmax(1, Q_rucker / Q_df_rucker)]
fe[is.na(phi_rucker) | is.nan(phi_rucker), phi_rucker := 1]
fe[, `:=`(se_mre = se * sqrt(phi_ivw),
          se_mre_rucker = se * sqrt(phi_rucker))]
fe[, `:=`(p_mre = 2 * pnorm(-abs(b / se_mre)),
          p_mre_rucker = 2 * pnorm(-abs(b / se_mre_rucker)))]

prim <- fe[, .(id.exposure, id.outcome, outcome, exposure, pheno, nsnp,
               b, se = se_mre, pval = p_mre,
               Q_ivw, Q_df_ivw, Q_p_ivw, Q_rucker, Q_df_rucker, Q_p_rucker,
               phi_ivw, phi_rucker, se_fixed = se, egger_int, egger_int_p, n_ambig)]
prim[, primary_method := "IVW, Cochran-Q-inflated SE (df = L-1)"]

wald <- long[method == "Wald ratio"]
wald_add <- wald[!(paste(wald$id.exposure, wald$pheno) %in% paste(prim$id.exposure, prim$pheno))]
if (nrow(wald_add) > 0) {
  wald_add <- wald_add[, .(id.exposure, id.outcome, outcome, exposure, pheno, nsnp,
                           b, se, pval,
                           Q_ivw = NA_real_, Q_df_ivw = NA_real_, Q_p_ivw = NA_real_,
                           Q_rucker = NA_real_, Q_df_rucker = NA_real_, Q_p_rucker = NA_real_,
                           phi_ivw = 1, phi_rucker = 1, se_fixed = se,
                           egger_int = NA_real_, egger_int_p = NA_real_,
                           n_ambig, primary_method = "Wald ratio")]
  prim <- rbind(prim, wald_add, fill = TRUE)
}

prim[, p_fdr_global := p.adjust(pval, method = "BH")]
prim[, p_fdr_within := p.adjust(pval, method = "BH"), by = pheno]
prim[, `:=`(OR = exp(b), OR_lci = exp(b - 1.96 * se), OR_uci = exp(b + 1.96 * se))]
## 兼容旧脚本的列名：Q / Q_df 一律指主分析所用的 Cochran Q
prim[, `:=`(Q = Q_ivw, Q_df = Q_df_ivw)]
setorder(prim, pval)
fwrite(prim, file.path(OUT, "MR_primary.csv"))

prim_r <- copy(prim)
prim_r[, `:=`(se = se_fixed * sqrt(phi_rucker),
              pval = 2 * pnorm(-abs(b / (se_fixed * sqrt(phi_rucker)))))]
prim_r[, p_fdr_global := p.adjust(pval, method = "BH")]
prim_r[, p_fdr_within := p.adjust(pval, method = "BH"), by = pheno]
prim_r[, `:=`(OR = exp(b), OR_lci = exp(b - 1.96 * se), OR_uci = exp(b + 1.96 * se))]
prim_r[, primary_method := "IVW, Rücker-Q-inflated SE (df = L-2)"]
prim_r[, `:=`(Q = Q_rucker, Q_df = Q_df_rucker)]
setorder(prim_r, pval)
fwrite(prim_r, file.path(OUT, "MR_primary_rucker.csv"))

lambda <- function(p) median(qchisq(p, df = 1, lower.tail = FALSE)) / 0.4549

sink(file.path(OUT, "runinfo_v12.txt"))
cat("完成时间:", format(Sys.time()), "\n")
cat("long 行数:", nrow(long), " 主表行数:", nrow(prim), "\n\n")
for (nm in c("prim", "prim_r")) {
  d <- get(nm)
  cat("==", nm, "==\n")
  cat("P<0.05:", d[pval < 0.05, .N], " P<0.01:", d[pval < 0.01, .N],
      " P<0.001:", d[pval < 0.001, .N],
      " within-FDR:", d[p_fdr_within < 0.05, .N],
      " global-FDR:", d[p_fdr_global < 0.05, .N], "\n")
  cat("lambda GC:", round(lambda(d$pval), 4), "\n")
  cat("top:", paste(head(sprintf("%s|%s|OR=%.2f|P=%.2g", d$exposure, d$pheno, d$OR, d$pval), 5),
                    collapse = " ; "), "\n\n")
}
cat("重名条目核查 (unknowngenus, K11_IBD_STRICT):\n")
print(prim[exposure == "unknowngenus" & pheno == "K11_IBD_STRICT",
           .(id.exposure, nsnp, Q_ivw = round(Q_ivw, 3), Q_df_ivw,
             Q_rucker = round(Q_rucker, 3), pval = signif(pval, 3))])
sink()
cat(readLines(file.path(OUT, "runinfo_v12.txt")), sep = "\n")
