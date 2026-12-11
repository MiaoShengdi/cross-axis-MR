## ============================================================
## 407_replication_v12.R
## 三.1 下游：候选表按 id.exposure 重建（24 对），同轴近重复表型的内部一致性
## 输出 03_figures/Table1_candidate_pairs_v12.csv
##      02_results/Table10_replication.csv（覆盖为 v12 版）
##      02_results/v12/407_replication_summary.txt
## ============================================================
suppressMessages(library(data.table))
root <- "E:/学弟的专刊投稿/cross_axis_MR"
prim <- fread(file.path(root, "02_results/MR_primary.csv"))

AXIS <- list(
  Gut = c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC"),
  Skin = c("L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS"),
  Brain = c("F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE"),
  `Metabolic-liver` = c("NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY"))
ax_dt <- rbindlist(lapply(names(AXIS), function(a) data.table(pheno = AXIS[[a]], axis = a)))
prim <- merge(prim, ax_dt, by = "pheno", all.x = TRUE)

cand <- prim[pval < 0.01]
setorder(cand, pval)
fwrite(cand, file.path(root, "03_figures/Table1_candidate_pairs_v12.csv"))

rows <- list()
for (i in seq_len(nrow(cand))) {
  id <- cand$id.exposure[i]; ph <- cand$pheno[i]; ax <- cand$axis[i]
  others <- setdiff(AXIS[[ax]], ph)
  sub <- prim[id.exposure == id & pheno %in% others]   # key by id, not name
  if (!nrow(sub)) next
  same_dir <- sign(sub$b) == sign(cand$b[i])
  rows[[length(rows) + 1]] <- data.table(
    id.exposure = id, exposure = cand$exposure[i], pheno = ph, axis = ax,
    OR_primary = cand$OR[i], p_primary = cand$pval[i], n_tested = nrow(sub),
    n_same_dir = sum(same_dir, na.rm = TRUE),
    n_same_dir_sig = sum(same_dir & sub$pval < 0.05, na.rm = TRUE),
    min_p_other = suppressWarnings(min(sub$pval, na.rm = TRUE)),
    replica_rate = sum(same_dir, na.rm = TRUE) / nrow(sub),
    other_phenos = paste(sub$pheno, collapse = ";"))
}
rep <- rbindlist(rows)
fwrite(rep, file.path(root, "02_results/Table10_replication.csv"))

sink(file.path(root, "02_results/v12/407_replication_summary.txt"))
cat("=== v12 候选对（", nrow(cand), " 对）同轴近重复表型的一致性 ===\n\n")
cat("可检验候选:", nrow(rep), "\n")
cat("方向一致率中位:", round(median(rep$replica_rate), 3),
    " 均值:", round(mean(rep$replica_rate), 3), "\n")
cat("至少 1 个同轴其他表型同向且 P<0.05 的候选:",
    sum(rep$n_same_dir_sig >= 1), "/", nrow(rep), "\n")
cat("89% 以上的候选（≥8/9）方向一致:",
    sum(rep$replica_rate >= 0.89), "\n\n")
print(rep[order(-n_same_dir_sig, -replica_rate),
          .(exposure, pheno, axis, n_tested, n_same_dir, n_same_dir_sig,
            replica_rate = round(replica_rate, 2), min_p_other = signif(min_p_other, 2))])
cat("\n按轴汇总:\n")
print(rep[, .(n = .N, mean_rate = round(mean(replica_rate), 3),
              n_with_sig = sum(n_same_dir_sig >= 1)), by = axis])
cat("\n重名条目核对（unknowngenus 各 id 的 Q_ivw）:\n")
print(prim[exposure == "unknowngenus" & pheno == "K11_IBD_STRICT",
           .(id.exposure, nsnp, Q_ivw = round(Q, 3), Q_df, pval = signif(pval, 3))])
sink()
cat(readLines(file.path(root, "02_results/v12/407_replication_summary.txt")), sep = "\n")
