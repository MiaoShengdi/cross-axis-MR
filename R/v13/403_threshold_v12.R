## 403_threshold_v12.R — threshold ladder re-keyed by id.exposure (fixes name pooling)
suppressMessages(library(data.table))
root <- "E:/学弟的专刊投稿/cross_axis_MR"; res <- file.path(root, "02_results")
pal <- function(a, b) paste0(toupper(a), toupper(b)) %in% c("AT", "TA", "CG", "GC")

phenos <- c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC",
            "L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS",
            "F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE",
            "NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY")
OUT <- list(); for (p in phenos) {
  f <- file.path(root, "01_outcome_filtered", paste0(p, ".csv")); if (!file.exists(f)) next
  d <- fread(f)
  OUT[[p]] <- d[, .(SNP, byv = as.numeric(beta), sy = as.numeric(se),
                    ea_o = effect_allele, oa_o = other_allele)]
}
ex <- fread(file.path(root, "00_exposure/exposure_clean.csv"))

ivw <- function(m) {
  m <- m[bx != 0 & !is.na(byv) & !is.na(sy)]
  if (nrow(m) < 1) return(NULL)
  b <- m$byv / m$bx
  s <- sqrt(m$sy^2 / m$bx^2 + m$byv^2 * m$sx^2 / m$bx^4)
  w <- 1 / s^2; est <- sum(w * b) / sum(w); se <- sqrt(1 / sum(w))
  list(k = length(b), b = est, se = se, p = 2 * pnorm(-abs(est / se)), OR = exp(est))
}

run_one <- function(id, tx, ph, thr) {
  x <- ex[id.exposure == id & pval.exposure < thr]     # key by id, not name
  o <- OUT[[ph]]; if (is.null(o) || nrow(x) == 0) return(NULL)
  m <- merge(x[, .(SNP, ea = effect_allele.exposure, oa = other_allele.exposure,
                   bx = beta.exposure, sx = se.exposure)],
             o, by = "SNP")
  if (nrow(m) == 0) return(NULL)
  m[, flip := fifelse(toupper(ea) == toupper(ea_o) & toupper(oa) == toupper(oa_o), 1L,
               fifelse(toupper(ea) == toupper(oa_o) & toupper(oa) == toupper(ea_o), -1L, NA_integer_))]
  m <- m[!is.na(flip)]; m[, byv := byv * flip]
  ## drop palindromic with intermediate frequency is not possible without EAF; keep as is
  r <- ivw(m)
  if (is.null(r)) return(data.table(id.exposure = id, taxon = tx, pheno = ph, threshold = thr,
                                    nsnp = 0L, OR = NA_real_, p = NA_real_))
  data.table(id.exposure = id, taxon = tx, pheno = ph, threshold = thr,
             nsnp = r$k, OR = r$OR, p = r$p)
}

prim <- fread(file.path(res, "MR_primary.csv"))
cand <- unique(prim[pval < 0.01, .(id.exposure, exposure, pheno)])
ctrl <- prim[exposure %in% c("Akkermansia","Bifidobacterium","Escherichia.Shigella") &
               pheno %in% c("T2D","E4_OBESITY","K11_IBD_STRICT"),
             .(id.exposure, exposure, pheno)]
ctrl <- unique(ctrl[, .SD[1], by = .(exposure, pheno)])
pairs <- unique(rbind(cand, ctrl, use.names = TRUE))
pairs[, role := fifelse(exposure %in% c("Akkermansia","Bifidobacterium","Escherichia.Shigella") &
                          !paste(id.exposure, pheno) %in% paste(cand$id.exposure, cand$pheno),
                        "positive control", "nominal pair")]
thr <- c(1e-4, 1e-5, 1e-6, 5e-8)

out <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
  rbindlist(lapply(thr, function(t)
    run_one(pairs$id.exposure[i], pairs$exposure[i], pairs$pheno[i], t)))
}), fill = TRUE)
out <- merge(out, pairs[, .(id.exposure, pheno, role)], by = c("id.exposure", "pheno"))
fwrite(out, file.path(res, "Table23_threshold_sensitivity_long.csv"))

## 汇总：每个阈值下的方向与显著性
sm <- out[!is.na(p), .(n = .N,
                       n_p05 = sum(p < 0.05),
                       n_p01 = sum(p < 0.01),
                       median_nsnp = as.numeric(median(nsnp)),
                       OR_range = paste0(round(min(OR), 2), "-", round(max(OR), 2))),
          by = .(role, threshold)][order(role, -threshold)]
fwrite(sm, file.path(res, "Table23_threshold_sensitivity.csv"))

sink(file.path(res, "41_threshold_summary.txt"))
cat("阈值梯次（按 id.exposure 选工具，不再按名称合并）\n")
print(sm)
cat("\n名义配对在 5e-8 下的方向一致性:\n")
w <- dcast(out[role == "nominal pair"], id.exposure + taxon + pheno ~ threshold, value.var = "OR")
cat("可估计对数:", nrow(w), "\n")
if (all(c("1e-04","5e-08") %in% names(w))) {
  ok <- w[!is.na(`1e-04`) & !is.na(`5e-08`)]
  cat("两档均可估计:", nrow(ok), " 方向一致:", sum(sign(log(ok$`1e-04`)) == sign(log(ok$`5e-08`))), "\n")
}
sink()
cat(readLines(file.path(res, "41_threshold_summary.txt")), sep = "\n")
