## ============================================================
## 410_coloc_bf_v12.R
## 四.4②：把 PP.H4 还原成 Bayes 因子，并核对 p12 网格是否被误读
## 输出 02_results/v12/Table7b_coloc_BF.csv
##      02_results/v12/410_coloc_bf_summary.txt
## ============================================================
suppressMessages({library(data.table); library(coloc)})
root <- "E:/学弟的专刊投稿/cross_axis_MR"
REG  <- "E:/eqtlcat_tmp/regions"
NSAMP <- c(colon = 368, skin = 605, brainDLPFC = 175, liver = 208)
NS <- data.table(pheno = c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC",
                           "L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS",
                           "F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE","NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY"),
                 ncase = c(13268,10960,7220,2489,5130,31245,12760,7912,13990,4617,3232,59333,56552,26894,3504,5545,82878,31499),
                 nctrl = c(394725,489388,492160,497622,478189,432874,482181,482181,482901,476404,476404,434831,362304,374605,496844,494803,403489,468693))
axis_of <- function(p) {
  if (p %in% c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC")) return("Gut")
  if (grepl("^L12_", p)) return("Skin")
  if (p %in% c("F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE")) return("Brain")
  "Metabolic-liver"
}
tissue_of <- c(Gut = "colon", Skin = "skin", Brain = "brainDLPFC", `Metabolic-liver` = "liver")

co <- fread(file.path(root, "02_results/Table4_coloc.csv"))
hits <- co[PP.H4 > 0.5]
windows <- fread(file.path(root, "04_regions/windows.csv"))
rf <- list.files(REG, pattern = "\\.tsv$", full.names = TRUE)
reg_idx <- rbindlist(lapply(rf, function(f) {
  p <- strsplit(sub("\\.tsv$", "", basename(f)), "_", fixed = TRUE)[[1]]; n <- length(p)
  data.table(file = f, tissue = paste(p[1:(n - 3)], collapse = "_"), chrom = sub("^chr", "", p[n - 2]),
             start = as.numeric(p[n - 1]), end = as.numeric(p[n]))
}))

build <- function(ph, ts, gene, w, win_kb) {
  idx <- reg_idx[tissue == ts & chrom == as.character(w$chrom) & start <= w$pos & end >= w$pos]
  if (!nrow(idx)) return(NULL)
  q <- fread(idx$file[1]); setnames(q, gsub("\r", "", names(q)))
  q <- q[molecular_trait_id == gene & abs(position - w$pos) <= win_kb * 1000]
  g <- fread(file.path(root, "04_regions", paste0(ph, ".csv")))
  g <- g[!is.na(beta) & !is.na(sebeta) & sebeta > 0]
  m <- merge(q[, .(pos = position, ea_q = alt, oa_q = ref, beta_q = beta, se_q = se, maf_q = maf, snp = variant)],
             g[, .(pos = pos, ea_g = alt, oa_g = ref, beta_g = beta, se_g = sebeta, maf_g = af_alt)], by = "pos")
  m <- m[(ea_q == ea_g & oa_q == oa_g) | (ea_q == oa_g & oa_q == ea_g)]
  if (!nrow(m)) return(NULL)
  m[, swap := ea_q == oa_g & oa_q == ea_g]; m[swap == TRUE, beta_g := -beta_g]
  m <- m[!duplicated(snp)]
  if (nrow(m) < 50) return(NULL)
  ns <- NS[pheno == ph]
  d1 <- list(snp = m$snp, beta = m$beta_q, varbeta = m$se_q^2,
             MAF = pmin(m$maf_q, 1 - m$maf_q), type = "quant", N = NSAMP[[ts]], sdY = 1)
  d2 <- list(snp = m$snp, beta = m$beta_g, varbeta = m$se_g^2,
             MAF = pmin(m$maf_g, 1 - m$maf_g), type = "cc",
             s = ns$ncase / (ns$ncase + ns$nctrl), N = ns$ncase + ns$nctrl)
  list(d1 = d1, d2 = d2, n = nrow(m))
}

P1 <- P2 <- 1e-4          # coloc.abf 默认的 p1 / p2
out <- list()
for (i in seq_len(nrow(hits))) {
  ex <- hits$exposure[i]; ph <- hits$pheno[i]; gene <- hits$gene[i]
  ts <- tissue_of[axis_of(ph)]
  w <- windows[exposure == ex & pheno == ph][1]
  if (!is.finite(w$pos)) next
  b <- build(ph, ts, gene, w, 500); if (is.null(b)) next
  for (p12 in c(1e-6, 1e-5, 1e-4, 1e-3)) {
    r <- tryCatch(suppressMessages(coloc.abf(b$d1, b$d2, p12 = p12)), error = function(e) NULL)
    if (is.null(r)) next
    s <- r$summary
    pp3 <- s[["PP.H3.abf"]]; pp4 <- s[["PP.H4.abf"]]
    out[[length(out) + 1]] <- data.table(
      exposure = ex, pheno = ph, axis = axis_of(ph), tissue = ts, gene = gene, nsnps = b$n,
      p12 = p12, PP.H0 = s[["PP.H0.abf"]], PP.H1 = s[["PP.H1.abf"]],
      PP.H2 = s[["PP.H2.abf"]], PP.H3 = pp3, PP.H4 = pp4,
      prior_odds_H4_H3 = p12 / (P1 * P2),
      BF43 = (pp4 / pp3) / (p12 / (P1 * P2)))
  }
  cat("done", ex, ph, gene, "\n")
}
res <- rbindlist(out, fill = TRUE)
fwrite(res, file.path(root, "02_results/v12/Table7b_coloc_BF.csv"))

sink(file.path(root, "02_results/v12/410_coloc_bf_summary.txt"))
cat("=== 共定位：PP 与 Bayes 因子（p1 = p2 = 1e-4）===\n\n")
cat("每个位点在默认先验 p12 = 1e-5 下的结果：\n")
print(res[p12 == 1e-5, .(exposure, pheno, gene, nsnps,
                         PP.H2 = round(PP.H2, 3), PP.H3 = round(PP.H3, 3),
                         PP.H4 = round(PP.H4, 3), BF43 = signif(BF43, 3))])
cat("\n同一批位点在 p12 = 1e-4（原稿口径）下：\n")
print(res[p12 == 1e-4, .(exposure, pheno, gene, PP.H4 = round(PP.H4, 3),
                         BF43 = signif(BF43, 3))])
cat("\n各档先验的支持计数（PP.H4 > 0.5 / BF43 > 3）：\n")
print(res[, .(n = .N, n_PP4_gt05 = sum(PP.H4 > 0.5), n_BF43_gt3 = sum(BF43 > 3)),
          by = p12][order(p12)])
cat("\n结论：BF43 = (PP.H4/PP.H3) / 先验几率；若 BF43 < 1，说明数据本身偏向“两个独立信号”，\n")
cat("      在高 p12 下看到的 PP.H4 主要由先验决定。\n")
sink()
cat(readLines(file.path(root, "02_results/v12/410_coloc_bf_summary.txt")), sep = "\n")
