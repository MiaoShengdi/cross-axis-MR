###############################################################################
## 20_coloc_sensitivity.R —— 共定位的敏感性（审稿人必问）
##  1) 先验 p12 网格：1e-6 / 1e-5 / 1e-4 / 1e-3
##  2) 去掉 top SNP 后重算（检验是否靠单点撑起来）
##  3) 窗口 ±250 kb vs ±500 kb
## 输出 02_results/Table7_coloc_sensitivity.csv
###############################################################################
suppressMessages({library(data.table); library(coloc)})
root <- "E:/学弟的专刊投稿/cross_axis_MR"; REG <- "E:/eqtlcat_tmp/regions"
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

build <- function(ex, ph, ts, gene, w, win_kb, drop_top = FALSE) {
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
  if (drop_top) {
    top <- m[which.min(abs(beta_q) / se_q * -1)]
    top <- m[which.max((beta_q / se_q)^2)]
    m <- m[snp != top$snp]
  }
  if (nrow(m) < 50) return(NULL)
  ns <- NS[pheno == ph]
  d1 <- list(snp = m$snp, beta = m$beta_q, varbeta = m$se_q^2,
             MAF = pmin(m$maf_q, 1 - m$maf_q), type = "quant", N = NSAMP[[ts]], sdY = 1)
  d2 <- list(snp = m$snp, beta = m$beta_g, varbeta = m$se_g^2,
             MAF = pmin(m$maf_g, 1 - m$maf_g), type = "cc",
             s = ns$ncase / (ns$ncase + ns$nctrl), N = ns$ncase + ns$nctrl)
  list(d1 = d1, d2 = d2, n = nrow(m))
}

out <- list()
for (i in seq_len(nrow(hits))) {
  ex <- hits$exposure[i]; ph <- hits$pheno[i]; gene <- hits$gene[i]
  ts <- tissue_of[axis_of(ph)]
  w <- windows[exposure == ex & pheno == ph][1]
  if (!is.finite(w$pos)) next
  b <- build(ex, ph, ts, gene, w, 500)
  if (is.null(b)) next
  for (p12 in c(1e-6, 1e-5, 1e-4, 1e-3)) {
    r <- tryCatch(suppressMessages(coloc.abf(b$d1, b$d2, p12 = p12)), error = function(e) NULL)
    out[[length(out) + 1]] <- data.table(exposure = ex, pheno = ph, tissue = ts, gene = gene,
      scenario = paste0("p12=", p12), nsnps = b$n,
      PP.H3 = if (is.null(r)) NA else r$summary[["PP.H3.abf"]],
      PP.H4 = if (is.null(r)) NA else r$summary[["PP.H4.abf"]])
  }
  ## 去 top SNP
  b2 <- build(ex, ph, ts, gene, w, 500, drop_top = TRUE)
  if (!is.null(b2)) {
    r <- tryCatch(suppressMessages(coloc.abf(b2$d1, b2$d2, p12 = 1e-4)), error = function(e) NULL)
    out[[length(out) + 1]] <- data.table(exposure = ex, pheno = ph, tissue = ts, gene = gene,
      scenario = "drop_top_snp", nsnps = b2$n,
      PP.H3 = if (is.null(r)) NA else r$summary[["PP.H3.abf"]],
      PP.H4 = if (is.null(r)) NA else r$summary[["PP.H4.abf"]])
  }
  ## 窄窗口
  b3 <- build(ex, ph, ts, gene, w, 250)
  if (!is.null(b3)) {
    r <- tryCatch(suppressMessages(coloc.abf(b3$d1, b3$d2, p12 = 1e-4)), error = function(e) NULL)
    out[[length(out) + 1]] <- data.table(exposure = ex, pheno = ph, tissue = ts, gene = gene,
      scenario = "window_250kb", nsnps = b3$n,
      PP.H3 = if (is.null(r)) NA else r$summary[["PP.H3.abf"]],
      PP.H4 = if (is.null(r)) NA else r$summary[["PP.H4.abf"]])
  }
  cat("done", ex, ph, gene, "\n")
}
res <- rbindlist(out, fill = TRUE)
res[, `:=`(PP.H3 = round(PP.H3, 3), PP.H4 = round(PP.H4, 3))]
fwrite(res, file.path(root, "02_results/Table7_coloc_sensitivity.csv"))
cat("\n== 每个 hit 的 PP.H4 在不同设定下 ==\n")
print(dcast(res, exposure + pheno + gene ~ scenario, value.var = "PP.H4"))
