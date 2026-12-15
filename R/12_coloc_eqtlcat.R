###############################################################################
## 12_coloc_eqtlcat.R —— 候选位点的 eQTL × 疾病 共定位（coloc.abf, 单因果变异假设）
## 数据：eQTL Catalogue GTEx v8 全 cis 汇总统计（每组织 .all.tsv.gz，含所有检验过的 SNP-基因对）
##       Colon_Transverse QTD000231 | Skin QTD000316 | Brain DLPFC QTD000176 | Liver QTD000266
## 暴露侧：04_regions/<pheno>.csv（FinnGen R12 位点 ±1 Mb 全统计量）
## 说明：coloc.abf 不需要 LD 矩阵；两组数据独立样本，p12 取 1e-4（候选位点先验）
##       分析窗口为 lead SNP ±500 kb；04_regions 的 ±1 Mb 文件只是候选池，
##       进入 coloc 的变异由 WIN_KB 再截断。
##
## 归档说明：这是生成 Table S11（coloc_results.csv）的原始脚本，保留作溯源。
## 它需要 GTEx v8 eQTL 全 cis 文件（EQTL_DIR）与 FinnGen 位点文件（04_regions/），
## 这些原始文件体积过大，不随仓库分发，获取方式见 data/README.md。
## 05_coloc.R 是简化复现脚本，只针对 nominal pairs，不保证逐行复现 Table S11。
###############################################################################
suppressMessages({library(data.table); library(coloc)})

root  <- Sys.getenv("CROSS_AXIS_ROOT", getwd())
res   <- file.path(root, "02_results")
reg   <- file.path(root, "04_regions")
edir  <- Sys.getenv("EQTL_DIR", file.path(root, "eqtlcat_tmp"))
out_csv <- file.path(res, "coloc_results_archived.csv")

axis_of <- function(p) {
  if (p %in% c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC")) return("Gut")
  if (grepl("^L12_", p)) return("Skin")
  if (p %in% c("F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE")) return("Brain")
  "Metabolic-liver"
}
tissue_of <- c(Gut = "colon", Skin = "skin", Brain = "brainDLPFC", `Metabolic-liver` = "liver")
tissue_n  <- c(colon = 368, skin = 605, brainDLPFC = 175, liver = 208)   # GTEx v8 样本量

win <- fread(file.path(reg, "windows.csv"))
win[, axis := vapply(pheno, axis_of, character(1))]

## ---- 流式读取 gz 中的目标区域 --------------------------------------------
read_windows <- function(gz, win_sub, chunk = 1e6) {
  if (!file.exists(gz)) return(NULL)
  con <- gzfile(gz, "rt"); on.exit(close(con))
  hdr <- readLines(con, n = 1); cols <- strsplit(hdr, "\t", fixed = TRUE)[[1]]
  need <- c("chromosome","position","molecular_trait_id","ref","alt","maf","pvalue","beta","se")
  if (!all(need %in% cols)) { cat("!! 列名不符:", paste(head(cols, 20), collapse = ","), "\n"); return(NULL) }
  sel <- match(need, cols)
  chroms <- unique(as.character(win_sub$chrom))
  acc <- vector("list", 64L); k <- 0L
  repeat {
    ln <- readLines(con, n = chunk)
    if (!length(ln)) break
    dt <- tryCatch(suppressWarnings(fread(text = ln, sep = "\t", header = FALSE, select = sel,
                                          colClasses = list(character = 1:5), showProgress = FALSE)),
                   error = function(e) NULL)
    if (is.null(dt) || !nrow(dt)) next
    setnames(dt, need)
    dt[, af := maf]
    dt[, chromosome := sub("^chr", "", as.character(chromosome))]
    dt <- dt[chromosome %in% chroms]
    if (!nrow(dt)) next
    dt[, position := as.integer(position)]
    keep <- dt[, rep(FALSE, .N)]
    for (i in seq_len(nrow(win_sub))) {
      keep <- keep | (dt$chromosome == as.character(win_sub$chrom[i]) &
                        dt$position >= win_sub$start[i] & dt$position <= win_sub$end[i])
    }
    dt <- dt[keep]
    if (nrow(dt)) { k <- k + 1L; acc[[k]] <- dt }
  }
  if (!k) return(NULL)
  rbindlist(acc[seq_len(k)])
}

## ---- 单个位点 × 基因的 coloc ---------------------------------------------
run_coloc <- function(e, f, n_eqtl, n_case, n_ctrl) {
  m <- merge(e[, .(chromosome, position, ref, alt, af, pvalue, beta, se)],
             f[, .(chrom, pos, ref2 = ref, alt2 = alt, pval2 = pval, beta2 = beta, se2 = sebeta, af2 = af_alt)],
             by.x = c("chromosome","position"), by.y = c("chrom","pos"))
  if (nrow(m) < 50) return(NULL)
  same <- m$ref == m$ref2 & m$alt == m$alt2
  flip <- m$ref == m$alt2 & m$alt == m$ref2
  m <- m[same | flip]
  m <- m[!duplicated(paste(m$chromosome, m$position))]   # one row per variant
  if (nrow(m) < 50) return(NULL)
  m[, b2 := ifelse(ref == alt2 & alt == ref2, -beta2, beta2)]
  m <- m[!is.na(beta) & !is.na(se) & !is.na(b2) & !is.na(se2) & se > 0 & se2 > 0]
  if (nrow(m) < 50) return(NULL)
  maf <- pmin(m$af, 1 - m$af)
  d1 <- list(beta = m$beta, varbeta = m$se^2, snp = paste(m$chromosome, m$position, sep = ":"),
             position = m$position, type = "quant", N = n_eqtl, MAF = maf, sdY = 1)
  d2 <- list(beta = m$b2, varbeta = m$se2^2, snp = d1$snp, position = m$position,
             type = "cc", N = n_case + n_ctrl, s = n_case / (n_case + n_ctrl))
  r <- tryCatch(suppressMessages(coloc.abf(d1, d2, p12 = 1e-4)), error = function(e) NULL)
  if (is.null(r)) return(NULL)
  s <- r$summary
  data.table(nsnps = as.integer(s["nsnps"]), PP.H0 = s[["PP.H0.abf"]], PP.H1 = s[["PP.H1.abf"]],
             PP.H2 = s[["PP.H2.abf"]], PP.H3 = s[["PP.H3.abf"]], PP.H4 = s[["PP.H4.abf"]],
             top_snp = r$results$snp[which.max(r$results$SNP.PP.H4)])
}

## ---- 主循环 ---------------------------------------------------------------
ncase <- c(K11_IBS = 13268, K11_IBD_STRICT = 10960, K11_UC_STRICT2 = 7220, K11_CD_STRICT2 = 2489,
           K11_COELIAC = 5130, L12_ATOPIC = 31245, L12_PSORIASIS = 12760, L12_PSORI_VULG = 7912,
           L12_URTICARIA = 13990, L12_ACNE = 4617, L12_ROSACEANAS = 3232, F5_DEPRESSIO = 59333,
           KRA_PSY_ANXIETY_EXMORE = 56552, G6_MIGRAINE = 26894, NAFLD = 3504, CIRRHOSIS_BROAD = 5545,
           T2D = 82878, E4_OBESITY = 31499)
nctrl <- c(K11_IBS = 394725, K11_IBD_STRICT = 489388, K11_UC_STRICT2 = 492160, K11_CD_STRICT2 = 497622,
           K11_COELIAC = 478189, L12_ATOPIC = 432874, L12_PSORIASIS = 482181, L12_PSORI_VULG = 482181,
           L12_URTICARIA = 482901, L12_ACNE = 476404, L12_ROSACEANAS = 476404, F5_DEPRESSIO = 434831,
           KRA_PSY_ANXIETY_EXMORE = 362304, G6_MIGRAINE = 374605, NAFLD = 496844,
           CIRRHOSIS_BROAD = 494803, T2D = 403489, E4_OBESITY = 468693)
ans <- list()
WIN_KB <- 500
for (ts in unique(tissue_of)) {
  gz <- file.path(edir, paste0(ts, ".all.tsv.gz"))
  if (!file.exists(gz)) { cat("缺失组织文件:", ts, "\n"); next }
  ws <- win[axis == names(tissue_of)[tissue_of == ts]]
  if (!nrow(ws)) next
  cat(sprintf("[%s] 读取 %d 个位点 ...\n", ts, nrow(ws)))
  e_all <- read_windows(gz, ws)
  if (is.null(e_all)) { cat("  无数据\n"); next }
  e_all[, gene := molecular_trait_id]
  for (i in seq_len(nrow(ws))) {
    w <- ws[i]
    f <- tryCatch(fread(file.path(reg, paste0(w$pheno, ".csv"))), error = function(e) NULL)
    if (is.null(f)) next
    f <- f[chrom == w$chrom & abs(pos - w$pos) <= WIN_KB * 1000]
    if (!nrow(f)) next
    ee <- e_all[chromosome == as.character(w$chrom) &
                  abs(position - w$pos) <= WIN_KB * 1000]
    if (!nrow(ee)) next
    ncase_i <- if (w$pheno %in% names(ncase)) ncase[[w$pheno]] else 1
    nctrl_i <- if (w$pheno %in% names(nctrl)) nctrl[[w$pheno]] else 1
    genes <- ee[, .(pmin = min(pvalue)), by = gene][pmin < 1e-5, gene]
    if (!length(genes)) next
    for (g in genes) {
      r <- run_coloc(ee[gene == g], f, tissue_n[[ts]], ncase_i, nctrl_i)
      if (is.null(r)) next
      ans[[length(ans) + 1L]] <- cbind(
        data.table(pheno = w$pheno, exposure = w$exposure, axis = w$axis, tissue = ts,
                   gene = g, lead_snp = w$lead_snp, locus_pos = w$pos), r)
    }
  }
  rm(e_all); gc()
}

if (!length(ans)) { cat("没有可运行的 coloc 组合\n"); quit(save = "no") }
out <- rbindlist(ans, fill = TRUE)
out <- out[order(-PP.H4)]
fwrite(out, out_csv)

sink(file.path(res, "coloc_summary.txt"))
cat("coloc.abf（p12 = 1e-4）共", nrow(out), "个 基因×疾病 组合\n")
cat("PP.H4 ≥ 0.8:", out[PP.H4 >= 0.8, .N], " | 0.5–0.8:", out[PP.H4 >= 0.5 & PP.H4 < 0.8, .N],
    " | PP.H3 ≥ 0.5:", out[PP.H3 >= 0.5, .N], "\n\n")
print(head(out[, .(pheno, exposure, axis, tissue, gene, nsnps,
                   PP.H3 = round(PP.H3, 3), PP.H4 = round(PP.H4, 3), top_snp)], 20))
sink()
cat(readLines(file.path(res, "coloc_summary.txt")), sep = "\n")