## 412_coloc_topSNP_diag.R — 12 个 PP.H4>0.5 位点的 top SNP 是否同点
suppressMessages({library(data.table); library(coloc)})
root <- "E:/学弟的专刊投稿/cross_axis_MR"; REG <- "E:/eqtlcat_tmp/regions"
co <- fread(file.path(root, "02_results/Table4_coloc.csv")); hits <- co[PP.H4 > 0.5]
windows <- fread(file.path(root, "04_regions/windows.csv"))
tissue_of <- c(Gut = "colon", Skin = "skin", Brain = "brainDLPFC", `Metabolic-liver` = "liver")
axis_of <- function(p) {
  if (p %in% c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC")) return("Gut")
  if (grepl("^L12_", p)) return("Skin")
  if (p %in% c("F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE")) return("Brain")
  "Metabolic-liver"
}
rf <- list.files(REG, pattern = "\\.tsv$", full.names = TRUE)
reg_idx <- rbindlist(lapply(rf, function(f) {
  p <- strsplit(sub("\\.tsv$", "", basename(f)), "_", fixed = TRUE)[[1]]; n <- length(p)
  data.table(file = f, tissue = paste(p[1:(n - 3)], collapse = "_"), chrom = sub("^chr", "", p[n - 2]),
             start = as.numeric(p[n - 1]), end = as.numeric(p[n]))
}))
res <- list()
for (i in seq_len(nrow(hits))) {
  ex <- hits$exposure[i]; ph <- hits$pheno[i]; gene <- hits$gene[i]
  ts <- tissue_of[axis_of(ph)]
  w <- windows[exposure == ex & pheno == ph][1]
  idx <- reg_idx[tissue == ts & chrom == as.character(w$chrom) & start <= w$pos & end >= w$pos]
  if (!nrow(idx)) next
  q <- fread(idx$file[1]); setnames(q, gsub("\r", "", names(q)))
  q <- q[molecular_trait_id == gene & abs(position - w$pos) <= 500000]
  g <- fread(file.path(root, "04_regions", paste0(ph, ".csv")))
  m <- merge(q[, .(pos = position, ea_q = alt, oa_q = ref, beta_q = beta, se_q = se, snp = variant)],
             g[, .(pos = pos, ea_g = alt, oa_g = ref, beta_g = beta, se_g = sebeta)], by = "pos")
  m <- m[(ea_q == ea_g & oa_q == oa_g) | (ea_q == oa_g & oa_q == ea_g)]
  if (nrow(m) < 50) next
  m[, swap := ea_q == oa_g & oa_q == ea_g]; m[swap == TRUE, beta_g := -beta_g]
  m[, zq := abs(beta_q / se_q)]; m[, zg := abs(beta_g / se_g)]
  tq <- m[which.max(zq)]; tg <- m[which.max(zg)]
  res[[length(res) + 1]] <- data.table(
    exposure = ex, pheno = ph, gene = gene, nsnps = nrow(m),
    top_eqtl_snp = tq$snp, top_eqtl_pos = tq$pos, top_eqtl_z = round(tq$zq, 2),
    top_gwas_snp = tg$snp, top_gwas_pos = tg$pos, top_gwas_z = round(tg$zg, 2),
    dist_kb = round(abs(tq$pos - tg$pos) / 1000, 1),
    z_eqtl_at_gwas_top = round(m[pos == tg$pos]$zq[1], 2),
    same_snp = tq$snp == tg$snp)
}
out <- rbindlist(res)
fwrite(out, file.path(root, "02_results/v12/Table7c_coloc_topSNP_diag.csv"))
print(out)
cat("\n同一 SNP 的位点数:", sum(out$same_snp), "/", nrow(out),
    "；距离 <10 kb 的:", sum(out$dist_kb < 10), "\n")
