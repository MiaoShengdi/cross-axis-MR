## 401_probe_het.R — confirm the keying bug before patching 03_mr_scan.R
suppressMessages({library(data.table); library(TwoSampleMR)})
root <- "E:/学弟的专刊投稿/cross_axis_MR"
ex <- fread(file.path(root, "00_exposure/exposure_clean.csv"))
ex[, `:=`(chr.exposure = NULL, pos.exposure = NULL, rank = NULL)]
exposure_dat <- as.data.frame(ex)
od <- fread(file.path(root, "01_outcome_filtered", "K11_IBD_STRICT.csv"))
out_dat <- format_data(as.data.frame(od), type = "outcome",
                       snp_col = "SNP", beta_col = "beta", se_col = "se",
                       effect_allele_col = "effect_allele", other_allele_col = "other_allele",
                       eaf_col = "eaf", pval_col = "pval")
dat <- suppressMessages(harmonise_data(exposure_dat, out_dat, action = 2))
dat <- dat[dat$mr_keep, ]
cat("rows:", nrow(dat), " unique ids:", length(unique(dat$id.exposure)), "\n")
het <- suppressMessages(mr_heterogeneity(dat))
cat("het cols:", paste(names(het), collapse = ", "), "\n")
cat("het rows:", nrow(het), "\n")
dup <- dat$id.exposure[dat$exposure == "unknowngenus"]
cat("unknowngenus ids:", length(unique(dup)), "\n")
print(het[het$exposure == "unknowngenus", c("id.exposure", "exposure", "Q", "Q_df")])
print(head(het[, c("id.exposure", "exposure", "Q", "Q_df")], 3))
