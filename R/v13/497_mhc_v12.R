## MHC sensitivity, v12: joins heterogeneity on id.exposure (name-keyed merge fixed)
suppressMessages({ library(data.table); library(TwoSampleMR); library(future); library(future.apply) })
options(stringsAsFactors = FALSE)
root <- "E:/学弟的专刊投稿/cross_axis_MR"
outdir <- file.path(root, "02_results", "v12")

ex <- fread(file.path(root, "00_exposure/exposure_clean.csv"))
mhc_flag <- ex$chr.exposure == 6 & ex$pos.exposure >= 25e6 & ex$pos.exposure <= 34e6
cat("MHC SNPs:", sum(mhc_flag), "of", nrow(ex), "\n")
ex2 <- ex[!mhc_flag]
ex2[, `:=`(chr.exposure = NULL, pos.exposure = NULL, rank = NULL)]
exposure_dat <- as.data.frame(ex2)

pheno <- c("K11_IBS","K11_IBD_STRICT","K11_UC_STRICT2","K11_CD_STRICT2","K11_COELIAC",
           "L12_ATOPIC","L12_PSORIASIS","L12_PSORI_VULG","L12_URTICARIA","L12_ACNE","L12_ROSACEANAS",
           "F5_DEPRESSIO","KRA_PSY_ANXIETY_EXMORE","G6_MIGRAINE",
           "NAFLD","CIRRHOSIS_BROAD","T2D","E4_OBESITY")
methods <- c("mr_ivw", "mr_ivw_mre", "mr_egger_regression")

hush <- function(code) {
  con <- file(nullfile(), open = "wt"); sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE); force(code)
}

run_one <- function(ph) {
  od <- fread(file.path(root, "01_outcome_filtered", paste0(ph, ".csv")))
  out_dat <- format_data(as.data.frame(od), type = "outcome", snp_col = "SNP",
                         beta_col = "beta", se_col = "se", effect_allele_col = "effect_allele",
                         other_allele_col = "other_allele", eaf_col = "eaf", pval_col = "pval")
  dat <- hush(harmonise_data(exposure_dat, out_dat, action = 2))
  dat <- dat[dat$mr_keep, ]
  if (nrow(dat) == 0) return(NULL)
  res <- as.data.frame(hush(mr(dat, method_list = methods)))
  het <- tryCatch(as.data.frame(hush(mr_heterogeneity(dat))), error = function(e) NULL)
  ple <- tryCatch(as.data.frame(hush(mr_pleiotropy_test(dat))), error = function(e) NULL)
  res$pheno <- ph
  r <- as.data.table(res)
  if (!is.null(het)) {
    h <- as.data.table(het)[method == "Inverse variance weighted"]
    h <- unique(h, by = "id.exposure")[, .(id.exposure, Q, Q_df, Q_pval)]
    r <- merge(r, h, by = "id.exposure", all.x = TRUE, sort = FALSE)
  } else {
    r[, `:=`(Q = NA_real_, Q_df = NA_real_, Q_pval = NA_real_)]
  }
  if (!is.null(ple)) {
    p <- as.data.table(ple)[, .(id.exposure, egger_int = egger_intercept,
                                egger_int_p = pval)]
    p <- unique(p, by = "id.exposure")
    r <- merge(r, p, by = "id.exposure", all.x = TRUE, sort = FALSE)
  } else {
    r[, `:=`(egger_int = NA_real_, egger_int_p = NA_real_)]
  }
  r[, .(id.exposure, id.outcome, outcome, exposure, method, nsnp, b, se, pval,
        pheno, Q, Q_df, Q_pval, egger_int, egger_int_p)]
}

plan(multisession, workers = 6)
res_list <- future_lapply(pheno, function(p) tryCatch(run_one(p), error = function(e) NULL), future.seed = TRUE)
plan(sequential)
long <- rbindlist(res_list, fill = TRUE)
cat("long rows:", nrow(long), " dup id.exposure within pheno:",
    long[, .N, by = .(pheno, id.exposure, method)][N > 1, .N], "\n")

fe <- long[method == "Inverse variance weighted"]
fe[, se_mre := se * sqrt(pmax(1, Q / Q_df))]
fe[is.na(se_mre) | is.nan(se_mre), se_mre := se]
fe[, p_mre := 2 * pnorm(-abs(b / se_mre))]
prim <- fe[, .(id.exposure, id.outcome, outcome, exposure, pheno, nsnp, b, se = se_mre,
               pval = p_mre, Q, Q_df, Q_pval, egger_int, egger_int_p)]
prim[, `:=`(OR = exp(b), OR_lci = exp(b - 1.96*se), OR_uci = exp(b + 1.96*se))]
prim[, p_fdr_global := p.adjust(pval, method = "BH")]
prim[, p_fdr_within := p.adjust(pval, method = "BH"), by = pheno]
fwrite(prim, file.path(outdir, "MR_MHCexcl_v12.csv"))

z <- prim$b / prim$se
lam <- median(z^2) / qchisq(0.5, 1)
cat("\n=== MHC-excluded run (v12) ===\n")
cat("pairs:", nrow(prim), " taxa:", uniqueN(prim$id.exposure), " outcomes:", uniqueN(prim$pheno), "\n")
cat("P<0.05:", sum(prim$pval < 0.05), " P<0.01:", sum(prim$pval < 0.01), " P<0.001:", sum(prim$pval < 0.001), "\n")
cat("lambdaGC:", round(lam, 4), " Q>df:", sum(prim$Q > prim$Q_df, na.rm=TRUE),
    " median inflation:", round(median(sqrt(pmax(1, prim$Q/prim$Q_df)), na.rm=TRUE), 4), "\n")
cat("min p:", signif(min(prim$pval), 4), " at ", prim[which.min(pval), paste(exposure, pheno)], "\n")

prim[, Z := b / se]
w <- dcast(prim, id.exposure ~ pheno, value.var = "Z")
Z <- as.matrix(w[, -1]); rownames(Z) <- w$id.exposure
ph_order <- pheno
Z <- Z[, ph_order]
cm <- cor(Z, method = "spearman")
idx <- which(upper.tri(cm), arr.ind = TRUE)
o1 <- rownames(cm)[idx[,1]]; o2 <- colnames(cm)[idx[,2]]
r <- cm[idx]
axis_map <- c(rep("Gut",5), rep("Skin",6), rep("Brain",3), rep("Metab",4))
names(axis_map) <- ph_order
same_axis <- axis_map[o1] == axis_map[o2]
D <- mean(r[same_axis]) - mean(r[!same_axis])
set.seed(20261210); B <- 10000; pD <- numeric(B)
for (b in seq_len(B)) {
  av <- sample(axis_map); sa <- av[o1] == av[o2]
  pD[b] <- mean(r[sa]) - mean(r[!sa])
}
cat("MHC-excl D =", round(D,4), " within =", round(mean(r[same_axis]),4),
    " between =", round(mean(r[!same_axis]),4), " P =", (1+sum(pD>=D))/(B+1), "\n")
cat("\ndone\n")
