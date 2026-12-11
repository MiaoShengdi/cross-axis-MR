## 567: rebuild MR-PRESSO global test for the 24 v12 nominal pairs
suppressMessages({ library(data.table); library(MRPRESSO) })
root <- "E:/学弟的专刊投稿/cross_axis_MR"
d <- fread(file.path(root, "200_revision_round4", "harmonised_snp_level.csv"))
prim <- fread(file.path(root, "02_results", "v12", "MR_primary.csv"))
nom <- prim[pval < 0.01][order(pval)]
cat("nominal pairs:", nrow(nom), "\n")
val <- list()
for (i in seq_len(nrow(nom))) {
  dd <- d[id.exposure == nom$id.exposure[i] & pheno == nom$pheno[i]]
  if (nrow(dd) < 4) {
    val[[i]] <- data.table(id.exposure = nom$id.exposure[i], exposure = nom$exposure[i],
                           pheno = nom$pheno[i], nsnp = nrow(dd),
                           presso_global_p = NA_real_, presso_n_out = NA_integer_)
    next
  }
  dfm <- data.frame(beta.outcome = dd$by, beta.exposure = dd$bx,
                    se.outcome = dd$sy, se.exposure = dd$sx,
                    outcome = dd$pheno, exposure = dd$exposure, SNP = dd$SNP)
  pr <- tryCatch(mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                           SdOutcome = "se.outcome", SdExposure = "se.exposure",
                           data = dfm, NbDistribution = 1000, SignifThreshold = 0.05, seed = 1),
                 error = function(e) { message("PRESSO error: ", conditionMessage(e)); NULL })
  val[[i]] <- data.table(id.exposure = nom$id.exposure[i], exposure = nom$exposure[i],
                         pheno = nom$pheno[i], nsnp = nrow(dd),
                         presso_global_p = if (!is.null(pr)) pr$`MR-PRESSO results`$`Global Test`$Pvalue else NA_real_,
                         presso_n_out = if (!is.null(pr)) length(pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`) - 1 else NA_integer_)
}
val <- rbindlist(val, fill = TRUE)
fwrite(val, file.path(root, "02_results", "v12", "Table_S10_presso_global_v12.csv"))
print(val)
cat("min global P:", min(val$presso_global_p, na.rm = TRUE), "\n")
