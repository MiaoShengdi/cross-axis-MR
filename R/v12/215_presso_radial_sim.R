## 215: 全矩阵 PRESSO 型离群检验 + radial 离群 + 模拟阳性/阴性对照
suppressMessages({ library(data.table); library(MRPRESSO) })
root <- "E:/学弟的专刊投稿/cross_axis_MR"; outdir <- file.path(root, "200_revision_round4")
d <- fread(file.path(outdir, "harmonised_snp_level.csv"))

## ---------- A. 逐对 IVW / Q / 离群 ----------
pair_stats <- d[, {
  w  <- 1 / sy^2
  Sx <- sum(w * bx^2); Sy <- sum(w * bx * by)
  th <- Sy / Sx
  Q  <- sum(w * (by - th * bx)^2); df <- .N - 1
  h  <- w * bx^2 / Sx
  tv <- (by - th * bx) / (sy * sqrt(pmax(1e-12, 1 - h)))
  p_out <- 2 * pt(-abs(tv), df)
  thr_t <- 0.05 / .N
  rad <- tv^2 > qchisq(1 - 0.05 / .N, 1)
  out_t <- p_out < thr_t
  th2 <- if (any(out_t) && sum(!out_t) >= 2) {
    w2 <- w[!out_t]; bx2 <- bx[!out_t]; by2 <- by[!out_t]
    sum(w2 * bx2 * by2) / sum(w2 * bx2^2)
  } else NA_real_
  list(nsnp = .N, theta = th, se_ivw = sqrt(1 / Sx), Q = Q, df = df,
       Q_p = pchisq(Q, df, lower.tail = FALSE),
       n_out_t = sum(out_t), n_out_rad = sum(rad),
       theta_rm = th2, n_keep = if (any(out_t)) sum(!out_t) else .N)
}, by = .(id.exposure, pheno)]
pair_stats[, `:=`(OR = exp(theta), OR_rm = exp(theta_rm))]
fwrite(pair_stats, file.path(outdir, "S13_presso_radial_full.csv"))

cat("=== full-matrix outlier screen ===\n")
cat("pairs:", nrow(pair_stats), "\n")
cat("Q p<0.05 (PRESSO global, chi2):", sum(pair_stats$Q_p < 0.05), "\n")
cat("pairs with >=1 PRESSO outlier:", sum(pair_stats$n_out_t > 0),
    " (", round(100 * mean(pair_stats$n_out_t > 0), 1), "% )\n")
cat("pairs with >=1 radial outlier:", sum(pair_stats$n_out_rad > 0),
    " (", round(100 * mean(pair_stats$n_out_rad > 0), 1), "% )\n")
cat("total outlier SNPs (PRESSO):", sum(pair_stats$n_out_t), " of ", sum(pair_stats$nsnp), " SNP-rows\n")
cat("median outliers per affected pair:", median(pair_stats[n_out_t > 0]$n_out_t), "\n")
sub <- pair_stats[!is.na(theta_rm)]
cat("re-estimated after removal:", nrow(sub),
    "; OR shift >5%:", sum(abs(log(sub$OR_rm / sub$OR)) > log(1.05)), "\n")

## ---------- B. 真 MR-PRESSO 对 25 对做验证 ----------
prim <- fread(file.path(root, "02_results/MR_primary.csv"))
nom <- prim[pval < 0.01][order(pval)]
val <- list()
for (i in seq_len(nrow(nom))) {
  dd <- d[id.exposure == nom$id.exposure[i] & pheno == nom$pheno[i]]
  if (nrow(dd) < 4) next
  dfm <- data.frame(beta.outcome = dd$by, beta.exposure = dd$bx,
                    se.outcome = dd$sy, se.exposure = dd$sx,
                    outcome = dd$pheno, exposure = dd$exposure, SNP = dd$SNP)
  pr <- tryCatch(mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                           SdOutcome = "se.outcome", SdExposure = "se.exposure",
                           data = dfm, NbDistribution = 1000, SignifThreshold = 0.05, seed = 1),
                 error = function(e) { message("PRESSO error: ", conditionMessage(e)); NULL })
  val[[i]] <- data.table(exposure = nom$exposure[i], pheno = nom$pheno[i], nsnp = nrow(dd),
                         presso_global_p = if (!is.null(pr)) pr$`MR-PRESSO results`$`Global Test`$Pvalue else NA_real_,
                         presso_n_out = if (!is.null(pr)) length(pr$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`) - 1 else NA_integer_)
}
val <- rbindlist(val, fill = TRUE)
fwrite(val, file.path(outdir, "S13b_presso_validation25.csv"))
cat("\n=== MR-PRESSO validation on 25 pairs ===\n")
print(val)

## ---------- C. 模拟阳性/阴性对照 ----------
set.seed(20261210)
pairs <- unique(d[, .(id.exposure, pheno)])
setDT(pairs)
sel <- pairs[sample.int(.N, 500)]
res <- list()
for (k in seq_len(nrow(sel))) {
  dd <- d[id.exposure == sel$id.exposure[k] & pheno == sel$pheno[k]]
  if (nrow(dd) < 3) next
  bx <- dd$bx; sy <- dd$sy; L <- length(bx); w <- 1 / sy^2
  Sx <- sum(w * bx^2)
  for (or_true in c(1, 1.10, 1.15, 1.20)) {
    th <- log(or_true)
    sim <- matrix(rnorm(1000 * L, mean = th * bx, sd = sy), nrow = 1000)
    est <- as.vector(sim %*% (w * bx)) / Sx
    resid <- sim - outer(est, bx)
    Q <- rowSums(w * resid^2) / 1
    se_fe <- sqrt(1 / Sx)
    infl <- sqrt(pmax(1, Q / (L - 1)))
    p <- 2 * pnorm(-abs(est / (se_fe * infl)))
    res[[length(res) + 1]] <- data.table(or_true = or_true, power = mean(p < 0.05),
                                         p01 = mean(p < 0.01), nsnpl = L)
  }
}
sim <- rbindlist(res)
summ <- sim[, .(n = .N, mean_detect = mean(power), sd = sd(power),
                p01 = mean(p01), median_nsnp = median(nsnpl)), by = or_true]

fwrite(summ, file.path(outdir, "S14_simulation_control.csv"))
cat("\n=== simulation control (500 pairs x 1000 reps, real instrument structure) ===\n")
print(summ)
