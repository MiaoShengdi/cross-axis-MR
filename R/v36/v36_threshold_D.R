source("E:/学弟的专刊投稿/cross_axis_MR/gh_clone/R/00_config.R")
suppressMessages({ library(data.table); library(TwoSampleMR) })
DIR <- "E:/学弟的专刊投稿/cross_axis_MR/gh_clone"
OUT <- file.path(DIR, "02_results")
OUTV <- file.path(OUT, "v36"); dir.create(OUTV, showWarnings = FALSE)
ex0 <- fread(file.path(OUT, "exposure_clean.csv"))
prune_one <- function(d, thr) {
  d <- d[pval.exposure < thr]
  setorder(d, id.exposure, pval.exposure, SNP)
  d <- d[, .SD[1], by = .(id.exposure, SNP)]
  out <- d[0]
  for (id in unique(d$id.exposure)) {
    s <- d[id.exposure == id][order(pval.exposure, SNP)]
    keep <- integer(0)
    for (i in seq_len(nrow(s))) {
      if (!length(keep) || all(s$chr.exposure[i] != s$chr.exposure[keep] | abs(s$pos.exposure[i] - s$pos.exposure[keep]) >= 10e6)) keep <- c(keep, i)
    }
    out <- rbind(out, s[keep], fill = TRUE)
  }
  out
}
run_thr <- function(thr) {
  ex <- prune_one(copy(ex0), thr)
  cat("threshold", thr, "taxa", uniqueN(ex$id.exposure), "records", nrow(ex), "\n")
  ex[, c("chr.exposure","pos.exposure","rank") := NULL]
  ex[, `:=`(mr_keep.exposure = TRUE, pval_origin.exposure = "reported")]
  exposure_dat <- as.data.frame(ex)
  rows <- list()
  for (ph in PHENOS) {
    od <- fread(file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv")))
    out_dat <- format_data(as.data.frame(od), type = "outcome", snp_col = "SNP", beta_col = "beta", se_col = "se", effect_allele_col = "effect_allele", other_allele_col = "other_allele", eaf_col = "eaf", pval_col = "pval")
    dat <- suppressMessages(harmonise_data(exposure_dat, out_dat, action = 2))
    dat <- dat[dat$mr_keep, ]
    if (!nrow(dat)) next
    res <- suppressMessages(mr(dat, method_list = c("mr_ivw", "mr_wald_ratio")))
    het <- tryCatch(suppressMessages(mr_heterogeneity(dat)), error = function(e) NULL)
    res <- as.data.table(res)
    if (!is.null(het) && nrow(het)) {
      h <- as.data.table(het)[method == "Inverse variance weighted", .(id.exposure, Q, Q_df)]
      res <- merge(res, h, by = "id.exposure", all.x = TRUE, sort = FALSE)
    } else res[, `:=`(Q = NA_real_, Q_df = NA_real_)]
    res[, pheno := ph]
    rows[[ph]] <- res
  }
  r <- rbindlist(rows, fill = TRUE)
  r[, phi := pmax(1, Q / Q_df)]
  r[is.na(phi) | is.nan(phi), phi := 1]
  # Two-step primary: TwoSampleMR se is single-step; multiply by sqrt(phi) once more
  r[, se_used := fifelse(method == "Inverse variance weighted", se * sqrt(phi), se)]
  r[, p_used := 2 * pnorm(-abs(b / se_used))]
  r[, Z := b / se_used]
  r[, threshold := thr]
  r
}
r <- rbindlist(lapply(c(1e-5, 1e-6, 5e-8), run_thr), fill = TRUE)
fwrite(r, file.path(OUTV, "threshold_ladder_pairlevel_v36.csv"))
# D per threshold
summ <- r[, {
  z <- dcast(.SD, id.exposure ~ pheno, value.var = "Z")
  m <- as.matrix(z[, -1]); rownames(m) <- z$id.exposure
  cm <- suppressWarnings(cor(m, method = "spearman", use = "pairwise.complete.obs"))
  ut <- which(upper.tri(cm), arr.ind = TRUE)
  same <- AXIS_OF[colnames(cm)[ut[,1]]] == AXIS_OF[colnames(cm)[ut[,2]]]
  dv <- cm[ut]; w <- dv[same]; b <- dv[!same]
  list(n_taxa = nrow(m), pairs = sum(!is.na(dv)), mean_within = mean(w, na.rm=TRUE), mean_between = mean(b, na.rm=TRUE), D = mean(w, na.rm=TRUE)-mean(b, na.rm=TRUE))
}, by = threshold]
print(summ); fwrite(summ, file.path(OUTV, "threshold_D_v36.csv"))
# counts table
cnt <- r[, .(pairs = .N, p05 = sum(p_used < 0.05, na.rm=TRUE), p01 = sum(p_used < 0.01, na.rm=TRUE), p001 = sum(p_used < 0.001, na.rm=TRUE)), by = threshold]
print(cnt); fwrite(cnt, file.path(OUTV, "threshold_counts_v36.csv"))
# top variants used at 5e-8 for pairs with P<0.01: reconstruct instrument counts from exposure_clean at threshold 5e-8
ex58 <- prune_one(copy(ex0), 5e-8)
ex58[, n := .N, by = id.exposure]
fwrite(ex58[, .(id.exposure, exposure, SNP, chr.exposure, pos.exposure, pval.exposure)], file.path(OUTV, "records_at_5e8_v36.csv"))
cat("DONE\n")