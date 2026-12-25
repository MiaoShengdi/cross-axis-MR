## v35 pseudo-IVW outcome-only baseline
## For each taxon-endpoint pair, use that pair's actual harmonised instrument SNPs,
## replace the taxon effect with unit weights (outcome-only), and compute an
## inverse-variance weighted outcome Z with Cochran-Q-inflated SE. This matches
## the observed instrument-count distribution and Q-inflation rule without reusing
## any taxon exposure effect. Output a 211 x 18 pseudo-Z matrix and D summary.

source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})

ex <- fread(file.path(OUT, "exposure_clean.csv"))
ex[, `:=`(chr.exposure = NULL, pos.exposure = NULL, rank = NULL)]
ex[, `:=`(mr_keep.exposure = TRUE, pval_origin.exposure = "reported")]
exposure_dat <- as.data.frame(ex)
taxa <- unique(exposure_dat$id.exposure)

hush <- function(code) {
  con <- file(nullfile(), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  force(code)
}

zmat <- matrix(NA_real_, nrow = length(taxa), ncol = length(PHENOS),
               dimnames = list(taxa, PHENOS))
nmat <- matrix(NA_integer_, nrow = length(taxa), ncol = length(PHENOS),
               dimnames = list(taxa, PHENOS))

for (ph in PHENOS) {
  od <- fread(file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv")))
  out_dat <- format_data(as.data.frame(od), type = "outcome",
                         snp_col = "SNP", beta_col = "beta", se_col = "se",
                         effect_allele_col = "effect_allele",
                         other_allele_col = "other_allele",
                         eaf_col = "eaf", pval_col = "pval")
  dat <- hush(harmonise_data(exposure_dat, out_dat, action = 2))
  dat <- dat[dat$mr_keep, ]
  if (nrow(dat) == 0) next
  for (tx in taxa) {
    d <- dat[dat$id.exposure == tx, ]
    if (nrow(d) == 0) next
    b_out <- d$beta.outcome
    se_out <- d$se.outcome
    if (anyNA(b_out) || anyNA(se_out) || any(se_out <= 0)) next
    if (nrow(d) == 1L) {
      fit <- list(b = b_out, se = se_out)
    } else {
      fit <- ivw_mre(rep(1, nrow(d)), rep(1, nrow(d)), b_out, se_out)
    }
    zmat[tx, ph] <- fit$b / fit$se
    nmat[tx, ph] <- nrow(d)
  }
  message("done: ", ph)
}

# Write matrix with id.exposure column
out <- data.frame(id.exposure = rownames(zmat), zmat, check.names = FALSE)
fwrite(out, file.path(DIR, "02_results", "pseudo_IVW_Z_v35.csv"))

# D and permutation P using the same axis definition and seeds as 06e
ax <- AXIS_OF[colnames(zmat)]
D_of <- function(m) {
  cm <- cor(m, method = "spearman", use = "pairwise.complete.obs")
  iu <- upper.tri(cm)
  same <- outer(ax, ax, "==")[iu]
  r <- cm[iu]
  mean(r[same], na.rm = TRUE) - mean(r[!same], na.rm = TRUE)
}
obs <- D_of(zmat)
cm <- cor(zmat, method = "spearman", use = "pairwise.complete.obs")
iu <- upper.tri(cm); r <- cm[iu]
set.seed(20261209)
null <- vapply(seq_len(10000), function(i) {
  a <- sample(ax); s <- outer(a, a, "==")[iu]
  mean(r[s], na.rm = TRUE) - mean(r[!s], na.rm = TRUE)
}, numeric(1))
p <- (sum(null >= obs) + 1) / (length(null) + 1)

# Also compare endpoint correlation matrices: MR vs pseudo-IVW vs raw-Z baseline
mr <- fread(file.path(OUT, "MR_primary.csv"))
mr[, matrix_z := b / se]
mr_wide <- dcast(mr, id.exposure ~ pheno, value.var = "matrix_z")
mr_mat <- as.matrix(mr_wide[, ..PHENOS]); rownames(mr_mat) <- mr_wide$id.exposure

match_taxa <- intersect(rownames(mr_mat), rownames(zmat))
cm_mr <- cor(mr_mat[match_taxa, , drop = FALSE], method = "spearman", use = "pairwise.complete.obs")
cm_ps <- cor(zmat[match_taxa, , drop = FALSE], method = "spearman", use = "pairwise.complete.obs")
base_z <- fread(file.path(OUT, "outcome_Z_shared.csv"))
cm_raw <- cor(as.matrix(base_z[, ..PHENOS]), method = "spearman", use = "pairwise.complete.obs")
cor_mat <- function(a, b) {
  iu <- upper.tri(a)
  cor(a[iu], b[iu], method = "pearson", use = "complete.obs")
}
res <- data.frame(
  n_taxa = nrow(zmat), n_pairs = sum(!is.na(zmat)),
  median_nsnp = median(nmat, na.rm = TRUE), min_nsnp = min(nmat, na.rm = TRUE), max_nsnp = max(nmat, na.rm = TRUE),
  D_pseudo = obs, P_perm = p, n_perm = length(null),
  r_endpoint_cor_MR_vs_pseudo = cor_mat(cm_mr, cm_ps),
  r_endpoint_cor_MR_vs_raw = cor_mat(cm_mr, cm_raw),
  r_endpoint_cor_pseudo_vs_raw = cor_mat(cm_ps, cm_raw)
)
fwrite(res, file.path(DIR, "02_results", "Table31_pseudo_ivw_baseline_v35.csv"))
fwrite(data.frame(pheno = PHENOS, axis = AXIS_OF[PHENOS]), file.path(DIR, "02_results", "pseudo_IVW_axis_v35.csv"))
cat(sprintf("pseudo-IVW baseline: D=%.4f, P=%.5f, r(MR,pseudo)=%.4f\n", obs, p, res$r_endpoint_cor_MR_vs_pseudo))