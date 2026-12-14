## 06e_outcome_only_baseline.R
## Outcome-only baseline: remove the taxon, keep the 18-endpoint panel, and
## recompute D from 1,500 variants shared by all endpoints.
##
## Input : 01_outcome_filtered/*.csv  (FinnGen R12 extracts used for the matrix)
## Output: 02_results/Table29_outcome_only_baseline.csv
##         02_results/outcome_Z_shared.csv
##
## Rules fixed before the run: variants must be present in all 18 files, outside
## the MHC (chr6:25-34 Mb), and at least 100 kb apart after greedy thinning;
## 1,500 are drawn at random (seed 20261210). D uses Spearman correlations of Z;
## P is a one-sided axis-label permutation (10,000 draws, seed 20261209); the
## interval resamples the 1,500 variants (1,000 draws, seed 20261210).

source("R/00_config.R")

files <- list.files(file.path(DIR, "01_outcome_filtered"), pattern = "\\.csv$", full.names = TRUE)
if (length(files) != 18) stop("expected 18 filtered endpoint files, found ", length(files))

zlist <- list(); meta <- NULL
for (f in files) {
  d <- read.csv(f, stringsAsFactors = FALSE)
  d <- d[!is.na(d$beta) & !is.na(d$se) & d$se > 0, ]
  d <- d[!duplicated(d$SNP), ]
  rownames(d) <- d$SNP
  zlist[[sub("\\.csv$", "", basename(f))]] <- setNames(d$beta / d$se, d$SNP)
  if (is.null(meta)) meta <- d[, c("SNP", "chr", "pos")]
}
shared <- Reduce(intersect, lapply(zlist, names))
z <- do.call(cbind, lapply(zlist, function(x) x[shared]))
colnames(z) <- names(zlist)
meta <- meta[match(shared, meta$SNP), ]
stopifnot(!anyNA(meta$chr), !anyNA(meta$pos))

## MHC exclusion and 100 kb greedy thinning, both fixed before sampling.
keep_mhc <- !(meta$chr == 6 & meta$pos >= 25e6 & meta$pos <= 34e6)
z <- z[keep_mhc, , drop = FALSE]; meta <- meta[keep_mhc, , drop = FALSE]
o <- order(meta$chr, meta$pos)
z <- z[o, , drop = FALSE]; meta <- meta[o, , drop = FALSE]
keep <- logical(nrow(meta)); last <- setNames(rep(-Inf, 23), as.character(1:23))
for (i in seq_len(nrow(meta))) {
  ch <- as.character(meta$chr[i])
  if (meta$pos[i] - last[ch] >= 100000) { keep[i] <- TRUE; last[ch] <- meta$pos[i] }
}
z <- z[keep, , drop = FALSE]

set.seed(20261210)
idx <- sample(nrow(z), 1500, replace = FALSE)
zs <- z[idx, , drop = FALSE]

ax <- AXIS_OF[colnames(zs)]
D_of <- function(m) {
  cm <- cor(m, method = "spearman")
  iu <- upper.tri(cm)
  same <- outer(ax, ax, "==")[iu]
  r <- cm[iu]
  mean(r[same]) - mean(r[!same])
}
obs <- D_of(zs)

cm <- cor(zs, method = "spearman")
iu <- upper.tri(cm)
r <- cm[iu]
set.seed(20261209)
null <- vapply(seq_len(10000), function(i) {
  a <- sample(ax)
  s <- outer(a, a, "==")[iu]
  mean(r[s]) - mean(r[!s])
}, numeric(1))
p <- (sum(null >= obs) + 1) / (length(null) + 1)

set.seed(20261210)
boot <- vapply(seq_len(1000), function(i) {
  D_of(zs[sample(nrow(zs), nrow(zs), replace = TRUE), , drop = FALSE])
}, numeric(1))
lo <- unname(quantile(boot, 0.025)); hi <- unname(quantile(boot, 0.975))

res <- data.frame(
  n_shared = length(shared),
  n_after_mhc = sum(keep_mhc),
  n_thinned = nrow(z),
  n_sampled = nrow(zs),
  D = obs, boot_lo = lo, boot_hi = hi,
  P_perm = p, n_perm = length(null),
  seed_sample = 20261210, seed_perm = 20261209, seed_boot = 20261210
)
fwrite <- data.table::fwrite
fwrite(res, file.path(OUT, "Table29_outcome_only_baseline.csv"))
fwrite(data.frame(id = rownames(z), z), file.path(OUT, "outcome_Z_shared.csv"))

cat(sprintf("shared=%d, after MHC=%d, thinned=%d, sampled=%d, D=%.4f (%.4f-%.4f), P=%.6f\n",
            length(shared), sum(keep_mhc), nrow(z), nrow(zs), obs, lo, hi, p))