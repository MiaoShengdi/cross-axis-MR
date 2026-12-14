## v22 canonical D, bootstrap CI and axis-label permutation P for all endpoint sets
## One implementation, one seed (20261209); supersedes Table_S4I_D_by_phenotype_set.csv
root <- "E:/学弟的专刊投稿/cross_axis_MR"
out  <- file.path(root, "200_revision_round10")
z <- read.csv(file.path(root, "02_results", "matrix_Z.csv"), check.names = FALSE)
rownames(z) <- z$id.exposure
z$id.exposure <- NULL
z <- as.matrix(z)

ax_all <- c("Gut", "Gut", "Gut", "Gut", "Gut",
            "Skin", "Skin", "Skin", "Skin", "Skin", "Skin",
            "Brain", "Brain", "Brain",
            "Metabolic-liver", "Metabolic-liver", "Metabolic-liver", "Metabolic-liver")
names(ax_all) <- colnames(z)

## n_boot = 5000 resamples of taxa; n_perm = 10000 axis-label permutations
analyse <- function(cols, label, drop_pairs = NULL, n_boot = 5000, n_perm = 10000) {
  m <- z[, cols, drop = FALSE]
  cm <- cor(m, method = "spearman")
  iu <- upper.tri(cm)
  ax <- ax_all[cols]
  same <- outer(ax, ax, "==")[iu]
  r <- cm[iu]
  keep <- rep(TRUE, length(r))
  if (!is.null(drop_pairs)) {
    pr <- which(iu, arr.ind = TRUE)
    a <- cols[pr[, 1]]; b <- cols[pr[, 2]]
    for (k in seq_len(nrow(drop_pairs))) {
      keep <- keep & !((a == drop_pairs[k, 1] & b == drop_pairs[k, 2]) |
                       (a == drop_pairs[k, 2] & b == drop_pairs[k, 1]))
    }
  }
  obs <- mean(r[keep & same]) - mean(r[keep & !same])
  set.seed(20261209)
  boots <- numeric(n_boot)
  for (b in seq_len(n_boot)) {
    rows <- sample(nrow(m), nrow(m), replace = TRUE)
    cb <- cor(m[rows, , drop = FALSE], method = "spearman")
    rb <- cb[iu]
    boots[b] <- mean(rb[keep & same]) - mean(rb[keep & !same])
  }
  lo <- unname(quantile(boots, 0.025)); hi <- unname(quantile(boots, 0.975))
  set.seed(20261209)
  null <- numeric(n_perm)
  for (b in seq_len(n_perm)) {
    av <- sample(ax)
    s <- outer(av, av, "==")[iu]
    null[b] <- mean(r[keep & s]) - mean(r[keep & !s])
  }
  p <- (1 + sum(null >= obs)) / (n_perm + 1)
  cat(sprintf("%-34s n=%2d pairs=%3d D=%+.4f CI %+.4f/%+.4f P=%.4f\n",
              label, length(cols), sum(keep), obs, lo, hi, p))
  data.frame(set = label, n_endpoints = length(cols), n_pairs = sum(keep),
             D = round(obs, 4), boot_lo = round(lo, 4), boot_hi = round(hi, 4),
             P_perm = round(p, 4), n_exceed = sum(null >= obs),
             stringsAsFactors = FALSE)
}

within_family <- matrix(c("K11_IBD_STRICT", "K11_UC_STRICT2",
                   "K11_IBD_STRICT", "K11_CD_STRICT2",
                   "K11_UC_STRICT2", "K11_CD_STRICT2",
                   "L12_PSORIASIS",  "L12_PSORI_VULG"), ncol = 2, byrow = TRUE)

rows <- list()
rows[[1]] <- analyse(colnames(z), "all 18")
rows[[2]] <- analyse(colnames(z), "remove 4 within-family pairs", drop_pairs = within_family)
rows[[3]] <- analyse(setdiff(colnames(z), c("K11_IBD_STRICT", "L12_PSORI_VULG")), "16 remove IBD + psoriasis vulgaris")
ref12 <- setdiff(colnames(z), c("K11_UC_STRICT2", "K11_CD_STRICT2", "L12_PSORI_VULG",
                                "KRA_PSY_ANXIETY_EXMORE", "NAFLD", "E4_OBESITY"))
rows[[4]] <- analyse(ref12, "12-spectrum reference combination")
for (a in c("Brain", "Gut", "Skin", "Metabolic-liver")) {
  rows[[length(rows) + 1]] <- analyse(setdiff(colnames(z), names(ax_all)[ax_all == a]),
                                      paste("exclude", a, "axis"))
}
rows[[length(rows) + 1]] <- analyse(setdiff(colnames(z), c("F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE")),
                                    "exclude depression + anxiety")
rows[[length(rows) + 1]] <- analyse(setdiff(colnames(z), c("NAFLD", "CIRRHOSIS_BROAD")),
                                    "exclude NAFLD + cirrhosis")
rows[[length(rows) + 1]] <- analyse(setdiff(colnames(z), c("F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE",
                                                           "NAFLD", "CIRRHOSIS_BROAD")),
                                    "exclude both families")
res <- do.call(rbind, rows)
write.csv(res, file.path(out, "D_sets_v22_R.csv"), row.names = FALSE)
cat("\nreference 12-set:", paste(ref12, collapse = ", "), "\n")
