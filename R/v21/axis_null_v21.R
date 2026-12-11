## v21 canonical axis-label permutation null
## Reproduces 04_matrix_cluster_permutation.R: one-sided test, seed 20261209.
root <- "E:/学弟的专刊投稿/cross_axis_MR"
out <- file.path(root, "200_revision_round9")
z <- read.csv(file.path(root, "02_results", "matrix_Z.csv"), check.names = FALSE)
rownames(z) <- z$id.exposure
z$id.exposure <- NULL
axis_vec <- c(rep("Gut", 5), rep("Skin", 6), rep("Brain", 3), rep("Metabolic-liver", 4))
stopifnot(ncol(z) == 18)
cm <- cor(as.matrix(z), method = "spearman")
idx <- which(upper.tri(cm), arr.ind = TRUE)
r <- cm[idx]
same <- outer(axis_vec, axis_vec, "==")[upper.tri(cm)]
D <- mean(r[same]) - mean(r[!same])
set.seed(20261209)
null <- numeric(10000)
for (b in seq_len(10000)) {
  av <- sample(axis_vec)
  s <- outer(av, av, "==")[upper.tri(cm)]
  null[b] <- mean(r[s]) - mean(r[!s])
}
p <- (1 + sum(null >= D)) / 10001
write.csv(data.frame(D_null = null), file.path(out, "axis_null_seed20261209.csv"), row.names = FALSE)
write.csv(data.frame(statistic = c("D", "P_one_sided", "n_perm", "seed", "n_exceed"),
                     value = c(D, p, 10000, 20261209, sum(null >= D))),
          file.path(out, "axis_permutation_v21.csv"), row.names = FALSE)
cat("D =", D, "P =", p, "exceed =", sum(null >= D), "\n")
