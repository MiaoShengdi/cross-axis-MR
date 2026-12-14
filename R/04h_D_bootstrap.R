## 04h_D_bootstrap.R
## Reproduce the 95% bootstrap interval for the primary axis statistic D.
## The interval resamples the 211 taxon rows with replacement, recomputes the
## full 18-endpoint Spearman correlation matrix each time, and recomputes D.
## Input : 02_results/matrix_Z.csv
## Output: 02_results/Table32_D_bootstrap.csv
##
## This is the same estimator as 04i_D_sets.R ("all 18" row). It is kept
## separate so the interval can be checked without running the ten-set sweep.

source("R/00_config.R")

z <- read.csv(file.path(OUT, "matrix_Z.csv"), check.names = FALSE)
rownames(z) <- z$id.exposure
z$id.exposure <- NULL
z <- as.matrix(z)[, PHENOS, drop = FALSE]

ax <- AXIS_OF[PHENOS]
iu <- upper.tri(matrix(0, length(PHENOS), length(PHENOS)))
same <- outer(ax, ax, "==")[iu]

D_of <- function(m) {
  r <- cor(m, method = "spearman")[iu]
  mean(r[same]) - mean(r[!same])
}

obs <- D_of(z)

set.seed(20261209)
n_boot <- 5000
boot <- numeric(n_boot)
for (i in seq_len(n_boot)) {
  idx <- sample.int(nrow(z), nrow(z), replace = TRUE)
  boot[i] <- D_of(z[idx, , drop = FALSE])
}

lo <- unname(quantile(boot, 0.025))
hi <- unname(quantile(boot, 0.975))

out <- data.frame(
  statistic = "D (all 18 endpoints)",
  D = obs,
  boot_lo = lo,
  boot_hi = hi,
  n_boot = n_boot,
  seed = 20261209
)
data.table::fwrite(out, file.path(OUT, "Table32_D_bootstrap.csv"))

cat(sprintf("D = %.4f, 95%% bootstrap CI %.4f-%.4f (%d resamples)\n",
            obs, lo, hi, n_boot))