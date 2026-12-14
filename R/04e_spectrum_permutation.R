## 04e_spectrum_permutation.R  --  endpoint-label permutation for the spectrum coefficient
## The 153 endpoint pairs are not independent: all pairs that share an endpoint
## share the same MR estimates. A model-based P value therefore overstates
## precision. This script keeps the whole 18 x 18 correlation matrix intact and
## permutes spectrum labels among endpoints within each axis, which preserves
## axis membership, the number of same-spectrum pairs and the correlation
## structure, and randomises only which endpoints share a spectrum.
##
## Input : 02_results/matrix_Z.csv
## Output: 02_results/Table22b_spectrum_permutation.csv

source("R/00_config.R")
suppressMessages(library(data.table))

mz <- fread(file.path(OUT, "matrix_Z.csv"))
mz <- as.data.frame(mz)
rownames(mz) <- mz$id.exposure
mz <- mz[, -1]
cm <- cor(as.matrix(mz), method = "spearman", use = "pairwise.complete.obs")
cm <- cm[PHENOS, PHENOS]

pairs <- CJ(a = PHENOS, b = PHENOS)
pairs <- pairs[a != b]
pairs <- pairs[a < b]
pairs[, r := cm[cbind(a, b)]]
pairs[, same_axis := AXIS_OF[a] == AXIS_OF[b]]

beta_spec <- function(spec) {
  d <- copy(pairs)
  d[, same_spectrum := as.integer(!is.na(spec[a]) & !is.na(spec[b]) & spec[a] == spec[b])]
  d[, same_axis_i := as.integer(same_axis)]
  fit <- lm(r ~ same_axis_i + same_spectrum, data = d)
  unname(coef(fit)["same_spectrum"])
}

obs <- beta_spec(SPECTRUM)

set.seed(20261211)
n_perm <- 10000
groups <- split(PHENOS, AXIS_OF[PHENOS])
null <- numeric(n_perm)
for (i in seq_len(n_perm)) {
  spec_i <- SPECTRUM
  for (g in groups) spec_i[g] <- sample(SPECTRUM[g])
  null[i] <- beta_spec(spec_i)
}
p_perm <- (sum(null >= obs) + 1) / (n_perm + 1)

out <- data.table(
  statistic = "same_spectrum coefficient (same-axis adjusted)",
  observed = obs,
  p_perm = p_perm,
  n_perm = n_perm,
  null_mean = mean(null),
  null_q025 = unname(quantile(null, 0.025)),
  null_q975 = unname(quantile(null, 0.975)),
  seed = 20261211
)
fwrite(out, file.path(OUT, "Table22b_spectrum_permutation.csv"))
cat("observed", round(obs, 4), "P_perm", p_perm,
    "null 2.5-97.5%", round(quantile(null, c(0.025, 0.975)), 4), "\n")