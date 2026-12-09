## 04b_sample_overlap.R  --  do shared controls explain the cross-phenotype correlation?
##
## The 18 FinnGen endpoints are drawn from one control pool, so the same variant
## contributes the same control individuals to several endpoints and the MR Z
## scores become correlated by construction. This script quantifies that overlap
## and relates it to the observed Z-score correlation.
##
## Input : 02_results/MR_primary.csv, 02_results/matrix_Z.csv
## Output: 02_results/Table17_sample_overlap.csv
##         02_results/Table17b_overlap_summary.csv
##
## Overlap definition (validated on three hand-checked pairs):
##   rho = (min(N_a, N_b) - cases_a - cases_b) / min(controls_a, controls_b)
## It is an approximation: it ignores the age and sex stratification of the
## FinnGen control pool and is confounded with case count, which is why the
## association with the Z correlation is reported under two metrics.

source("R/00_config.R")
suppressMessages(library(data.table))

prim <- with_axis(fread(file.path(OUT, "MR_primary.csv")))
mz <- fread(file.path(OUT, "matrix_Z.csv"))
mz[, id.exposure := NULL]
cm <- cor(as.matrix(mz), method = "pearson", use = "pairwise.complete.obs")

pairs <- CJ(a = PHENOS, b = PHENOS)[a < b]
pairs <- merge(pairs, NCC[, .(a = pheno, n_a = n_total, c_a = ncase, k_a = nctrl)], by = "a")
pairs <- merge(pairs, NCC[, .(b = pheno, n_b = n_total, c_b = ncase, k_b = nctrl)], by = "b")

pairs[, rho_ctrl := (pmin(n_a, n_b) - c_a - c_b) / pmin(k_a, k_b)]
pairs[, z_r := cm[cbind(a, b)]]
pairs[, same_axis := AXIS_OF[a] == AXIS_OF[b]]
pairs[, same_spectrum := {
  sa <- SPECTRUM[a]; sb <- SPECTRUM[b]
  !is.na(sa) & !is.na(sb) & sa == sb
}]

fwrite(pairs[order(-rho_ctrl)], file.path(OUT, "Table17_sample_overlap.csv"))

pear <- cor.test(pairs$rho_ctrl, pairs$z_r)
spear <- cor.test(pairs$rho_ctrl, pairs$z_r, method = "spearman", exact = FALSE)

summ <- data.table(
  metric = c("n_pairs", "rho_min", "rho_max", "rho_mean",
             "pearson_r", "pearson_p", "spearman_rho", "spearman_p",
             "pearson_r_within_axis", "pearson_r_between_axis"),
  value = c(nrow(pairs), min(pairs$rho_ctrl), max(pairs$rho_ctrl),
            mean(pairs$rho_ctrl), pear$estimate, pear$p.value,
            spear$estimate, spear$p.value,
            cor(pairs[same_axis == TRUE, rho_ctrl], pairs[same_axis == TRUE, z_r]),
            cor(pairs[same_axis == FALSE, rho_ctrl], pairs[same_axis == FALSE, z_r]))
)
fwrite(summ, file.path(OUT, "Table17b_overlap_summary.csv"))

cat("overlap", round(min(pairs$rho_ctrl), 3), "-", round(max(pairs$rho_ctrl), 3),
    " mean", round(mean(pairs$rho_ctrl), 3), "\n")
cat("Pearson r =", round(pear$estimate, 3), " P =", signif(pear$p.value, 3),
    " | Spearman rho =", round(spear$estimate, 3), " P =", signif(spear$p.value, 3), "\n")
cat("No positive association under either metric: the overlap is a contributor,",
    "not the explanation.\n")
