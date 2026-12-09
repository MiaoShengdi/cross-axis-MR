## 04c_recurrence_null.R  --  is the cross-axis "recurrence" more than chance?
##
## A taxon that turns up in several organ axes looks like a pleiotropic organism.
## With 197 taxa and 18 endpoints, however, some taxa must recur by chance. The
## null here draws the same number of significant cells (166 at P < 0.05) at
## random, without replacement, from the 3,798 (taxon, outcome) cells of the
## matrix. That keeps the matrix shape and the number of tests per axis fixed and
## breaks only the link between a cell and its result. Two statistics are counted
## on the unique taxon names (211 rows collapse to 197 names):
##   (1) cross-axis recurrence : taxa whose significant pairs span 2+ axes
##   (2) within-axis recurrence: taxon-by-axis blocks holding 2+ significant pairs
## Both are also evaluated in the stricter P < 0.01 layer (25 cells).
##
## Input : 02_results/MR_primary.csv
## Output: 02_results/Table16_recurrence.csv, Table16b_axis_rates.csv,
##         02_results/Table16c_within_axis_recurrence.csv

source("R/00_config.R")
suppressMessages(library(data.table))

prim <- with_axis(fread(file.path(OUT, "MR_primary.csv")))
cells <- prim[, .(taxon = exposure, axis)]
cells[, taxon := factor(taxon, levels = sort(unique(taxon)))]
cells[, axis := factor(axis, levels = names(AXES))]
ntax <- nlevels(cells$taxon)
nax  <- nlevels(cells$axis)
## One integer code per cell, with axis varying fastest, so tabulate() can be
## reshaped straight into a taxon-by-axis count matrix.
cells[, code := (as.integer(taxon) - 1L) * nax + as.integer(axis)]

count_stats <- function(idx) {
  cnt <- matrix(tabulate(cells$code[idx], nbins = ntax * nax), nrow = nax)
  list(cross = sum(colSums(cnt > 0) >= 2), within = sum(cnt >= 2))
}

set.seed(20240103)
n_perm <- 10000

null_for <- function(p_cut) {
  k <- sum(prim$pval < p_cut)
  obs <- count_stats(which(prim$pval < p_cut))
  nul <- vapply(seq_len(n_perm), function(i)
    unlist(count_stats(sample.int(nrow(cells), k, replace = FALSE))),
    numeric(2))
  list(k = k, obs = obs, cross = nul[1, ], within = nul[2, ],
       p_cross = (sum(nul[1, ] >= obs$cross) + 1) / (n_perm + 1),
       p_within = (sum(nul[2, ] >= obs$within) + 1) / (n_perm + 1))
}

r05 <- null_for(0.05)
r01 <- null_for(0.01)

fwrite(data.table(
  quantity = c("cells_with_p_below_0.05", "taxa_spanning_two_or_more_axes",
               "cross_null_mean", "cross_null_q025", "cross_null_q975", "cross_p_permutation",
               "blocks_with_two_or_more", "within_null_mean", "within_null_q025",
               "within_null_q975", "within_p_permutation"),
  value = c(r05$k, r05$obs$cross, mean(r05$cross),
            quantile(r05$cross, .025), quantile(r05$cross, .975), r05$p_cross,
            r05$obs$within, mean(r05$within), quantile(r05$within, .025),
            quantile(r05$within, .975), r05$p_within)
), file.path(OUT, "Table16_recurrence.csv"))

fwrite(data.table(
  quantity = c("cells_with_p_below_0.01", "taxa_spanning_two_or_more_axes",
               "cross_null_mean", "cross_p_permutation",
               "blocks_with_two_or_more", "within_null_mean", "within_p_permutation"),
  value = c(r01$k, r01$obs$cross, mean(r01$cross), r01$p_cross,
            r01$obs$within, mean(r01$within), r01$p_within)
), file.path(OUT, "Table16c_within_axis_recurrence.csv"))

## ---------- nominal rate by axis -------------------------------------------
rates <- prim[, .(pairs = .N, nominal = sum(pval < 0.05)), by = axis]
rates[, rate_pct := 100 * nominal / pairs]
fwrite(rates[order(match(axis, names(AXES)))], file.path(OUT, "Table16b_axis_rates.csv"))

ct  <- as.matrix(rates[order(match(axis, names(AXES))), .(nominal, pairs - nominal)])
chi <- suppressWarnings(chisq.test(ct))

cat("nominal rate by axis (%):", paste(round(rates[order(match(axis, names(AXES)))]$rate_pct, 2),
                                       collapse = " / "),
    " chi-square P =", signif(chi$p.value, 4), "\n")
cat("P < 0.05  cross-axis:", r05$obs$cross, "vs", round(mean(r05$cross), 1),
    "(95% null", paste(quantile(r05$cross, c(.025, .975)), collapse = "-"), ")", "P =", r05$p_cross, "\n")
cat("P < 0.05  within-axis:", r05$obs$within, "vs", round(mean(r05$within), 1), "P =", r05$p_within, "\n")
cat("P < 0.01  cross-axis:", r01$obs$cross, "vs", round(mean(r01$cross), 1), "P =", r01$p_cross, "\n")
cat("P < 0.01  within-axis:", r01$obs$within, "vs", round(mean(r01$within), 1), "P =", r01$p_within, "\n")
