## 04f_spectrum_combinations.R
## Enumerate every one-endpoint-per-spectrum combination for the 12-spectrum
## definition and recompute D. The main text reports the broadest-label
## reference, which is one of these 48 combinations; this script supplies the
## full range so the reference cannot be read as the definition.
## Input : 02_results/matrix_Z.csv
## Output: 02_results/Table30_12spectrum_combinations.csv
##         02_results/Table30b_12spectrum_summary.csv

source("R/00_config.R")

z <- read.csv(file.path(OUT, "matrix_Z.csv"), check.names = FALSE)
rownames(z) <- z$id.exposure
z$id.exposure <- NULL
z <- as.matrix(z)

## Multi-endpoint spectra; every other label is a singleton and is always kept.
multi <- split(names(SPECTRUM), SPECTRUM)
multi <- multi[lengths(multi) > 1]
singles <- names(SPECTRUM)[!names(SPECTRUM) %in% unlist(multi)]

grid <- expand.grid(lapply(multi, function(x) x), stringsAsFactors = FALSE)
names(grid) <- names(multi)

D_of <- function(cols) {
  cm <- cor(z[, cols, drop = FALSE], method = "spearman")
  iu <- upper.tri(cm)
  ax <- AXIS_OF[cols]
  same <- outer(ax, ax, "==")[iu]
  r <- cm[iu]
  mean(r[same]) - mean(r[!same])
}

res <- data.frame(grid, D = NA_real_, stringsAsFactors = FALSE)
for (i in seq_len(nrow(grid))) {
  cols <- c(singles, unlist(grid[i, , drop = FALSE]))
  res$D[i] <- D_of(cols)
}

fwrite <- data.table::fwrite
fwrite(res, file.path(OUT, "Table30_12spectrum_combinations.csv"))

summary_row <- data.frame(
  n_combinations = nrow(res),
  D_min = min(res$D),
  D_median = median(res$D),
  D_max = max(res$D),
  n_negative = sum(res$D < 0),
  n_positive = sum(res$D > 0)
)
fwrite(summary_row, file.path(OUT, "Table30b_12spectrum_summary.csv"))

cat(sprintf("12-spectrum combinations: n=%d, D %.4f to %.4f, median %.4f, negative %d/%d\n",
            nrow(res), min(res$D), max(res$D), median(res$D),
            sum(res$D < 0), nrow(res)))
