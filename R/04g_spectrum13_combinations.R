## 04g_spectrum13_combinations.R
## Sensitivity analysis reported in 3.6: split type 2 diabetes and obesity into
## separate spectra (13 spectra in total), keeping depression and anxiety combined.
## Every other multi-endpoint spectrum keeps one representative endpoint.
## Input : 02_results/matrix_Z.csv
## Output: 02_results/Table31_13spectrum_combinations.csv
##         02_results/Table31b_13spectrum_summary.csv

source("R/00_config.R")

z <- read.csv(file.path(OUT, "matrix_Z.csv"), check.names = FALSE)
rownames(z) <- z$id.exposure
z$id.exposure <- NULL
z <- as.matrix(z)

## 13-spectrum coding: T2D and obesity are separate; all other labels follow
## the 12-spectrum definition in 00_config.R.
SPEC13 <- SPECTRUM
SPEC13[c("T2D")] <- "T2D"
SPEC13[c("E4_OBESITY")] <- "Obesity"

multi <- split(names(SPEC13), SPEC13)
multi <- multi[lengths(multi) > 1]
singles <- names(SPEC13)[!names(SPEC13) %in% unlist(multi)]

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
fwrite(res, file.path(OUT, "Table31_13spectrum_combinations.csv"))

summary_row <- data.frame(
  n_combinations = nrow(res),
  D_min = min(res$D),
  D_median = median(res$D),
  D_max = max(res$D),
  n_negative = sum(res$D < 0),
  n_positive = sum(res$D > 0)
)
fwrite(summary_row, file.path(OUT, "Table31b_13spectrum_summary.csv"))

cat(sprintf("13-spectrum combinations: n=%d, D %.4f to %.4f, median %.4f, negative %d/%d\n",
            nrow(res), min(res$D), max(res$D), median(res$D),
            sum(res$D < 0), nrow(res)))