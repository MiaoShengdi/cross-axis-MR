## 04d_degree_preserving.R -- recurrence null with both margins held fixed
##
## 04c draws the same number of hits from all 3,798 cells, which fixes the total
## but lets a taxon with many hits drive the recurrence counts. This script runs
## a curveball-style chain of 2x2 swaps, so each row keeps its hit count and each
## endpoint keeps its hit count. Counts are taken on unique taxon names, as in 04c.

source("R/00_config.R")
suppressMessages(library(data.table))

prim <- with_axis(fread(file.path(OUT, "MR_primary.csv")))
m <- dcast(prim, id.exposure ~ pheno, value.var = "pval")
ids <- m$id.exposure
m <- as.matrix(m[, -1])
tax <- prim[match(ids, id.exposure), exposure]
ax_of <- AXIS_OF[colnames(m)]
axlev <- names(AXES)
stopifnot(!any(is.na(ax_of)))

count_stats <- function(B) {
  per_ax <- vapply(seq_along(axlev), function(k) rowSums(B[, ax_of == axlev[k], drop = FALSE]), numeric(nrow(B)))
  agg <- rowsum(per_ax, group = tax, reorder = FALSE)
  list(cross = sum(rowSums(agg > 0) >= 2), within = sum(agg >= 2))
}

run_layer <- function(p_cut, n_swap = 200000, thin = 20, burn = 2000) {
  B <- (m < p_cut) * 1
  obs <- count_stats(B)
  set.seed(20240103)
  for (k in seq_len(burn)) {
    rows <- which(rowSums(B) > 0); ij <- sample(rows, 2); i <- ij[1]; j <- ij[2]
    ca <- which(B[i, ] == 1); cb <- which(B[j, ] == 1)
    a <- ca[sample.int(length(ca), 1)]; b <- cb[sample.int(length(cb), 1)]
    if (a != b && B[i, b] == 0 && B[j, a] == 0) {
      B[i, a] <- 0; B[i, b] <- 1; B[j, b] <- 0; B[j, a] <- 1
    }
  }
  draws <- matrix(NA_integer_, nrow = n_swap / thin, ncol = 2)
  for (t in seq_len(n_swap)) {
    rows <- which(rowSums(B) > 0); ij <- sample(rows, 2); i <- ij[1]; j <- ij[2]
    ca <- which(B[i, ] == 1); cb <- which(B[j, ] == 1)
    a <- ca[sample.int(length(ca), 1)]; b <- cb[sample.int(length(cb), 1)]
    if (a != b && B[i, b] == 0 && B[j, a] == 0) {
      B[i, a] <- 0; B[i, b] <- 1; B[j, b] <- 0; B[j, a] <- 1
    }
    if (t %% thin == 0) {
      s <- count_stats(B); draws[t / thin, ] <- c(s$cross, s$within)
    }
  }
  data.frame(layer = sprintf("P<%.2f", p_cut), hits = sum(m < p_cut),
             cross_obs = obs$cross, cross_null = mean(draws[, 1]),
             cross_lo = quantile(draws[, 1], .025), cross_hi = quantile(draws[, 1], .975),
             cross_p = (1 + sum(draws[, 1] >= obs$cross)) / (1 + nrow(draws)),
             within_obs = obs$within, within_null = mean(draws[, 2]),
             within_lo = quantile(draws[, 2], .025), within_hi = quantile(draws[, 2], .975),
             within_p = (1 + sum(draws[, 2] >= obs$within)) / (1 + nrow(draws)))
}

res <- rbind(run_layer(0.05), run_layer(0.01))
fwrite(res, file.path(OUT, "Table17_degree_preserving.csv"))
print(res)
