## 04j_instrument_clusters.R -- instrument-set clustering and adjusted Rand index
## Input : 02_results/exposure_clean.csv, 02_results/matrix_Z.csv,
##         02_results/nominal_pairs.csv (optional; falls back to P < 0.01)
## Output: 02_results/Table_instrument_clusters.csv
##         02_results/Table_instrument_clusters_ARI.csv
##
## Two descriptive checks reported in Sections 2.3, 3.4 and 3.6:
##  (1) pairwise Jaccard similarity between the rsID sets of two taxa,
##      average-linkage clustering on 1 - Jaccard, cut at height 0.2;
##  (2) average-linkage clustering of the 18 x 18 Spearman correlation matrix
##      on 1 - r, cut at k = 4, compared with the four-axis partition by the
##      adjusted Rand index.
##
## Both statistics are deterministic; no seed is needed. Position-only records
## (rsID ".") are excluded because they cannot be matched across taxa.

source("R/00_config.R")
suppressMessages(library(data.table))

ex <- fread(file.path(OUT, "exposure_clean.csv"))
ex <- ex[SNP != "."]
sets <- split(ex$SNP, ex$id.exposure)
ids <- names(sets)

jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

J <- matrix(1, length(ids), length(ids), dimnames = list(ids, ids))
for (i in seq_len(length(ids) - 1L)) {
  for (j in (i + 1L):length(ids)) {
    v <- jaccard(sets[[i]], sets[[j]])
    J[i, j] <- v
    J[j, i] <- v
  }
}
hc_all <- hclust(as.dist(1 - J), method = "average")
n_all <- length(unique(cutree(hc_all, h = 0.2)))

prim <- fread(file.path(OUT, "MR_primary.csv"))
nom_f <- file.path(OUT, "nominal_pairs.csv")
nom <- if (file.exists(nom_f)) fread(nom_f) else prim[pval < 0.01]
taxa <- intersect(unique(nom$id.exposure), ids)

Js <- J[taxa, taxa, drop = FALSE]
hc_nom <- hclust(as.dist(1 - Js), method = "average")
cl_nom <- cutree(hc_nom, h = 0.2)

clu <- data.table(taxon = taxa, cluster = as.integer(cl_nom))
fwrite(clu[order(cluster, taxon)], file.path(OUT, "Table_instrument_clusters.csv"))

## Adjusted Rand index; expected index under the generalised hypergeometric model.
ari <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  comb2 <- function(x) x * (x - 1) / 2
  sij <- sum(comb2(tab))
  si <- sum(comb2(rowSums(tab)))
  sj <- sum(comb2(colSums(tab)))
  expected <- si * sj / comb2(n)
  maximum <- (si + sj) / 2
  (sij - expected) / (maximum - expected)
}

mz <- fread(file.path(OUT, "matrix_Z.csv"))
rownames(mz) <- mz$id.exposure
mz$id.exposure <- NULL
mz <- as.matrix(mz)[, PHENOS, drop = FALSE]
cm <- cor(mz, method = "spearman")
hc_r <- hclust(as.dist(1 - cm), method = "average")

ari_tab <- rbindlist(lapply(2:6, function(k) {
  cl <- cutree(hc_r, k = k)
  data.table(k = k, ARI = ari(cl, unname(AXIS_OF[colnames(mz)])))
}))
fwrite(ari_tab, file.path(OUT, "Table_instrument_clusters_ARI.csv"))

cat("full 211 taxa: clusters at h = 0.2:", n_all, "\n")
cat("nominal", length(taxa), "taxa:", length(unique(cl_nom)), "clusters at h = 0.2\n")
cat("ARI at k = 4:", round(ari_tab[k == 4, ARI], 4), "\n")
