suppressPackageStartupMessages({library(data.table)})
root <- "E:/学弟的专刊投稿"
w <- file.path(root, "cross_axis_MR/v36_第六轮修订版/_work36/R13")
peaks <- fread(file.path(w, "r13_reverse_peak_candidates.csv"))
rs <- unique(peaks$rsid)
mp <- fread(file.path(w, "nominal_taxon_gcst.csv"))
outf <- file.path(w, "r13_reverse_mibiogen_subset.csv")
if (file.exists(outf)) { cat("exists\n"); quit(save="no") }
res <- list()
for (gc in unique(mp$GCST)) {
  f <- file.path(root, sprintf("33462485-%s-EFO_0007874.h.tsv.gz", gc))
  cat(gc, "...\n"); flush.console()
  d <- fread(f, select = c("hm_rsid","hm_effect_allele","hm_other_allele","hm_beta","standard_error","p_value"), showProgress = FALSE)
  d <- d[hm_rsid %chin% rs]
  setnames(d, c("rsid","ea","oa","beta","se","p"))
  d[, GCST := gc]
  res[[gc]] <- d
  cat("  rows", nrow(d), "\n"); flush.console()
  fwrite(rbindlist(res, fill=TRUE), outf)
}
cat("done\n")