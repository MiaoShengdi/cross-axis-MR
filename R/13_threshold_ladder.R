## Recompute the instrument-threshold ladder with the same pipeline as
## 03_run_mr.R: MiBioGen P threshold -> within-taxon 10 Mb greedy pruning ->
## harmonise_data(action = 2) -> IVW with Cochran-Q-inflated SE.
## Output: 02_results/Table_S13_threshold_ladder.csv
source("R/00_config.R")
suppressMessages({ library(data.table); library(TwoSampleMR) })

ex0 <- fread(file.path(OUT, "exposure_clean.csv"))
prune_one <- function(d, thr) {
  d <- d[pval.exposure < thr]
  if (nrow(d) == 0) return(d)
  setorder(d, id.exposure, pval.exposure, SNP)
  d <- d[, .SD[1], by = .(id.exposure, SNP)]
  out <- d[0]
  for (id in unique(d$id.exposure)) {
    s <- d[id.exposure == id]
    s <- s[order(pval.exposure, SNP)]
    keep <- integer(0)
    for (i in seq_len(nrow(s))) {
      if (!length(keep) ||
          all(s$chr.exposure[i] != s$chr.exposure[keep] |
              abs(s$pos.exposure[i] - s$pos.exposure[keep]) >= 10e6)) {
        keep <- c(keep, i)
      }
    }
    out <- rbind(out, s[keep], fill = TRUE)
  }
  out
}

run_thr <- function(thr) {
  ex <- prune_one(copy(ex0), thr)
  ex[, c("chr.exposure", "pos.exposure", "rank") := NULL]
  ex[, `:=`(mr_keep.exposure = TRUE, pval_origin.exposure = "reported")]
  exposure_dat <- as.data.frame(ex)
  rows <- list()
  for (ph in PHENOS) {
    f <- file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv"))
    if (!file.exists(f)) next
    od <- fread(f)
    out_dat <- format_data(as.data.frame(od), type = "outcome",
                           snp_col = "SNP", beta_col = "beta", se_col = "se",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "eaf", pval_col = "pval")
    dat <- suppressMessages(harmonise_data(exposure_dat, out_dat, action = 2))
    dat <- dat[dat$mr_keep, ]
    if (nrow(dat) == 0) next
    res <- suppressMessages(mr(dat, method_list = c("mr_ivw", "mr_wald_ratio")))
    het <- tryCatch(suppressMessages(mr_heterogeneity(dat)), error = function(e) NULL)
    res <- as.data.table(res)
    if (!is.null(het) && nrow(het) > 0) {
      h <- as.data.table(het)[method == "Inverse variance weighted",
                              .(id.exposure, Q, Q_df)]
      res <- merge(res, h, by = "id.exposure", all.x = TRUE, sort = FALSE)
    } else {
      res[, `:=`(Q = NA_real_, Q_df = NA_real_)]
    }
    res[, pheno := ph]
    rows[[ph]] <- res
  }
  r <- rbindlist(rows, fill = TRUE)
  ## Wald rows have no Q; IVW rows get Q-inflated SE; Wald keeps its SE.
  r[, phi := pmax(1, Q / Q_df)]
  r[is.na(phi) | is.nan(phi), phi := 1]
  r[, se_used := fifelse(method == "Inverse variance weighted", se * sqrt(phi), se)]
  r[, p_used := 2 * pnorm(-abs(b / se_used))]
  r[, .(taxa = uniqueN(ex$id.exposure), records = nrow(ex),
        pairs = uniqueN(ex$id.exposure) * length(PHENOS),
        pairs_any = uniqueN(paste(id.exposure, pheno)),
        pairs_ivw = uniqueN(paste(id.exposure, pheno)[method == "Inverse variance weighted"]),
        p05 = sum(p_used < 0.05, na.rm = TRUE),
        p01 = sum(p_used < 0.01, na.rm = TRUE))]
}

res <- rbindlist(lapply(c(1e-5, 1e-6, 5e-8), function(t) {
  z <- run_thr(t); z[, threshold := t]; z
}))
setcolorder(res, c("threshold", "taxa", "records", "pairs", "pairs_any",
                   "pairs_ivw", "p05", "p01"))
fwrite(res, file.path(OUT, "Table_S13_threshold_ladder.csv"))
print(res)