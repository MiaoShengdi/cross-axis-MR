## v36 physical-pruning window sensitivity (1, 5, 10, 20 Mb)
## Same primary estimator as MR_primary.csv: single-step Q-calibrated SE from
## ivw_mre() multiplied again by sqrt(max(1,Q/df)) (two-step Q inflation).
source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})

raw <- fread(file.path(DIR, "data/raw/MBG.allHits.p1e4.txt"))
need <- c("bac", "chr", "bp", "rsID", "ref.allele", "eff.allele", "beta", "SE", "P.weightedSumZ", "N")
stopifnot(all(need %in% names(raw)))

prep_exposure <- function(window_bp) {
  ex <- raw[P.weightedSumZ < P_THRESH & !is.na(beta) & !is.na(SE) & SE > 0 & !is.na(rsID) & rsID != ""]
  setnames(ex, c("bac","chr","bp","rsID","ref.allele","eff.allele","beta","SE","P.weightedSumZ","N"),
           c("id.exposure","chr.exposure","pos.exposure","SNP","other_allele.exposure","effect_allele.exposure",
             "beta.exposure","se.exposure","pval.exposure","samplesize.exposure"))
  ex[, exposure := sub("^[^.]+\\.", "", id.exposure)]
  ex[, exposure := sub("\\.id\\.[0-9]+$", "", exposure)]
  ex[, rank := sub("\\..*$", "", id.exposure)]
  ex[, eaf.exposure := NA_real_]
  ex[, `:=`(mr_keep.exposure = TRUE, pval_origin.exposure = "reported")]
  setorder(ex, id.exposure, pval.exposure)
  ex <- ex[, .SD[1], by = .(id.exposure, SNP)]
  prune_one <- function(d) {
    d <- d[order(pval.exposure, SNP)]
    keep <- integer(0)
    for (i in seq_len(nrow(d))) {
      if (!length(keep) ||
          all(d$chr.exposure[i] != d$chr.exposure[keep] |
              abs(d$pos.exposure[i] - d$pos.exposure[keep]) >= window_bp)) {
        keep <- c(keep, i)
      }
    }
    d[keep]
  }
  ex <- ex[, prune_one(.SD), by = id.exposure]
  setorder(ex, id.exposure, pval.exposure)
  ex[, `:=`(chr.exposure = NULL, pos.exposure = NULL, rank = NULL)]
  as.data.frame(ex)
}

hush <- function(code) {
  con <- file(nullfile(), open = "wt")
  sink(con); sink(con, type = "message")
  on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
  force(code)
}

run_window <- function(window_bp) {
  ex <- prep_exposure(window_bp)
  taxa <- unique(ex$id.exposure)
  zmat <- matrix(NA_real_, nrow = length(taxa), ncol = length(PHENOS), dimnames = list(taxa, PHENOS))
  nmat <- matrix(NA_integer_, nrow = length(taxa), ncol = length(PHENOS), dimnames = list(taxa, PHENOS))
  for (ph in PHENOS) {
    od <- fread(file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv")))
    out_dat <- format_data(as.data.frame(od), type = "outcome",
                           snp_col = "SNP", beta_col = "beta", se_col = "se",
                           effect_allele_col = "effect_allele", other_allele_col = "other_allele",
                           eaf_col = "eaf", pval_col = "pval")
    dat <- hush(harmonise_data(ex, out_dat, action = 2))
    dat <- dat[dat$mr_keep, ]
    if (!nrow(dat)) next
    for (tx in taxa) {
      d <- dat[dat$id.exposure == tx, ]
      if (!nrow(d)) next
      if (nrow(d) == 1L) {
        fit <- list(b = d$beta.outcome / d$beta.exposure,
                    se = d$se.outcome / abs(d$beta.exposure),
                    phi = 1)
      } else {
        fit <- ivw_mre(d$beta.exposure, d$se.exposure, d$beta.outcome, d$se.outcome)
      }
      ## ivw_mre returns the single-step (sqrt(phi)) calibrated SE.
      ## Apply the second sqrt(phi) factor used by MR_primary.csv.
      se_two <- fit$se * sqrt(fit$phi)
      zmat[tx, ph] <- fit$b / se_two
      nmat[tx, ph] <- nrow(d)
    }
  }
  ax <- AXIS_OF[colnames(zmat)]
  D_of <- function(m) {
    cm <- cor(m, method = "spearman", use = "pairwise.complete.obs")
    iu <- upper.tri(cm); same <- outer(ax, ax, "==")[iu]; r <- cm[iu]
    mean(r[same], na.rm=TRUE) - mean(r[!same], na.rm=TRUE)
  }
  obs <- D_of(zmat)
  cm <- cor(zmat, method = "spearman", use = "pairwise.complete.obs")
  iu <- upper.tri(cm); r <- cm[iu]
  set.seed(20261209)
  null <- vapply(seq_len(10000), function(i) {
    a <- sample(ax); s <- outer(a, a, "==")[iu]
    mean(r[s], na.rm=TRUE) - mean(r[!s], na.rm=TRUE)
  }, numeric(1))
  p <- (sum(null >= obs) + 1) / (length(null) + 1)
  pz <- 2 * pnorm(-abs(zmat))
  nvec <- as.vector(nmat)
  data.table(window_mb = window_bp / 1e6, n_taxa = nrow(zmat), n_records = nrow(ex),
             n_snps = uniqueN(ex$SNP), nsnp_median = median(nvec, na.rm=TRUE),
             nsnp_min = min(nvec, na.rm=TRUE), nsnp_max = max(nvec, na.rm=TRUE),
             n_lt5 = sum(nvec < 5, na.rm=TRUE), n_lt10 = sum(nvec < 10, na.rm=TRUE),
             pct_pairs_lt10 = 100 * mean(nvec < 10, na.rm=TRUE),
             D = obs, P_perm = p, n_pairs = sum(!is.na(zmat)),
             n_p05 = sum(pz < 0.05, na.rm=TRUE), n_p01 = sum(pz < 0.01, na.rm=TRUE),
             n_p001 = sum(pz < 0.001, na.rm=TRUE), min_p = min(pz, na.rm=TRUE))
}

dir.create(file.path(DIR, "02_results", "v36"), showWarnings = FALSE, recursive = TRUE)
res <- rbindlist(lapply(c(1e6, 5e6, 10e6, 20e6), function(w) {
  cat("window:", w / 1e6, "Mb\n")
  tryCatch(run_window(w), error = function(e) { message("ERR: ", conditionMessage(e)); NULL })
}))
fwrite(res, file.path(DIR, "02_results", "v36", "Table33_pruning_window_sensitivity_v36.csv"))
print(res)