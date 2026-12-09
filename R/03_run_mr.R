## 03_run_mr.R  --  the full 211 x 18 design
## Input : 02_results/exposure_clean.csv ; 01_outcome_filtered/*.csv
## Output: 02_results/MR_long.csv   (one row per pair per method)
##         02_results/MR_primary.csv (inverse-variance weighted, random effects)

source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})

ex <- fread(file.path(OUT, "exposure_clean.csv"))

## TwoSampleMR wants the .exposure suffix and a chr/pos column in build 37;
## coordinates are only carried for reporting and are not used for matching.
ex[, `:=`(mr_keep.exposure = TRUE,
          pval_origin.exposure = "reported")]

out_list <- list()
res_list <- list()

for (ph in PHENOS) {
  f <- file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv"))
  if (!file.exists(f)) { message("skip ", ph); next }

  o <- fread(f)
  setnames(o, c("SNP","beta","se","pval","effect_allele","other_allele"),
              c("SNP","beta.outcome","se.outcome","pval.outcome",
                "effect_allele.outcome","other_allele.outcome"))
  o[, `:=`(id.outcome = ph, outcome = ph, mr_keep.outcome = TRUE)]

  dat <- try(harmonise_data(ex, o, action = 2), silent = TRUE)
  if (inherits(dat, "try-error")) { message("harmonise failed: ", ph); next }
  dat <- dat[dat$mr_keep, ]
  if (nrow(dat) == 0) next

  ## --- main estimate: multiplicative random effects IVW -------------------
  ## Implemented directly so that the Q > df behaviour is explicit.
  one <- function(d) {
    b  <- d$beta.exposure; se <- d$se.exposure
    bo <- d$beta.outcome;  so <- d$se.outcome
    w  <- 1 / so^2
    bx <- sum(w * b * bo) / sum(w * b^2)
    sx <- sqrt(1 / sum(w * b^2))
    q  <- sum(w * (bo - bx * b)^2)
    df <- nrow(d) - 1
    phi <- if (df > 0 && q > df) q / df else 1
    list(b = bx, se = sx * sqrt(phi), se_fixed = sx,
         Q = q, Q_df = df,
         pval = 2 * pnorm(-abs(bx / (sx * sqrt(phi)))),
         nsnp = nrow(d), phi = phi)
  }
  m <- one(dat)

  ## --- secondary estimators ------------------------------------------------
  sec <- try({
    r <- mr(dat, method_list = c("mr_egger_regression", "mr_weighted_median",
                                 "mr_weighted_mode"))
    as.data.table(r)
  }, silent = TRUE)

  egger <- if (!inherits(sec, "try-error")) {
    e <- sec[method == "MR Egger"]
    if (nrow(e)) e[1, .(egger_int = b_i, egger_int_p = pval_i)] else
      data.table(egger_int = NA_real_, egger_int_p = NA_real_)
  } else data.table(egger_int = NA_real_, egger_int_p = NA_real_)

  ## forward and reverse Steiger
  st <- try(steiger_filtering(dat), silent = TRUE)
  st_ok <- if (!inherits(st, "try-error") && "steiger_dir" %in% names(st))
    all(st$steiger_dir, na.rm = TRUE) else NA

  res_list[[ph]] <- cbind(
    data.table(id.exposure = unique(dat$id.exposure)[1],
               id.outcome = ph, outcome = ph,
               exposure = unique(dat$exposure)[1],
               pheno = ph, axis = AXIS_OF[[ph]],
               nsnp = m$nsnp, b = m$b, se = m$se, pval = m$pval,
               Q = m$Q, Q_df = m$Q_df,
               Q_pval = if (m$Q_df > 0) pchisq(m$Q, m$Q_df, lower.tail = FALSE) else NA,
               se_inflation = m$phi,
               steiger_ok = st_ok),
    egger)

  if (!inherits(sec, "try-error")) {
    sec[, `:=`(id.outcome = ph, pheno = ph, axis = AXIS_OF[[ph]])]
    out_list[[ph]] <- sec[, .(id.exposure, id.outcome, outcome, exposure, pheno, axis,
                              method = b, nsnp, b = estimate, se, pval)]
  }
  cat(ph, m$nsnp, round(m$b, 3), signif(m$pval, 3), "\n")
}

prim <- rbindlist(res_list, fill = TRUE)
prim[, `:=`(OR = exp(b),
            OR_lci = exp(b - 1.96 * se),
            OR_uci = exp(b + 1.96 * se))]
prim[, p_fdr_global := p.adjust(pval, method = "BH")]
prim[, p_fdr_within := p.adjust(pval, method = "BH"), by = pheno]

long <- rbindlist(out_list, fill = TRUE)
fwrite(long, file.path(OUT, "MR_long.csv"))
fwrite(prim, file.path(OUT, "MR_primary.csv"))

cat("pairs:", nrow(prim),
    " nominal p<0.05:", sum(prim$pval < 0.05),
    " fdr<0.05:", sum(prim$p_fdr_global < 0.05), "\n")