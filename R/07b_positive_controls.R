## 07b_positive_controls.R  --  three published taxon-disease associations, re-tested
##
## A pipeline that reports nothing can always be defended by claiming low power.
## The test that hurts is a positive control: associations that are established in
## the literature and should be recovered if the design works. Three are used.
##
##   1. Bifidobacterium      -> obesity        (children, case-control and cohort)
##   2. Escherichia/Shigella -> IBD            (dysbiosis marker, multiple cohorts)
##   3. Akkermansia          -> type 2 diabetes (mucin degrader, insulin sensitivity)
##
## Each is estimated twice: with all instruments, and after removing variants in
## the three host loci that drive much of the apparent microbiota signal and are
## known to be pleiotropic across immune and metabolic traits (LCT/MCM6, ABO,
## FUT2). The second estimate is the honest one for a causal claim.
##
## Input : 02_results/exposure_clean.csv, 01_outcome_filtered/<PHENO>.csv
## Output: 02_results/Table15_positive_control.csv,
##         02_results/Table15b_positive_control_snp.csv

source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})

## hg19 windows, wide enough to hold the LD block around each locus
PLEIO_REGIONS <- data.table(
  locus = c("LCT/MCM6", "ABO", "FUT2"),
  chr = c(2L, 9L, 19L),
  start = c(135700000L, 133250000L, 48680000L),
  end = c(136700000L, 133300000L, 48720000L)
)

CONTROLS <- data.table(
  taxon = c("Bifidobacterium", "Escherichia/Shigella", "Akkermansia"),
  pheno = c("E4_OBESITY", "K11_IBD_STRICT", "T2D"),
  expectation = c("higher abundance in lean children; lower after weight loss",
                  "expanded in ileal and colonic IBD",
                  "reduced in insulin-resistant and type 2 diabetic subjects")
)

EXF <- file.path(OUT, "exposure_clean.csv")
if (!file.exists(EXF)) EXF <- file.path(DIR, "00_exposure", "exposure_clean.csv")
ex <- fread(EXF)
ex[, `:=`(mr_keep.exposure = TRUE, pval_origin.exposure = "reported")]

in_region <- function(chr, pos) {
  any(PLEIO_REGIONS$chr == chr & pos >= PLEIO_REGIONS$start & pos <= PLEIO_REGIONS$end)
}

res <- list(); snp_out <- list()

for (i in seq_len(nrow(CONTROLS))) {
  tx <- CONTROLS$taxon[i]; ph <- CONTROLS$pheno[i]
  ## MiBioGen labels the genus "Escherichia.Shigella"; match on a normalised pattern
  pat <- gsub("/", ".", tx, fixed = TRUE)
  ids <- unique(ex[grepl(tolower(pat), tolower(exposure), fixed = TRUE), id.exposure])
  if (!length(ids)) { message("no instruments for ", tx); next }

  f <- file.path(DIR, "01_outcome_filtered", paste0(ph, ".csv"))
  if (!file.exists(f)) next
  o <- fread(f)
  setnames(o, c("SNP", "beta", "se", "pval", "effect_allele", "other_allele"),
                c("SNP", "beta.outcome", "se.outcome", "pval.outcome",
                  "effect_allele.outcome", "other_allele.outcome"))
  o[, `:=`(id.outcome = ph, outcome = ph, mr_keep.outcome = TRUE)]

  dat <- try(harmonise_data(ex[id.exposure %in% ids], o, action = 2), silent = TRUE)
  if (inherits(dat, "try-error") || !nrow(dat)) next
  dat <- dat[dat$mr_keep, ]

  ## per-variant Wald ratios, for the single-SNP decomposition
  dat$wald <- dat$beta.outcome / dat$beta.exposure
  snp_out[[length(snp_out) + 1]] <- data.table(
    taxon = tx, pheno = ph, SNP = dat$SNP, chr = dat$chr.exposure,
    pos = dat$pos.exposure, b_exp = dat$beta.exposure,
    b_out = dat$beta.outcome,
    wald_OR = exp(dat$wald),
    pleio_locus = mapply(in_region, dat$chr.exposure, dat$pos.exposure)
  )

  fit_all <- ivw_mre(dat$beta.exposure, dat$se.exposure,
                     dat$beta.outcome, dat$se.outcome)

  keep <- !mapply(in_region, dat$chr.exposure, dat$pos.exposure)
  fit_cln <- if (sum(keep) >= 3) {
    ivw_mre(dat$beta.exposure[keep], dat$se.exposure[keep],
            dat$beta.outcome[keep], dat$se.outcome[keep])
  } else NULL

  add <- function(fit, label) {
    if (is.null(fit)) return(NULL)
    data.table(taxon = tx, pheno = ph, axis = AXIS_OF[[ph]], instruments = label,
               nsnp = fit$nsnp, OR = exp(fit$b),
               lci = exp(fit$b - 1.96 * fit$se), uci = exp(fit$b + 1.96 * fit$se),
               pval = fit$pval, Q = fit$Q, Q_df = fit$Q_df,
               expectation = CONTROLS$expectation[i])
  }
  res[[length(res) + 1]] <- rbind(add(fit_all, "all instruments"),
                                  add(fit_cln, "pleiotropic loci removed"))
}

if (length(res)) fwrite(rbindlist(res, fill = TRUE),
                        file.path(OUT, "Table15_positive_control.csv"))
if (length(snp_out)) fwrite(rbindlist(snp_out, fill = TRUE),
                            file.path(OUT, "Table15b_positive_control_snp.csv"))

if (length(res)) {
  tt <- rbindlist(res, fill = TRUE)
  cl <- tt[instruments == "pleiotropic loci removed"]
  cat("positive controls with P < 0.05 after cleaning:",
      sum(cl$pval < 0.05), "of", nrow(cl), "\n")
  print(tt[, .(taxon, instruments, nsnp, OR = round(OR, 3),
               lci = round(lci, 3), uci = round(uci, 3), pval = signif(pval, 3))])
}
