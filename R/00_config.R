## 00_config.R  --  shared paths and constants
## Run every script from the repository root:  Rscript R/03_run_mr.R
## Requires data.table for NCC; every other object here is base R.

DIR <- getwd()

OUT  <- file.path(DIR, "02_results")
FIG  <- file.path(DIR, "03_figures")
DAT  <- file.path(DIR, "data")
RAW  <- file.path(DAT, "raw")

for (d in c(OUT, FIG)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

## Exposures: 211 taxa (197 unique names), MiBioGen summary statistics
## Outcomes:  18 FinnGen R12 phenotypes, grouped into four axes
AXES <- list(
  Gut   = c("K11_IBS", "K11_IBD_STRICT", "K11_UC_STRICT2", "K11_CD_STRICT2", "K11_COELIAC"),
  Skin  = c("L12_ATOPIC", "L12_PSORIASIS", "L12_PSORI_VULG", "L12_URTICARIA",
            "L12_ACNE", "L12_ROSACEANAS"),
  Brain = c("F5_DEPRESSIO", "KRA_PSY_ANXIETY_EXMORE", "G6_MIGRAINE"),
  Metab = c("NAFLD", "CIRRHOSIS_BROAD", "T2D", "E4_OBESITY")
)
PHENOS <- unlist(AXES, use.names = FALSE)
AXIS_OF <- setNames(rep(names(AXES), lengths(AXES)), PHENOS)

SHORT <- c(K11_IBS = "IBS", K11_IBD_STRICT = "IBD", K11_UC_STRICT2 = "UC",
           K11_CD_STRICT2 = "CD", K11_COELIAC = "Coeliac",
           L12_ATOPIC = "Atopic", L12_PSORIASIS = "Psoriasis",
           L12_PSORI_VULG = "Psor. vulg.", L12_URTICARIA = "Urticaria",
           L12_ACNE = "Acne", L12_ROSACEANAS = "Rosacea",
           F5_DEPRESSIO = "Depression", KRA_PSY_ANXIETY_EXMORE = "Anxiety",
           G6_MIGRAINE = "Migraine", NAFLD = "NAFLD",
           CIRRHOSIS_BROAD = "Cirrhosis", T2D = "T2D", E4_OBESITY = "Obesity")

## Phenotype spectra: phenotypes that share clinical and genetic architecture.
## Used to separate "same axis" from "same spectrum".
SPECTRUM <- c(K11_IBD_STRICT = "IBD", K11_UC_STRICT2 = "IBD", K11_CD_STRICT2 = "IBD",
              K11_COELIAC = "Coeliac", K11_IBS = "IBS",
              L12_PSORIASIS = "PSO", L12_PSORI_VULG = "PSO", L12_ATOPIC = "Atopic",
              L12_URTICARIA = "Urticaria", L12_ACNE = "Acne", L12_ROSACEANAS = "Rosacea",
              F5_DEPRESSIO = "MOOD", KRA_PSY_ANXIETY_EXMORE = "MOOD", G6_MIGRAINE = "Migraine",
              NAFLD = "Liver", CIRRHOSIS_BROAD = "Liver", T2D = "Metabolic", E4_OBESITY = "Metabolic")

## Case and control counts of the 18 FinnGen R12 endpoints. Used for the
## control-sample overlap approximation (04b) and for the power calculation (06).
NCC <- data.table::data.table(
  pheno = PHENOS,
  ncase = c(13268, 10960, 7220, 2489, 5130,
            31245, 12760, 7912, 13990, 4617, 3232,
            59333, 56552, 26894,
            3504, 5545, 82878, 31499),
  nctrl = c(394725, 489388, 492160, 497622, 478189,
            432874, 482181, 482181, 482901, 476404, 476404,
            434831, 362304, 374605,
            496844, 494803, 403489, 468693)
)
NCC[, n_total := ncase + nctrl]
NCC[, n_eff := ncase * nctrl / n_total]

## Instrument selection
## 1e-5 is the threshold the archived matrix was built with: the largest p in
## 00_exposure/exposure_clean.csv is 9.9976e-06, and re-selecting from
## MBG.allHits.p1e4.txt at 1e-5 keeps all 211 taxa while 5e-8 keeps 27.
P_THRESH  <- 1e-5
CLUMP_R2  <- 0.001
CLUMP_KB  <- 10000

## Families excluded from the MiBioGen exposure set (unknown kingdom/order)
DROP_RANKS <- c("unknownfamily", "unknowngenus")

## Palette: four levels with distinct luminance, readable in greyscale
NAVY  <- "#24476B"
BRICK <- "#B04A3A"
TEAL  <- "#6FA0A8"
SAND  <- "#E3B04B"
AXCOL <- c(Gut = NAVY, Skin = BRICK, Brain = TEAL, Metab = SAND)

## ggplot theme used by every figure
theme_paper <- function(base = 8) {
  ggplot2::theme_classic(base_size = base, base_family = "sans") +
    ggplot2::theme(
      axis.line   = ggplot2::element_line(linewidth = 0.5, colour = "black"),
      axis.ticks  = ggplot2::element_line(linewidth = 0.5, colour = "black"),
      axis.ticks.length = grid::unit(1.3, "mm"),
      axis.text   = ggplot2::element_text(colour = "black", size = base),
      axis.title  = ggplot2::element_text(colour = "black", size = base + 0.5),
      legend.text = ggplot2::element_text(size = base),
      legend.title = ggplot2::element_blank(),
      legend.key.size = grid::unit(0.28, "cm"),
      legend.background = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(4, 8, 4, 4))
}

## ---------------------------------------------------------------------------
## Estimators shared by 03, 06b and the sensitivity scripts
## ---------------------------------------------------------------------------

## Multiplicative random-effects IVW with the Q scaling written out, so that
## the Q > df behaviour is explicit rather than hidden inside a package call.
ivw_mre <- function(b_exp, se_exp, b_out, se_out) {
  w <- 1 / se_out^2
  b <- sum(w * b_exp * b_out) / sum(w * b_exp^2)
  se_fixed <- sqrt(1 / sum(w * b_exp^2))
  q <- sum(w * (b_out - b * b_exp)^2)
  df <- length(b_exp) - 1
  phi <- if (df > 0 && q > df) q / df else 1
  se <- se_fixed * sqrt(phi)
  list(b = b, se = se, se_fixed = se_fixed, Q = q, Q_df = df,
       Q_p = if (df > 0) stats::pchisq(q, df, lower.tail = FALSE) else NA_real_,
       phi = phi, pval = 2 * stats::pnorm(-abs(b / se)), nsnp = length(b_exp))
}

## Trimmed IVW: drop the `drop` variants contributing most to Q, then refit.
ivw_trimmed <- function(b_exp, se_exp, b_out, se_out, drop = 3L) {
  if (drop >= length(b_exp)) return(NULL)
  keep <- rep(TRUE, length(b_exp))
  for (i in seq_len(drop)) {
    fit <- ivw_mre(b_exp[keep], se_exp[keep], b_out[keep], se_out[keep])
    resid <- b_out - fit$b * b_exp
    cand <- which(keep)
    keep[cand[which.max(abs(resid[keep]))]] <- FALSE
  }
  ivw_mre(b_exp[keep], se_exp[keep], b_out[keep], se_out[keep])
}

## Odds ratio with a 95% confidence interval on the log scale
or_ci <- function(b, se, z = 1.959964) {
  data.table::data.table(OR = exp(b), OR_lci = exp(b - z * se), OR_uci = exp(b + z * se))
}

## Attach the organ axis from the phenotype code. 03_run_mr.R writes it, but a
## results table produced elsewhere may not carry it, and an absent column makes
## `axis` resolve to graphics::axis inside data.table - a confusing failure.
with_axis <- function(dt) {
  dt[, axis := AXIS_OF[pheno]]
  dt[]
}