## 10_reverse_mr.R  --  reverse-direction MR for the nominal pairs
## Exposure: disease (FinnGen R12, full summary statistics, P < 5e-8)
## Outcome:  taxon abundance (MiBioGen harmonised files, GWAS Catalog)
##
## Inputs under data/raw/:
##   finngen_R12_<pheno>.gz                 full FinnGen R12 summary statistics
##   33462485-<GCST>-EFO_0007874.h.tsv.gz    MiBioGen harmonised file per taxon
## The taxon-to-GCST map is read from 02_results/nominal_taxa_gcst_exact.csv.
##
## Every file is read in one pass and filtered immediately: each FinnGen file
## holds ~21 million variants and each MiBioGen file 285-293 MB.

source("R/00_config.R")
suppressMessages({library(data.table); library(MendelianRandomization)})

REV_P    <- 5e-8        # instrument threshold on the disease side
PRUNE_KB <- 1000        # physical-distance pruning window (no LD panel available)
NOMINAL  <- read.csv(file.path(OUT, "nominal_pairs.csv"), stringsAsFactors = FALSE)

## Taxon -> GCST accession map. The accession is not derivable from the file
## name, so it is supplied as data/raw/taxon_gcst_map.csv with columns
## taxon,GCST (one row per taxon; see data/README.md).
MAP_FILE <- file.path(RAW, "taxon_gcst_map.csv")
MAP <- if (file.exists(MAP_FILE)) {
  m <- read.csv(MAP_FILE, stringsAsFactors = FALSE)
  if ("taxon" %in% names(m)) names(m)[names(m) == "taxon"] <- "exposure"
  m
} else {
  NULL
}

finngen_path <- function(ph) file.path(RAW, paste0("finngen_R12_", ph, ".gz"))

## ---------------------------------------------------------- stage A
## One pass per disease; keep genome-wide significant variants only.
extract_instruments <- function(ph) {
  f <- finngen_path(ph)
  if (!file.exists(f)) return(NULL)
  hdr  <- names(fread(f, nrows = 0, showProgress = FALSE))
  cols <- intersect(c("#chrom", "pos", "ref", "alt", "rsids", "pval", "beta", "sebeta"),
                    hdr)
  d <- fread(f, select = cols, showProgress = FALSE)
  d <- d[pval < REV_P]
  setnames(d, c("#chrom", "sebeta", "rsids"), c("chr", "se", "rsid"), skip_absent = TRUE)
  d[, .(chr, pos, ref, alt, rsid, beta, se, pval)]
}

dir.create(file.path(OUT, "rev_instruments"), showWarnings = FALSE)
for (ph in unique(NOMINAL$pheno)) {
  out <- file.path(OUT, "rev_instruments", paste0(ph, ".csv"))
  if (file.exists(out)) next
  d <- extract_instruments(ph)
  if (!is.null(d)) fwrite(d, out)
  message(ph, ": ", if (is.null(d)) 0 else nrow(d), " variants at P < ", REV_P)
}

## ---------------------------------------------------------- stage B
## 1 Mb physical-distance pruning replaces LD clumping: the OpenGWAS API is
## unreachable from this machine and no 1000 Genomes panel is available locally.
## The approximation keeps slightly more variants than r2 < 0.001 clumping.
prune_distance <- function(d, kb = PRUNE_KB) {
  pcol <- if ("pval" %in% names(d)) "pval" else "p"
  setorderv(d, pcol)
  keep <- logical(nrow(d))
  for (ch in unique(d$chr)) {
    idx <- which(d$chr == ch); sel <- integer(0)
    for (i in idx) {
      if (!length(sel) || all(abs(d$pos[i] - d$pos[sel]) >= kb * 1000L)) sel <- c(sel, i)
    }
    keep[sel] <- TRUE
  }
  d[keep]
}

## GWAS Catalog harmonised layout: rsid 1, effect allele 4, other allele 5,
## beta 17, se 18, p 19.
read_mibiogen <- function(gcst) {
  f <- file.path(RAW, paste0("33462485-", gcst, "-EFO_0007874.h.tsv.gz"))
  if (!file.exists(f)) return(NULL)
  d <- fread(f, select = c(1, 4, 5, 17, 18, 19), showProgress = FALSE)
  setnames(d, c("rsid", "ea", "oa", "beta", "se", "p"))
  d[, .(rsid, ea = toupper(ea), oa = toupper(oa), beta, se)]
}

dir.create(file.path(OUT, "rev_pruned"), showWarnings = FALSE)
dir.create(file.path(OUT, "rev_outcome"), showWarnings = FALSE)

for (ph in unique(NOMINAL$pheno)) {
  f <- file.path(OUT, "rev_instruments", paste0(ph, ".csv"))
  out <- file.path(OUT, "rev_pruned", paste0(ph, ".csv"))
  if (file.exists(out) || !file.exists(f)) next
  fwrite(prune_distance(fread(f)), out)
}

for (i in seq_len(nrow(NOMINAL))) {
  tax <- NOMINAL$exposure[i]; ph <- NOMINAL$pheno[i]
  out <- file.path(OUT, "rev_outcome", paste0(tax, "__", ph, ".csv"))
  if (file.exists(out)) next
  if (is.null(MAP)) next
  gcst <- MAP$GCST[match(tax, MAP$exposure)]
  pr   <- file.path(OUT, "rev_pruned", paste0(ph, ".csv"))
  if (is.na(gcst) || !file.exists(pr)) next
  a <- fread(pr); b <- read_mibiogen(gcst)
  if (is.null(b)) next
  m <- merge(a, b, by = "rsid", suffixes = c(".dis", ".tax"))
  if (nrow(m)) fwrite(m, out)
}

## The unknown-family label resolves to the same deposited summary statistics
## as unknown genus; alias the cached file when only the latter exists.
alias_f <- file.path(OUT, "rev_outcome", "unknownfamily__K11_IBD_STRICT.csv")
source_f <- file.path(OUT, "rev_outcome", "unknowngenus__K11_IBD_STRICT.csv")
if (!file.exists(alias_f) && file.exists(source_f)) file.copy(source_f, alias_f)

miss <- NOMINAL[!file.exists(file.path(OUT, "rev_outcome",
                paste0(NOMINAL$exposure, "__", NOMINAL$pheno, ".csv"))), ]
if (nrow(miss)) {
  stop(nrow(miss), " reverse-MR outcome file(s) absent; supply ", MAP_FILE,
       " and the raw summary statistics to rebuild them")
}

## ---------------------------------------------------------- stage C
## Harmonise on alleles and estimate (multiplicative random-effects IVW).
COMP <- c(A = "T", T = "A", C = "G", G = "C")

harmonise_rev <- function(m) {
  m <- m[!is.na(beta.tax) & !is.na(se.tax) & !is.na(beta.dis) & !is.na(se.dis)]
  m <- m[toupper(ref) %in% names(COMP) & toupper(alt) %in% names(COMP)]
  m <- m[!(toupper(ref) == COMP[toupper(alt)])]          # drop palindromic
  ## FinnGen beta is per alt allele; MiBioGen beta is per ea.
  ## same = ea matches alt and oa matches ref; swap = the reverse.
  m[, same := ea == toupper(alt) & oa == toupper(ref)]
  m[, swap := ea == toupper(ref) & oa == toupper(alt)]
  m <- m[same | swap]
  m[swap == TRUE, beta.tax := -beta.tax]
  m
}

res <- list()
for (i in seq_len(nrow(NOMINAL))) {
  tax <- NOMINAL$exposure[i]; ph <- NOMINAL$pheno[i]
  f <- file.path(OUT, "rev_outcome", paste0(tax, "__", ph, ".csv"))
  if (!file.exists(f)) next

  count_rows <- function(f) if (file.exists(f)) nrow(fread(f, select = 1L)) else NA_integer_
  n_raw <- count_rows(file.path(OUT, "rev_instruments", paste0(ph, ".csv")))
  n_prune <- count_rows(file.path(OUT, "rev_pruned", paste0(ph, ".csv")))
  d <- fread(f)
  ## Cached taxon files store MiBioGen beta/se only; attach the disease
  ## statistics from the pruned instrument file when the merge is absent.
  if (!"beta.dis" %in% names(d)) {
    setnames(d, c("beta", "se"), c("beta.tax", "se.tax"), skip_absent = TRUE)
    prf <- file.path(OUT, "rev_pruned", paste0(ph, ".csv"))
    insf <- if (file.exists(prf)) prf else file.path(OUT, "rev_instruments", paste0(ph, ".csv"))
    ins <- fread(insf, select = c("rsid", "beta", "se", "ref", "alt"))
    setnames(ins, c("beta", "se"), c("beta.dis", "se.dis"))
    d <- merge(d, ins, by = "rsid")
  }
  m <- harmonise_rev(d)
  n_h <- nrow(m)

  row <- data.table(id.exposure = NOMINAL$id.exposure[i],
                    exposure = tax, pheno = ph, n_instrument_raw = n_raw,
                    n_after_prune = n_prune, n_harmonised = n_h)
  if (n_h < 1) {
    res[[length(res) + 1]] <- cbind(row, data.table(
      method = NA_character_, beta = NA_real_, se = NA_real_, p = NA_real_,
      Q = NA_real_, Q_df = NA_integer_, Q_p = NA_real_,
      egger_beta = NA_real_, egger_se = NA_real_,
      egger_int = NA_real_, egger_int_p = NA_real_,
      sign_consistent = NA_integer_,
      F_median = NA_real_, F_min = NA_real_))
    next
  }

  bx <- m$beta.dis; sx <- m$se.dis; by <- m$beta.tax; sy <- m$se.tax
  Fs <- bx^2 / sx^2
  eg_beta <- NA_real_; eg_se <- NA_real_; eg_int <- NA_real_; eg_p <- NA_real_

  if (n_h == 1) {
    ## Wald ratio; a single variant carries no heterogeneity information.
    b  <- by[1] / bx[1]
    se <- sy[1] / abs(bx[1])
    Q  <- NA_real_; df <- NA_integer_
    method <- "Wald ratio"
  } else {
    w  <- 1 / (sy^2 / bx^2 + by^2 * sx^2 / bx^4)
    b  <- sum(w * by / bx) / sum(w)
    se_fix <- sqrt(1 / sum(w))
    Q  <- sum(w * (by / bx - b)^2)
    df <- n_h - 1
    se <- if (Q > df) se_fix * sqrt(Q / df) else se_fix   # same rule as the forward analysis
    method <- "IVW"
    if (n_h >= 3) {
      eg <- try(MendelianRandomization::mr_egger(MendelianRandomization::mr_input(
        bx = bx, bxse = sx, by = by, byse = sy)), silent = TRUE)
      if (!inherits(eg, "try-error")) {
        eg_beta <- eg@Estimate; eg_se <- eg@StdError.Est
        eg_int <- eg@Intercept; eg_p <- eg@Pvalue.Int
      }
    }
  }
  p <- 2 * pnorm(-abs(b / se))
  n_concordant <- sum(sign(bx) == sign(by))   # variants with matching effect signs

  res[[length(res) + 1]] <- cbind(row, data.table(
    method = method, beta = b, se = se, p = p, Q = Q, Q_df = df,
    Q_p = if (is.na(df)) NA_real_ else pchisq(Q, df, lower.tail = FALSE),
    egger_beta = eg_beta, egger_se = eg_se,
    egger_int = eg_int, egger_int_p = eg_p,
    sign_consistent = n_concordant,
    F_median = median(Fs), F_min = min(Fs)))
}

out <- rbindlist(res, fill = TRUE)
out[, lci := exp(beta - 1.96 * se)]
out[, uci := exp(beta + 1.96 * se)]

## Attach the forward estimate so the pair can be read side by side.
prim <- fread(file.path(OUT, "MR_primary.csv"))
prim <- unique(prim[, .(id.exposure, pheno, forward_OR = OR, forward_p = pval)])
out <- merge(out, prim,
             by = c("id.exposure", "pheno"), all.x = TRUE, sort = FALSE)

## Identical summary statistics entered under two labels count once.
out[, key := paste(signif(beta, 10), signif(se, 10), signif(p, 10))]
out[, distinct_estimate := ifelse(!duplicated(key), "yes", "no")]
out[, key := NULL]

fwrite(out, file.path(OUT, "TableS12_reverse_mr.csv"))
fwrite(out, file.path(OUT, "reverse_MR_results.csv"))
message("reverse MR: ", sum(!is.na(out$beta)), "/", nrow(out), " pairs estimable (",
        sum(out$method == "Wald ratio", na.rm = TRUE), " Wald); minimum P = ",
        signif(min(out$p, na.rm = TRUE), 3))
