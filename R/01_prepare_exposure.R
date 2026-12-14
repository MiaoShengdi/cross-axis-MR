## 01_prepare_exposure.R  --  clean and prune the MiBioGen exposure set
## Input : data/raw/MBG.allHits.p1e4.txt
## Output: 02_results/exposure_preclump.csv  (all P<1e-5 records)
##         02_results/exposure_clean.csv     (analytic instrument set)
##
## The instrument set is built by physical pruning, not by LD clumping. No
## single 1000 Genomes reference panel matches the 24 MiBioGen cohorts, and
## the IEU LD API is not reachable from this machine. For each taxon, variants
## are ordered by P and a variant is kept only when no previously kept variant
## lies on the same chromosome within 10 Mb. Records with a missing rsID are
## dropped; the archived set's ten "." placeholders are retained because they
## are part of the file that generated the matrix. This reproduces the archived
## analytic file exactly: 2,804 variant-taxon records, 2,204 distinct positions
## (2,194 unique rsIDs plus ten position-only records), 211 taxa. The archived file contains no within-taxon pair closer than 10 Mb,
## which is the signature of distance pruning rather than r² clumping.
##
## Physical pruning is cruder than r² clumping: it can retain variants in weak
## LD and it can discard independent variants that happen to lie close by. The
## paper treats this as a limitation (Section 4). Palindromic A/T and C/G
## variants are deliberately retained here and removed endpoint by endpoint by
## harmonise_data(action = 2), because MiBioGen reports no allele frequencies.

source("R/00_config.R")
suppressMessages(library(data.table))

raw_file <- file.path(RAW, "MBG.allHits.p1e4.txt")
if (!file.exists(raw_file)) stop("missing ", raw_file, " - see data/README.md")

raw <- fread(raw_file)
## MiBioGen release columns: bac, chr, bp, rsID, ref.allele, eff.allele,
## beta, SE, Z.weightedSumZ, P.weightedSumZ, N, Ncohorts.
need <- c("bac", "chr", "bp", "rsID", "ref.allele", "eff.allele",
          "beta", "SE", "P.weightedSumZ", "N")
if (!all(need %in% names(raw))) {
  stop("unexpected MiBioGen columns: ", paste(names(raw), collapse = ", "))
}

ex <- raw[P.weightedSumZ < P_THRESH]
ex <- ex[!is.na(beta) & !is.na(SE) & SE > 0]
ex <- ex[!is.na(rsID) & rsID != ""]
setnames(ex,
         c("bac", "chr", "bp", "rsID", "ref.allele", "eff.allele",
           "beta", "SE", "P.weightedSumZ", "N"),
         c("id.exposure", "chr.exposure", "pos.exposure", "SNP",
           "other_allele.exposure", "effect_allele.exposure",
           "beta.exposure", "se.exposure", "pval.exposure",
           "samplesize.exposure"))

## Readable taxon name: drop the rank prefix and the .id.<n> suffix.
ex[, exposure := sub("^[^.]+\\.", "", id.exposure)]
ex[, exposure := sub("\\.id\\.[0-9]+$", "", exposure)]
ex[, rank := sub("\\..*$", "", id.exposure)]
ex[, eaf.exposure := NA_real_]
ex[, `:=`(mr_keep.exposure = TRUE, pval_origin.exposure = "reported")]

## One record per SNP within each taxon; keep the most significant.
setorder(ex, id.exposure, pval.exposure)
ex <- ex[, .SD[1], by = .(id.exposure, SNP)]
fwrite(ex, file.path(OUT, "exposure_preclump.csv"))

## Greedy 10 Mb physical pruning within each taxon.
prune_one <- function(d) {
  d <- d[order(pval.exposure, SNP)]
  keep <- integer(0)
  for (i in seq_len(nrow(d))) {
    if (!length(keep) ||
        all(d$chr.exposure[i] != d$chr.exposure[keep] |
            abs(d$pos.exposure[i] - d$pos.exposure[keep]) >= 10e6)) {
      keep <- c(keep, i)
    }
  }
  d[keep]
}
ex <- ex[, prune_one(.SD), by = id.exposure]
setorder(ex, id.exposure, pval.exposure)
fwrite(ex, file.path(OUT, "exposure_clean.csv"))

cat("pre-pruning rows:", nrow(fread(file.path(OUT, "exposure_preclump.csv"))),
    " pruned rows:", nrow(ex),
    " unique SNPs:", uniqueN(ex$SNP),
    " taxa:", uniqueN(ex$id.exposure), "\n")