## 01_prepare_exposure.R  --  clean the MiBioGen exposure set
## Input : data/raw/MBG.allHits.p1e4.txt
## Output: 02_results/exposure_clean.csv, 02_results/instrument_cluster.csv

source("R/00_config.R")
suppressMessages(library(data.table))

raw <- fread(file.path(RAW, "MBG.allHits.p1e4.txt"))

## Column names follow the MiBioGen release. Adjust here if the source file
## uses different labels; nothing downstream depends on the original names.
setnames(raw,
         c("SNP", "exposure", "id.exposure", "effect_allele.exposure",
           "other_allele.exposure", "eaf.exposure", "beta.exposure", "se.exposure",
           "pval.exposure", "samplesize.exposure", "chr.exposure", "pos.exposure"),
         skip_absent = TRUE)

ex <- raw[pval.exposure < P_THRESH]
ex[, `:=`(chr.exposure = as.integer(chr.exposure),
          pos.exposure = as.integer(pos.exposure),
          samplesize.exposure = as.numeric(samplesize.exposure))]
ex <- ex[!is.na(beta.exposure) & !is.na(se.exposure) & se.exposure > 0]

## Drop palindromic SNPs with intermediate allele frequency. In this release
## eaf is missing, so all A/T and C/G pairs are removed rather than resolved.
pal <- function(a1, a2) {
  paste0(a1, a2) %in% c("AT","TA","CG","GC")
}
ex <- ex[!pal(effect_allele.exposure, other_allele.exposure)]

## One record per SNP within each taxon; keep the most significant.
setorder(ex, id.exposure, pval.exposure)
ex <- ex[, .SD[1], by = .(id.exposure, SNP)]

## Instrument count per taxon (used for the F-statistic summaries)
ex[, rank := frank(pval.exposure, ties.method = "first"), by = id.exposure]

fwrite(ex, file.path(OUT, "exposure_clean.csv"))

## Cluster table: how many taxa share each SNP. Heavy sharing indicates
## correlated instruments and is reported in Table S26.
cl <- ex[, .(n_taxa = uniqueN(id.exposure),
             taxa = paste(sort(unique(exposure)), collapse = ";")), by = SNP]
fwrite(cl, file.path(OUT, "instrument_cluster.csv"))

cat("taxa:", uniqueN(ex$id.exposure),
    " unique names:", uniqueN(ex$exposure),
    " SNPs:", uniqueN(ex$SNP), "\n")