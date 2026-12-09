## 02_prepare_outcomes.R  --  harmonise the 18 FinnGen outcomes to a common schema
## Input : data/raw/finngen/<PHENO>.csv.gz
## Output: 01_outcome_filtered/<PHENO>.csv  (chr, pos, other_allele,
##         effect_allele, SNP, beta, se, pval, eaf)

source("R/00_config.R")
suppressMessages(library(data.table))

OUTD <- file.path(DIR, "01_outcome_filtered")
if (!dir.exists(OUTD)) dir.create(OUTD, recursive = TRUE)

SRC <- file.path(RAW, "finngen")

for (ph in PHENOS) {
  f <- file.path(SRC, paste0(ph, ".csv.gz"))
  if (!file.exists(f)) f <- file.path(SRC, paste0(ph, ".csv"))
  if (!file.exists(f)) { message("missing: ", ph); next }

  d <- fread(f)
  ## FinnGen R12 summary statistics ship with these columns; rename defensively
  nm <- names(d)
  pick <- function(cands) { hit <- intersect(cands, nm); if (length(hit)) hit[1] else NA_character_ }
  m <- c(chr  = pick(c("#chrom","chr","chrom","CHR")),
         pos  = pick(c("pos","POS","bp")),
         oa   = pick(c("ref","other_allele","OA","alt")),
         ea   = pick(c("alt","effect_allele","EA")),
         snp  = pick(c("rsids","SNP","rsid","ID")),
         beta = pick(c("beta","BETA","beta.outcome")),
         se   = pick(c("sebeta","se","SE")),
         pval = pick(c("pval","P","p")),
         eaf  = pick(c("af_alt","eaf","AF","freq"))
  )
  if (any(is.na(m))) { message("unmapped column for ", ph, ": ",
                               paste(names(m)[is.na(m)], collapse = ",")); next }

  o <- d[, .(chr = get(m["chr"]), pos = get(m["pos"]), other_allele = get(m["oa"]),
             effect_allele = get(m["ea"]), SNP = get(m["snp"]),
             beta = get(m["beta"]), se = get(m["se"]),
             pval = get(m["pval"]), eaf = get(m["eaf"]))]
  o <- o[!is.na(SNP) & SNP != "" & !is.na(beta) & !is.na(se) & se > 0]
  o <- unique(o, by = "SNP")

  fwrite(o, file.path(OUTD, paste0(ph, ".csv")))
  cat(ph, nrow(o), "\n")
}