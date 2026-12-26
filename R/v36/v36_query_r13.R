suppressPackageStartupMessages({library(Rsamtools); library(data.table); library(GenomicRanges)})
root <- "E:/学弟的专刊投稿/cross_axis_MR/v36_第六轮修订版/_work36/R13"
q <- fread(file.path(root, "r13_forward_pc_querylist.csv"))
base <- "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_%s.gz"
outf <- file.path(root, "r13_forward_pc_values.csv")
if (file.exists(outf)) { cat("exists\n"); quit(save="no") }
res <- list()
for (ph in unique(q$endpoint)) {
  qq <- unique(q[endpoint == ph, .(chr, pos)])
  # one query per chromosome with all single-position ranges
  chunks <- list(); key <- list()
  for (ch in unique(qq$chr)) {
    pos <- sort(unique(qq[chr == ch]$pos))
    gr <- GRanges(seqnames = as.character(ch), ranges = IRanges(start = pos, end = pos))
    cat(ph, "chr", ch, "n", length(pos), "\n")
    r <- tryCatch(scanTabix(TabixFile(sprintf(base, ph)), param = gr)[[1]], error = function(e) {message("ERR ", ph, " ", e$message); character(0)})
    if (length(r)) {
      d <- fread(text = paste(r, collapse = "\n"), header = FALSE, sep = "\t", quote = "")
      setnames(d, c("chr","pos","ref","alt","rsid","nearest","pval","mlogp","beta","se","af_alt","af_cases","af_ctrl"))
      d[, endpoint := ph]
      chunks[[length(chunks)+1]] <- d
    }
  }
  if (length(chunks)) res[[ph]] <- rbindlist(chunks, fill = TRUE)
  cat("  rows", if (length(chunks)) nrow(res[[ph]]) else 0, "\n")
  fwrite(rbindlist(res, fill = TRUE), outf)
}
all <- rbindlist(res, fill = TRUE)
fwrite(all, outf)
cat("TOTAL", nrow(all), "\n")
