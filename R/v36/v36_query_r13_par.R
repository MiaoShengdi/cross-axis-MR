suppressPackageStartupMessages({library(Rsamtools); library(data.table); library(GenomicRanges); library(parallel)})
root <- "E:/学弟的专刊投稿/cross_axis_MR/v36_第六轮修订版/_work36/R13"
q <- fread(file.path(root, "r13_forward_pc_querylist.csv"))
base <- "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_%s.gz"
outf <- file.path(root, "r13_forward_pc_values.csv")
nw <- 10L
cl <- makeCluster(nw)
on.exit(stopCluster(cl))
worker <- function(ph, poss, base) {
  suppressPackageStartupMessages({library(Rsamtools); library(GenomicRanges); library(data.table)})
  tf <- TabixFile(sprintf(base, ph))
  out <- list()
  for (p in poss) {
    r <- tryCatch(scanTabix(tf, param = GRanges("X", IRanges(p, p))), error = function(e) NULL)
    # need chromosome: pass encoded "chr:pos" as character instead
    out[[length(out)+1]] <- r
  }
  out
}
# use tasks as chr|pos strings; reopen TF per worker, one loop per chr chunk
res <- list()
for (ph in unique(q$endpoint)) {
  qq <- unique(q[endpoint == ph, .(chr, pos)])
  tasks <- split(seq_len(nrow(qq)), cut(seq_len(nrow(qq)), nw))
  cat("==", ph, "n", nrow(qq), "\n"); flush.console()
  rr <- parLapply(cl, tasks, function(idx, ph, qq, base) {
    suppressPackageStartupMessages({library(Rsamtools); library(GenomicRanges); library(data.table)})
    tf <- TabixFile(sprintf(base, ph))
    out <- character(0)
    for (i in idx) {
      ch <- as.character(qq$chr[i]); p <- qq$pos[i]
      r <- tryCatch(scanTabix(tf, param = GRanges(ch, IRanges(p, p)))[[1]], error = function(e) character(0))
      if (length(r)) out <- c(out, r)
    }
    out
  }, ph, qq, base)
  lines <- unique(unlist(rr))
  if (length(lines)) {
    d <- fread(text = paste(lines, collapse = "\n"), header = FALSE, sep = "\t", quote = "")
    setnames(d, c("chr","pos","ref","alt","rsid","nearest","pval","mlogp","beta","sebeta","af_alt","af_cases","af_ctrl"))
    d[, endpoint := ph]
    res[[ph]] <- d
  }
  cat("  rows", if (is.null(res[[ph]])) 0 else nrow(res[[ph]]), "\n"); flush.console()
  fwrite(rbindlist(res, fill = TRUE), outf)
}
all <- rbindlist(res, fill = TRUE)
fwrite(all, outf)
cat("TOTAL", nrow(all), "\n")
