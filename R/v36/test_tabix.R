suppressPackageStartupMessages(library(Rsamtools))
u <- "https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_T2D.gz"
t0 <- Sys.time()
res <- tryCatch(scanTabix(TabixFile(u), param=GRanges("1", IRanges(136616700, 136617000))), error=function(e) e)
print(Sys.time()-t0); print(res)
