## 402c_alias_long.R — add Q/Q_df aliases (Cochran) to v12 long table
suppressMessages(library(data.table))
root <- "E:/学弟的专刊投稿/cross_axis_MR"
f <- file.path(root, "02_results/v12/MR_long.csv")
lg <- fread(f)
if (!"Q" %in% names(lg)) lg[, `:=`(Q = Q_ivw, Q_df = Q_df_ivw)]
fwrite(lg, f)
file.copy(f, file.path(root, "02_results/MR_long.csv"), overwrite = TRUE)
cat("long rows:", nrow(lg), " cols:", ncol(lg), "\n")
cat("has Q:", "Q" %in% names(lg), " has Q_rucker:", "Q_rucker" %in% names(lg), "\n")
