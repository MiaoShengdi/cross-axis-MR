## 99_session_info.R  --  record the exact environment the results were produced in
## Output: 02_results/session_info.txt

source("R/00_config.R")

pkgs <- c("TwoSampleMR", "ieugwasr", "MendelianRandomization", "coloc", "susieR",
          "data.table", "dplyr", "ggplot2", "patchwork", "cowplot", "magick")

lines <- c(
  paste("R", R.version.string),
  paste("platform:", R.version$platform),
  "",
  "package versions:",
  vapply(pkgs, function(p) {
    v <- tryCatch(as.character(utils::packageVersion(p)), error = function(e) "not installed")
    sprintf("  %-24s %s", p, v)
  }, character(1)),
  "",
  "sessionInfo():",
  capture.output(utils::sessionInfo())
)

writeLines(lines, file.path(OUT, "session_info.txt"))
cat(paste(lines[1:min(20, length(lines))], collapse = "\n"), "\n")
