## 06c_equivalence.R -- TOST equivalence shares reported in 2.7 / 3.2
## Input : 02_results/MR_primary.csv
## Output: 02_results/Table20_equivalence.csv

source("R/00_config.R")
suppressMessages(library(data.table))

d <- fread(file.path(OUT, "MR_primary.csv"))
margins <- c(1.10, 1.15, 1.20)

tost <- function(b, se, m) {
  m <- log(m)
  # H0: b <= -m  vs  b > -m, and H0: b >= m vs b < m
  p_low  <- pnorm((-m - b) / se)
  p_high <- pnorm((b - m) / se)
  pmax(p_low, p_high)
}

res <- rbindlist(lapply(margins, function(m) {
  p <- mapply(function(b, se) tost(b, se, m), d$b, d$se)
  data.table(margin = m, n_pairs = nrow(d), n_equivalent = sum(p < 0.05),
             share = mean(p < 0.05))
}))
fwrite(res, file.path(OUT, "Table20_equivalence.csv"))
print(res)
