## 06_robustness_power.R  --  instrument strength, pleiotropy, and power
## Input : 02_results/MR_primary.csv, 02_results/exposure_clean.csv
## Output: 02_results/Table28_power.csv, Table27_se_inflation_audit.csv,
##         Table26_instrument_independence.csv, 63_final_number_check.txt

source("R/00_config.R")
suppressMessages({
  library(data.table)
  library(TwoSampleMR)
})

prim <- with_axis(fread(file.path(OUT, "MR_primary.csv")))
ex   <- fread(file.path(OUT, "exposure_clean.csv"))

## ---------- per-SNP strength ----------------------------------------------
ex[, F_snp := (beta.exposure / se.exposure)^2]
fsum <- ex[, .(F_mean = mean(F_snp), F_min = min(F_snp), nsnp = .N),
           by = .(id.exposure, exposure)]

## ---------- power ---------------------------------------------------------
## Case/control counts come from 00_config.R (object NCC).
power_tab <- merge(prim[, .(id.exposure, exposure, pheno, axis, nsnp, b, se, pval, OR)],
                   fsum[, .(id.exposure, F_mean, F_min)], by = "id.exposure")
power_tab <- merge(power_tab, NCC[, .(pheno, ncase, nctrl, n_total, n_eff)], by = "pheno")

## R2 per SNP from the exposure GWAS itself: b^2 / (b^2 + se^2 * N)
ex2 <- merge(ex[, .(id.exposure, SNP, beta.exposure, se.exposure,
                    samplesize.exposure)],
             unique(ex[, .(id.exposure)]), by = "id.exposure")
r2 <- ex2[, .(r2 = sum(beta.exposure^2 /
                         (beta.exposure^2 + se.exposure^2 * samplesize.exposure),
                       na.rm = TRUE)),
          by = id.exposure]

power_tab <- merge(power_tab, r2, by = "id.exposure", all.x = TRUE)
power_tab[, se_theo := sqrt((1 - r2) / (n_eff * r2))]

## mdes80: smallest OR detectable with 80% power at alpha = 0.05 (two-sided)
power_tab[, mdes80 := exp((qnorm(0.975) + qnorm(0.80)) * se_theo)]
power_tab[, power  := pnorm(abs(b) / se_theo - qnorm(0.975)) +
                     pnorm(-abs(b) / se_theo - qnorm(0.975))]
power_tab[, powered := mdes80 <= exp(abs(b))]

## Power at a fixed, clinically small margin (OR 1.10), same two-sided alpha
power_tab[, power_or110 := pnorm(log(1.10) / se_theo - qnorm(0.975)) +
                            pnorm(-log(1.10) / se_theo - qnorm(0.975))]

fwrite(power_tab, file.path(OUT, "Table28_power.csv"))

## ---------- SE inflation audit --------------------------------------------
aud <- prim[, .(id.exposure, exposure, pheno, nsnp, Q, Q_df, se, se_inflation)]
aud[, se_fixed := se / sqrt(pmax(se_inflation, 1))]
aud[, mre_over_fixed := se / se_fixed]
fwrite(aud, file.path(OUT, "Table27_se_inflation_audit.csv"))

## ---------- instrument independence ---------------------------------------
ind <- ex[, .(n_taxa_sharing = uniqueN(id.exposure)), by = SNP]
ind <- ind[order(-n_taxa_sharing)]
fwrite(ind, file.path(OUT, "Table26_instrument_independence.csv"))

## ---------- QQ data for Figure 2A ------------------------------------------
qq <- data.table(
  expected = -log10(ppoints(nrow(prim))),
  observed = -log10(sort(prim$pval))
)
fwrite(qq, file.path(OUT, "qq_data.csv"))

## ---------- headline numbers ----------------------------------------------
n_pair <- nrow(prim)
n05 <- sum(prim$pval < 0.05); e05 <- n_pair * 0.05
n01 <- sum(prim$pval < 0.01); e01 <- n_pair * 0.01
n001 <- sum(prim$pval < 0.001); e001 <- n_pair * 0.001
lam <- median((prim$b / prim$se)^2, na.rm = TRUE) / qchisq(0.5, 1)

lines <- c(
  "== design ==",
  sprintf("pairs %d  taxa %d  unique names %d  phenotypes %d",
          n_pair, uniqueN(prim$id.exposure), uniqueN(prim$exposure), uniqueN(prim$pheno)),
  "",
  "== screening ==",
  sprintf("p<0.05  observed %d  expected %.1f  binom p = %.4f", n05, e05,
          binom.test(n05, n_pair, 0.05)$p.value),
  sprintf("p<0.01  observed %d  expected %.1f  binom p = %.4f", n01, e01,
          binom.test(n01, n_pair, 0.01)$p.value),
  sprintf("p<0.001 observed %d  expected %.1f  binom p = %.4f", n001, e001,
          binom.test(n001, n_pair, 0.001)$p.value),
  sprintf("min p = %.2e (%s -> %s)", min(prim$pval),
          prim[which.min(pval)]$exposure, prim[which.min(pval)]$pheno),
  sprintf("FDR<0.05 global %d   FDR<0.20 global %d",
          sum(prim$p_fdr_global < 0.05), sum(prim$p_fdr_global < 0.20)),
  sprintf("lambda_GC = %.4f", lam),
  "",
  "== effect size ==",
  sprintf("OR median %.4f  IQR %.4f-%.4f  range %.3f-%.3f",
          median(prim$OR), quantile(prim$OR, .25), quantile(prim$OR, .75),
          min(prim$OR), max(prim$OR)),
  sprintf("OR<1 proportion %.1f%%", 100 * mean(prim$OR < 1)),
  "",
  "== instruments ==",
  sprintf("nsnp median %d range %d-%d  nsnp<10 %d (%.1f%%)  nsnp<=5 %d",
          median(prim$nsnp), min(prim$nsnp), max(prim$nsnp),
          sum(prim$nsnp < 10), 100 * mean(prim$nsnp < 10), sum(prim$nsnp <= 5)),
  sprintf("Q>df %d / %d", sum(prim$Q > prim$Q_df), n_pair),
  sprintf("F per SNP min %.2f median %.2f", min(ex$F_snp), median(ex$F_snp)),
  sprintf("F_min per pair median %.2f  pairs with F_min<10: %d",
          median(fsum$F_min), sum(fsum$F_min < 10)),
  "",
  "== power ==",
  sprintf("mdes80 median %.3f range %.3f-%.3f",
          median(power_tab$mdes80), min(power_tab$mdes80), max(power_tab$mdes80)),
  sprintf("powered pairs %d (%.2f%%)  power median %.3f",
          sum(power_tab$powered), 100 * mean(power_tab$powered),
          median(power_tab$power)),
  sprintf("power at OR 1.10: median %.3f range %.3f-%.3f",
          median(power_tab$power_or110), min(power_tab$power_or110),
          max(power_tab$power_or110))
)

writeLines(lines, file.path(OUT, "62_instrument_power_check.txt"))
cat(paste(lines, collapse = "\n"), "\n")