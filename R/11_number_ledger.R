## 11_number_ledger.R  --  one row per number quoted in the manuscript
##
## Every quantity reported in the text is recomputed here from the deposited
## result tables, and the third column names the file it can be checked against.
## If a number in the manuscript and the ledger ever disagree, the manuscript is
## wrong: this file is generated, the text is not.
##
## Input : everything in 02_results/
## Output: 02_results/Table6G_number_ledger.csv, 02_results/63_final_number_check.txt

source("R/00_config.R")
suppressMessages(library(data.table))

get <- function(f) {
  p <- file.path(OUT, f)
  if (file.exists(p)) fread(p) else NULL
}
num <- function(x, d = 4) if (is.null(x) || !length(x) || all(is.na(x))) NA_real_ else round(as.numeric(x), d)

prim <- with_axis(get("MR_primary.csv"))
led <- list()
add <- function(quantity, value, source) {
  led[[length(led) + 1]] <<- data.table(quantity = quantity, value = value, source = source)
}

## ---------- design ----------------------------------------------------------
add("exposure-outcome pairs", nrow(prim), "MR_primary.csv")
add("taxa (entries)", uniqueN(prim$id.exposure), "MR_primary.csv")
add("taxa (unique names)", uniqueN(prim$exposure), "MR_primary.csv")
add("endpoints", uniqueN(prim$pheno), "MR_primary.csv")

## ---------- screening -------------------------------------------------------
n <- nrow(prim)
for (a in c(0.05, 0.01, 0.001)) {
  obs <- sum(prim$pval < a); exp_n <- n * a
  add(sprintf("pairs with P < %g", a), obs, "MR_primary.csv")
  add(sprintf("expected at P < %g", a), round(exp_n, 1), "binomial")
  add(sprintf("binomial P at %g", a),
      signif(binom.test(obs, n, a)$p.value, 3), "binom.test")
}
add("pairs with global FDR < 0.05", sum(prim$p_fdr_global < 0.05), "MR_primary.csv")
add("lambda_GC", num(median((prim$b / prim$se)^2, na.rm = TRUE) / qchisq(0.5, 1)), "MR_primary.csv")

## ---------- effect sizes ----------------------------------------------------
add("median OR", num(median(prim$OR)), "MR_primary.csv")
add("OR IQR low", num(quantile(prim$OR, .25)), "MR_primary.csv")
add("OR IQR high", num(quantile(prim$OR, .75)), "MR_primary.csv")
add("OR range", sprintf("%.3f-%.3f", min(prim$OR), max(prim$OR)), "MR_primary.csv")
add("share of OR below 1 (%)", num(100 * mean(prim$OR < 1), 1), "MR_primary.csv")

## ---------- heterogeneity ---------------------------------------------------
add("pairs with Q > df", sum(prim$Q > prim$Q_df), "MR_primary.csv")
prim[, I2 := fifelse(Q > 0, (Q - Q_df) / Q, 0)]
add("median I2", num(median(prim$I2, na.rm = TRUE), 3), "MR_primary.csv")
add("pairs with I2 > 0.5", sum(prim$I2 > 0.5, na.rm = TRUE), "MR_primary.csv")
## The random-effects standard error is sqrt(Q/df) times the fixed-effect one
## whenever Q exceeds its degrees of freedom, so the ratio follows from the table
## without going back to the variant-level files.
prim[, se_inflation := sqrt(pmax(Q / Q_df, 1))]
add("largest Q/df, i.e. standard-error inflation", num(max(prim$se_inflation, na.rm = TRUE), 2),
    "MR_primary.csv")
add("pair with the largest Q/df",
    paste(prim[which.max(se_inflation), paste(exposure, SHORT[pheno], sep = " -> ")]),
    "MR_primary.csv")

## ---------- instruments and power ------------------------------------------
add("median instruments per pair", median(prim$nsnp), "MR_primary.csv")
add("instrument range", sprintf("%d-%d", min(prim$nsnp), max(prim$nsnp)), "MR_primary.csv")
pw <- get("Table28_power.csv")
if (!is.null(pw)) {
  add("mdes80 median", num(median(pw$mdes80)), "Table28_power.csv")
  add("mdes80 range", sprintf("%.3f-%.3f", min(pw$mdes80), max(pw$mdes80)), "Table28_power.csv")
  add("median power", num(median(pw$power), 3), "Table28_power.csv")
  add("pairs reaching 80% power", sum(pw$powered), "Table28_power.csv")
}

## ---------- axis structure --------------------------------------------------
ax <- get("axis_test.csv")
if (!is.null(ax)) {
  add("within-axis mean correlation", num(ax$within), "axis_test.csv")
  add("between-axis mean correlation", num(ax$between), "axis_test.csv")
  add("D statistic", num(ax$D), "axis_test.csv")
  add("D permutation P", signif(ax$p_perm, 3), "axis_test.csv")
}
mt <- get("Table19_mantel.csv")
if (!is.null(mt)) {
  add("Mantel r", num(mt$r_mantel), "Table19_mantel.csv")
  add("Mantel P", signif(mt$p_mantel, 3), "Table19_mantel.csv")
}
sp <- get("Table22_spectrum_regression.csv")
if (!is.null(sp)) {
  both <- sp[model == "both"]
  add("axis coefficient, spectrum adjusted", num(both$beta_axis), "Table22_spectrum_regression.csv")
  add("axis P, spectrum adjusted", signif(both$p_axis, 3), "Table22_spectrum_regression.csv")
  add("spectrum coefficient, both terms", num(both$beta_spec), "Table22_spectrum_regression.csv")
  add("R2, both terms", num(both$r2), "Table22_spectrum_regression.csv")
}
dd <- get("Table21_D_decomposition.csv")
if (!is.null(dd)) {
  add("D after spectrum de-duplication", num(dd[scenario == "spectrum-deduplicated", D]),
      "Table21_D_decomposition.csv")
}
loo <- get("Table18_loo_spectrum.csv")
if (!is.null(loo)) {
  add("LOO R2 range", sprintf("%.3f-%.3f", min(loo$r2), max(loo$r2)),
      "Table18_loo_spectrum.csv")
  add("R2 with all six pairs removed", num(loo[dropped == "all six removed", r2]),
      "Table18_loo_spectrum.csv")
}

## ---------- overlap and recurrence -----------------------------------------
ov <- get("Table17b_overlap_summary.csv")
if (!is.null(ov)) {
  add("control overlap range", sprintf("%.3f-%.3f",
      ov[metric == "rho_min", value], ov[metric == "rho_max", value]),
      "Table17b_overlap_summary.csv")
  add("control overlap mean", num(ov[metric == "rho_mean", value], 3),
      "Table17b_overlap_summary.csv")
  add("Pearson r, overlap vs Z correlation", num(ov[metric == "pearson_r", value], 3),
      "Table17b_overlap_summary.csv")
  add("Spearman rho, overlap vs Z correlation", num(ov[metric == "spearman_rho", value], 3),
      "Table17b_overlap_summary.csv")
}
rc <- get("Table16_recurrence.csv")
if (!is.null(rc)) {
  add("taxa spanning two or more axes", rc[quantity == "taxa_spanning_two_or_more_axes", value],
      "Table16_recurrence.csv")
  add("expected taxa spanning axes", num(rc[quantity == "cross_null_mean", value], 1),
      "Table16_recurrence.csv")
  add("recurrence permutation P", signif(rc[quantity == "cross_p_permutation", value], 3),
      "Table16_recurrence.csv")
  add("within-axis recurring blocks", rc[quantity == "blocks_with_two_or_more", value],
      "Table16_recurrence.csv")
  add("expected within-axis blocks", num(rc[quantity == "within_null_mean", value], 1),
      "Table16_recurrence.csv")
  add("within-axis permutation P", signif(rc[quantity == "within_p_permutation", value], 3),
      "Table16_recurrence.csv")
}
wb <- get("Table16c_within_axis_recurrence.csv")
if (!is.null(wb)) {
  add("P<0.01 layer, taxa spanning axes", wb[quantity == "taxa_spanning_two_or_more_axes", value],
      "Table16c_within_axis_recurrence.csv")
  add("P<0.01 layer, expected taxa", num(wb[quantity == "cross_null_mean", value], 1),
      "Table16c_within_axis_recurrence.csv")
  add("P<0.01 layer, permutation P", signif(wb[quantity == "cross_p_permutation", value], 3),
      "Table16c_within_axis_recurrence.csv")
}

## ---------- colocalisation --------------------------------------------------
cl <- get("Table4_coloc.csv")
if (!is.null(cl)) {
  add("gene-pair rows with colocalisation", nrow(cl), "Table4_coloc.csv")
  add("median PP.H4", num(median(cl$PP.H4, na.rm = TRUE), 3), "Table4_coloc.csv")
  add("rows with PP.H4 > 0.5", sum(cl$PP.H4 > 0.5, na.rm = TRUE), "Table4_coloc.csv")
  add("rows with PP.H4 > 0.8", sum(cl$PP.H4 > 0.8, na.rm = TRUE), "Table4_coloc.csv")
}
cs <- get("Table7_coloc_sensitivity.csv")
if (!is.null(cs)) {
  add("PP.H4 > 0.8 at p12 = 1e-3", sum(cs[scenario == "p12=0.001", PP.H4 > 0.8], na.rm = TRUE),
      "Table7_coloc_sensitivity.csv")
  add("median PP.H4 at p12 = 1e-3",
      num(cs[scenario == "p12=0.001", median(PP.H4, na.rm = TRUE)], 3),
      "Table7_coloc_sensitivity.csv")
}

## ---------- robustness and reverse MR --------------------------------------
est <- get("Table8_robust_estimators.csv")
if (!is.null(est)) {
  add("pairs with weighted-mode estimate", sum(!is.na(est$b_mode_w)),
      "Table8_robust_estimators.csv")
  add("sign agreement, weighted mode (%)", num(100 * mean(est$same_dir_mode_w, na.rm = TRUE), 1),
      "Table8_robust_estimators.csv")
}
rev <- get("reverse_MR_results.csv")
if (!is.null(rev)) {
  add("reverse pairs estimable", sum(!is.na(rev$beta)), "reverse_MR_results.csv")
  add("reverse pairs nominally significant", sum(rev$p < 0.05, na.rm = TRUE),
      "reverse_MR_results.csv")
  add("reverse P range", sprintf("%.3f-%.3f", min(rev$p, na.rm = TRUE), max(rev$p, na.rm = TRUE)),
      "reverse_MR_results.csv")
}
pc <- get("Table15_positive_control.csv")
if (!is.null(pc)) {
  add("positive controls, all instruments, P < 0.05", sum(pc[instruments == "all instruments", pval] < 0.05),
      "Table15_positive_control.csv")
  add("positive controls, loci removed, P < 0.05",
      sum(pc[instruments == "pleiotropic loci removed", pval] < 0.05),
      "Table15_positive_control.csv")
}

ledger <- rbindlist(led)
fwrite(ledger, file.path(OUT, "Table6G_number_ledger.csv"))

txt <- c("== number ledger ==", sprintf("%-46s %-16s %s",
                                      ledger$quantity, as.character(ledger$value), ledger$source))
writeLines(txt, file.path(OUT, "63_final_number_check.txt"))
cat(paste(txt, collapse = "\n"), "\n")
