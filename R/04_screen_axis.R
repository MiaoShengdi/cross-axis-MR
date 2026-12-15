## 04_screen_axis.R  --  screening, axis structure, and the spectrum regression
## Input : 02_results/MR_primary.csv
## Output: matrix_Z.csv, axis_test.csv, null_H2.csv, Table22_spectrum_regression.csv,
##         Table21_D_decomposition.csv, Table21b_pair_level.csv

source("R/00_config.R")
suppressMessages(library(data.table))

prim <- with_axis(fread(file.path(OUT, "MR_primary.csv")))
prim[, z := b / se]

## The 24 pairs at P < 0.01 are the nominal set used by 05, 07 and 10.
fwrite(prim[pval < 0.01][order(pval)], file.path(OUT, "nominal_pairs.csv"))

## ---------- Z-score matrix: taxa x phenotypes -----------------------------
mz <- dcast(prim, id.exposure ~ pheno, value.var = "z")
mz <- as.data.frame(mz)
rownames(mz) <- mz$id.exposure
mz <- mz[, -1]
fwrite(data.table(id.exposure = rownames(mz), mz), file.path(OUT, "matrix_Z.csv"))

## ---------- pairwise correlations -----------------------------------------
cm <- cor(as.matrix(mz), method = "spearman", use = "pairwise.complete.obs")

pairs <- CJ(a = PHENOS, b = PHENOS)
pairs <- pairs[a != b]
pairs[, `:=`(ax_a = AXIS_OF[a], ax_b = AXIS_OF[b])]
pairs[, same_axis := ax_a == ax_b]
pairs[, same_spectrum := {
  sa <- SPECTRUM[a]; sb <- SPECTRUM[b]
  !is.na(sa) & !is.na(sb) & sa == sb
}]
pairs[, r := cm[cbind(a, b)]]
## Unordered pairs in the same order as upper.tri(); names, not positions,
## resolve the correlation so that column order cannot misalign the axis vector.
pairs_u <- pairs[a < b]

within  <- pairs[same_axis == TRUE,  mean(r, na.rm = TRUE)]
between <- pairs[same_axis == FALSE, mean(r, na.rm = TRUE)]
D <- within - between

## ---------- permutation null ----------------------------------------------
## One-sided by design: the alternative is D > 0. Same seed and rule as the
## archived run (R/v21/axis_null_v21.R, R/v22/D_sets_v22.R).
set.seed(20261209)
n_perm <- 10000
null <- numeric(n_perm)
axvec <- AXIS_OF[PHENOS]
## One value per unordered pair. Indexing the 306 ordered rows with a
## 153-length logical recycles and silently mispairs endpoints.
r_u <- pairs_u$r
for (i in seq_len(n_perm)) {
  perm <- setNames(sample(axvec), PHENOS)
  s <- perm[pairs_u$a] == perm[pairs_u$b]
  null[i] <- mean(r_u[s], na.rm = TRUE) - mean(r_u[!s], na.rm = TRUE)
}
p_perm <- (sum(null >= D) + 1) / (n_perm + 1)

fwrite(data.table(D_null = null), file.path(OUT, "null_H2.csv"))
fwrite(data.table(within = within, between = between, D = D, p_perm = p_perm,
                  n_pairs = nrow(pairs)),
       file.path(OUT, "axis_test.csv"))

## ---------- axis-level summary --------------------------------------------
ax_dt <- pairs[, .(within = mean(r[same_axis], na.rm = TRUE),
                   n_pairs = sum(same_axis)), by = ax_a]
setnames(ax_dt, "ax_a", "axis")
fwrite(ax_dt, file.path(OUT, "axis_summary.csv"))

## ---------- spectrum regression -------------------------------------------
## The joint model is the standard adjusted specification: same_axis plus
## same_spectrum. Because every same-spectrum pair also shares an axis, the
## spectrum coefficient is the increment over same-axis pairs that do not share
## a spectrum.
pairs[, same_axis_i := as.integer(same_axis)]
pairs[, same_spectrum := as.integer(same_spectrum)]
pairs[, axis_only := as.integer(same_axis_i == 1L & same_spectrum == 0L)]
## Rebuild after the indicator columns are added.
pairs_u <- pairs[a < b]

fit_ax <- lm(r ~ same_axis_i, data = pairs_u)
fit_sp <- lm(r ~ same_spectrum, data = pairs_u)
fit_bo <- lm(r ~ same_axis_i + same_spectrum, data = pairs_u)

spec <- data.table(
  model = c("axis only", "spectrum only", "both"),
  beta_axis = c(coef(fit_ax)["same_axis_i"], NA, coef(fit_bo)["same_axis_i"]),
  p_axis    = c(summary(fit_ax)$coef["same_axis_i", 4], NA,
                summary(fit_bo)$coef["same_axis_i", 4]),
  beta_spec = c(NA, coef(fit_sp)["same_spectrum"], coef(fit_bo)["same_spectrum"]),
  p_spec    = c(NA, summary(fit_sp)$coef["same_spectrum", 4],
                summary(fit_bo)$coef["same_spectrum", 4]),
  r2 = c(summary(fit_ax)$r.squared, summary(fit_sp)$r.squared,
         summary(fit_bo)$r.squared))
fwrite(spec, file.path(OUT, "Table22_spectrum_regression.csv"))

## ---------- de-duplicated sensitivity -------------------------------------
## The 153 phenotype pairs contain seven same-spectrum pairs (three IBD
## definitions, two psoriasis, two mood, two liver, two metabolic). Drop those
## pairs and redo the contrast, then permute the axis labels on the reduced set.
sp_of <- SPECTRUM[PHENOS]
is_dup_pair <- function(a, b) {
  sa <- SPECTRUM[a]; sb <- SPECTRUM[b]
  !is.na(sa) & !is.na(sb) & sa == sb
}
dup_flag <- mapply(is_dup_pair, pairs$a, pairs$b)
sub <- pairs[!dup_flag]
D_dedup <- mean(sub[same_axis == 1, r], na.rm = TRUE) -
           mean(sub[same_axis == 0, r], na.rm = TRUE)

set.seed(20261209)
null_dedup <- vapply(seq_len(10000), function(i) {
  perm <- sample(AXIS_OF[PHENOS])
  same <- perm[match(sub$a, PHENOS)] == perm[match(sub$b, PHENOS)]
  mean(sub$r[same], na.rm = TRUE) - mean(sub$r[!same], na.rm = TRUE)
}, numeric(1))
p_dedup <- (sum(null_dedup >= D_dedup) + 1) / 10001

fwrite(data.table(scenario = c("all 153 phenotype pairs", "seven same-spectrum pairs removed"),
                  n_pairs = c(nrow(pairs), nrow(sub)),
                  D = c(D, D_dedup),
                  p_perm = c(p_perm, p_dedup)),
       file.path(OUT, "Table21_D_decomposition.csv"))
fwrite(pairs, file.path(OUT, "Table21b_pair_level.csv"))

cat("D =", round(D, 4), " p =", p_perm, " D_dedup =", round(D_dedup, 4), "\n")
cat("axis beta", round(coef(fit_bo)["same_axis_i"], 4),
    " spectrum beta", round(coef(fit_bo)["same_spectrum"], 4), "\n")

## ---------- per-phenotype within- and between-axis correlation (Table S4D) --
## `code` is the FinnGen endpoint, `pheno` the readable label used in figures.
READABLE <- c(
  K11_IBS = "IBS", K11_IBD_STRICT = "IBD", K11_UC_STRICT2 = "UC",
  K11_CD_STRICT2 = "Crohn", K11_COELIAC = "Coeliac",
  L12_ATOPIC = "Atopic dermatitis", L12_PSORIASIS = "Psoriasis",
  L12_PSORI_VULG = "Psoriasis vulgaris", L12_URTICARIA = "Urticaria",
  L12_ACNE = "Acne", L12_ROSACEANAS = "Rosacea",
  F5_DEPRESSIO = "Depression", KRA_PSY_ANXIETY_EXMORE = "Anxiety",
  G6_MIGRAINE = "Migraine", NAFLD = "NAFLD", CIRRHOSIS_BROAD = "Cirrhosis",
  T2D = "T2D", E4_OBESITY = "Obesity"
)

per_ph <- rbindlist(lapply(PHENOS, function(p) {
  others <- setdiff(PHENOS, p)
  r <- cm[p, others]
  same <- AXIS_OF[others] == AXIS_OF[[p]]
  data.table(pheno = READABLE[[p]], code = p, axis = AXIS_OF[[p]],
             within = mean(r[same], na.rm = TRUE),
             between = mean(r[!same], na.rm = TRUE),
             max_within = max(r[same], na.rm = TRUE))
}))
per_ph[, `:=`(diff = within - between, dir_ok = within > between)]
fwrite(per_ph[order(axis, within)], file.path(OUT, "Table11_axis_consistency.csv"))

## ---------- Mantel test on the 18 x 18 correlation matrix ------------------
## Exploratory only: this test is not reported in the manuscript because the
## axis-label permutation in 04e answers the same question with the same null.
## Kept so the archived Table19 can be regenerated; 11_number_ledger.R reads it.
## One entry per unordered phenotype pair (153 off-diagonal cells), correlated
## with the same-axis indicator; the diagonal is excluded because it is 1 by
## construction. The null permutes the axis labels across phenotypes.
mantel_stat <- function(m, lab) {
  ut <- upper.tri(m)
  stats::cor(m[ut], as.numeric(outer(lab, lab, "==")[ut]))
}
lab_ph <- AXIS_OF[PHENOS]
cm_ph  <- cm[PHENOS, PHENOS]
r_mantel <- mantel_stat(cm_ph, lab_ph)
set.seed(20240102)
null_r <- vapply(seq_len(10000), function(i) {
  mantel_stat(cm_ph, sample(lab_ph))
}, numeric(1))
p_mantel <- (sum(null_r >= r_mantel) + 1) / 10001
fwrite(data.table(r_mantel = r_mantel, p_mantel = p_mantel),
       file.path(OUT, "Table19_mantel.csv"))
cat("Mantel r =", round(r_mantel, 4), " p =", p_mantel, "\n")

## ---------- leave-one-pair-out for the seven same-spectrum pairs (Table S4F)
sp_pairs <- pairs_u[same_spectrum == 1 & same_axis == 1, .(a, b)]
if (nrow(sp_pairs)) {
  loo <- rbindlist(lapply(seq_len(nrow(sp_pairs)), function(i) {
    drop_a <- sp_pairs$a[i]; drop_b <- sp_pairs$b[i]
    sub <- pairs_u[!(a == drop_a & b == drop_b) & !(a == drop_b & b == drop_a)]
    f <- lm(r ~ same_axis_i + same_spectrum, data = sub)
    data.table(dropped = paste(drop_a, drop_b, sep = " -> "),
               beta_spectrum = coef(f)["same_spectrum"],
               beta_axis = coef(f)["same_axis_i"],
               r2 = summary(f)$r.squared)
  }))
  ## With all seven same-spectrum pairs removed the spectrum indicator is
  ## constant, so the joint model is not identified. Report the axis-only fit
  ## and leave the spectrum coefficient empty rather than returning NA rows.
  keep_all <- !(paste(pairs_u$a, pairs_u$b) %in%
                  c(paste(sp_pairs$a, sp_pairs$b), paste(sp_pairs$b, sp_pairs$a)))
  f_all <- lm(r ~ same_axis_i, data = pairs_u[keep_all])
  loo <- rbind(loo, data.table(dropped = "all seven removed",
                               beta_spectrum = NA_real_,
                               beta_axis = coef(f_all)["same_axis_i"],
                               r2 = summary(f_all)$r.squared))
  fwrite(loo, file.path(OUT, "Table18_loo_spectrum.csv"))
}