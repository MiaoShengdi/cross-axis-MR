## run_all.R  --  run the whole pipeline in order
##
##   Rscript run_all.R            # everything
##   Rscript run_all.R 03 04      # only the scripts whose number starts with 03 or 04
##
## Each step is independent given the previous outputs, so a failed step can be
## fixed and re-run without repeating the expensive ones. Steps 10 and 11 need
## the raw MiBioGen harmonised files and the checked-in result tables, so they
## are skipped automatically when those inputs are absent.

args <- commandArgs(trailingOnly = TRUE)

steps <- c(
  "01_prepare_exposure.R",
  "02_prepare_outcomes.R",
  "03_run_mr.R",
  "04_screen_axis.R",
  "04b_sample_overlap.R",
  "04c_recurrence_null.R",
  "04d_degree_preserving.R",
  "04e_spectrum_permutation.R",
  "04f_spectrum_combinations.R",
  "04g_spectrum13_combinations.R",
  "04h_D_bootstrap.R",
  "04i_D_sets.R",
  "05_coloc.R",
  "06_robustness_power.R",
  "06b_alternative_estimators.R",
  "06c_equivalence.R",
  "06d_coloc_bf.R",
  "06e_outcome_only_baseline.R",
  "07_export_tables.R",
  "07b_positive_controls.R",
  "08a_fig1.R",
  "08b_fig2.R",
  "08c_fig3.R",
  "08d_fig4.R",
  "09_fig_supp.R",
  "10_reverse_mr.R",
  "11_number_ledger.R",
  "12_dedup_ledger.R",
  "99_session_info.R"
)

if (length(args)) {
  keep <- vapply(strsplit(steps, "_"), function(x) x[1] %in% args, logical(1))
  steps <- steps[keep]
}

for (s in steps) {
  f <- file.path("R", s)
  if (!file.exists(f)) { message("missing ", f); next }
  message("\n=== ", s, "  ", format(Sys.time(), "%H:%M:%S"), " ===")
  ok <- system2("Rscript", shQuote(f))
  if (ok != 0) {
    message("step failed: ", s, " (exit ", ok, ") - stopping")
    quit(status = ok)
  }
}

message("\nall steps finished; results in 02_results/, figures in 03_figures/")
