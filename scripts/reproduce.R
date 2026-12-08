# Reproduce the nine manuscript figures and six supplementary tables from saved results.
# Run from the repository root: Rscript --vanilla scripts/reproduce.R
# Outputs: output/figures/ and output/tables/. No model fitting is performed.
source("scripts/paths.R")

run <- function(script, label) {
  cat(label, "\n")
  log <- tempfile(pattern = label, fileext = ".log")
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("--vanilla", shQuote(file.path(PATHS$root, "scripts", script))),
                    stdout = log, stderr = log)
  if (status != 0L) {
    cat(paste(tail(readLines(log, warn = FALSE), 40), collapse = "\n"), "\n")
    stop(label, " failed.")
  }
  unlink(log)
}

run("simulation/grid_report.R", "Main Figure 1")
run("simulation/uniform_report.R", "Supplementary Figure S1 and Table S1")
run("simulation/estimation_report.R", "Supplementary Figures S2-S3 and Tables S3-S4")
run("simulation/multichain_report.R", "Supplementary Table S2")
run("simulation/zinbwave_report.R", "Supplementary Table S5")
run("simulation/comparison_signal_recovery.R", "Main Figure 2")
run("real_data/plot_preprocessing.R", "Supplementary Figure S4")
run("real_data/figures.R", "Main Figures 3-4, Supplementary Figure S5 and Table S6")

figures <- c("fig_main_sim_gridcheck.png", "fig_main_sim_signal_recovery.png",
             "fig_main_real_marker_signal.png", "fig_main_real_coclustering.png",
             "fig_supp_sim_prior_only.png", "fig_supp_sim_rank_selection.png",
             "fig_supp_sim_rank_pip.png", "fig_supp_prep_hvg.png",
             "fig_supp_real_biplot_umap.png")
tables <- c("tab_supp_S1_uniform.tex", "tab_supp_S2_multichain.tex",
            "tab_supp_S3_estimation.tex", "tab_supp_S4_additive.tex",
            "tab_supp_S5_structural_zeros.tex", "tab_supp_S6_markers.tex")
stopifnot(setequal(list.files(PATHS$figures, recursive = TRUE), figures),
          setequal(list.files(PATHS$tables, recursive = TRUE), tables))
cat("Complete: 9 figures in output/figures/ and 6 tables in output/tables/.\n")
