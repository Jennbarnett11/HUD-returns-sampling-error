# Run the full analysis from the project root. Main simulation (B = 5,000) takes
# about 1-2 minutes; set SRM_B=200 in the environment for a quick test.
for (f in c("01_read_data.R", "02_explore.R", "03_fit_models.R", "04_true_rates.R", "05_simulate.R",
           "06_sensitivity.R", "07_figures.R")) {
  cat("\n==========", f, "==========\n")
  system2("Rscript", file.path("R", f))
}
