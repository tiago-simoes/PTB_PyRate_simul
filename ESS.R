setwd("/workdir/PTB_PyRate_simul/")
source("../pt_diversity_rates/reusable_code/mcmc_logs_analyses_code/coda_final_2.R")
source("../pt_diversity_rates/reusable_code/mcmc_logs_analyses_code/coda_ess_diagnostics.R")

# Every Pyrate_mcmc_logs folder under Exact and Stageunc
log_dirs <- Sys.glob(file.path(c("Simulations_narrow", "Simulations_prolonged"), "outputs", "synapsida", c("exact", "stageunc"),
                               "sim*", "pyrate_mcmc_logs"))
log_dirs <- normalizePath(log_dirs)   # absolute paths, safer

for (d in log_dirs) {
  message("Processing: ", d)
  tryCatch({
    analyze_ess_diagnostics(d)
    analyze_mcmc(d)
  }, error = function(e) message("  FAILED: ", conditionMessage(e)))
}
