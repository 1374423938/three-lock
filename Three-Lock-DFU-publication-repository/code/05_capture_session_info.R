# Script 05: capture the actual software environment after a successful run.
source("config/config.R")
dir.create(ENV_DIR, recursive = TRUE, showWarnings = FALSE)
sink(file.path(ENV_DIR, "sessionInfo.txt"))
cat("Generated: ", format(Sys.time(), tz = "UTC"), " UTC\n\n", sep = "")
print(sessionInfo())
sink()
if (requireNamespace("renv", quietly = TRUE)) {
  renv::snapshot(project = PROJECT_DIR, prompt = FALSE)
} else {
  message("Package 'renv' is not installed; sessionInfo.txt was generated, but renv.lock was not updated.")
}
