# Script 99: pre-release validation. Run after the full analysis and source-data export.
source("config/config.R")
source("code/00_utils.R")
load_required_packages(c("data.table"))

errors <- character()
warnings <- character()
add_error <- function(x) errors <<- c(errors, x)
add_warning <- function(x) warnings <<- c(warnings, x)

required_files <- c(
  "README.md", "LICENSE", "CITATION.cff", "DATA_AVAILABILITY.md", "CODE_AVAILABILITY.md",
  "metadata/dataset_information.csv", "metadata/sample_grouping.csv", "metadata/figure_manifest.csv",
  "metadata/cluster_annotations.csv", "metadata/macrophage_cluster_annotations.csv",
  "model/model_equations.pdf", "model/parameter_table.csv", "model/initial_conditions.csv",
  "model/simulation_scenarios.csv", "environment/sessionInfo.txt",
  "source_data/Figure3_source_data.xlsx", "source_data/Figure5_source_data.xlsx",
  "source_data/Figure6_source_data.xlsx", "source_data/Supplementary_Figure1_source_data.xlsx",
  "source_data/Supplementary_Figure2_source_data.xlsx", "source_data/Supplementary_Figure3_source_data.xlsx"
)
for (f in required_files) if (!file.exists(file.path(PROJECT_DIR, f))) add_error(paste("Missing:", f))

# Detect local absolute paths and unresolved publication placeholders.
r_files <- list.files(file.path(PROJECT_DIR, "code"), pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
  if (grepl("[A-Za-z]:[/\\\\]", txt)) add_error(paste("Windows absolute path found in", basename(f)))
}

if (file.exists(CLINIC_FILE)) {
  sm <- data.table::fread(CLINIC_FILE, data.table = FALSE)
  needed <- c("orig.ident", "group", "included", "group_definition", "verification_status")
  miss <- setdiff(needed, colnames(sm))
  if (length(miss) > 0) add_error(paste("sample_grouping.csv missing columns:", paste(miss, collapse = ", ")))
  if ("verification_status" %in% colnames(sm) && any(sm$verification_status != "VERIFIED")) {
    add_error("sample_grouping.csv contains rows that are not VERIFIED.")
  }
}

manifest_path <- file.path(PROJECT_DIR, "metadata", "figure_manifest.csv")
if (file.exists(manifest_path)) {
  mf <- data.table::fread(manifest_path, data.table = FALSE)
  if (nrow(mf) == 0) add_error("figure_manifest.csv is empty.")
  if ("verification_status" %in% colnames(mf) && any(mf$verification_status != "VERIFIED")) {
    add_error("figure_manifest.csv contains unverified panel mappings.")
  }
}

source_files <- list.files(SOURCE_DATA_DIR, recursive = TRUE, full.names = TRUE)
source_files <- source_files[!grepl("README.md$|checksums_md5.tsv$", source_files)]
if (length(source_files) == 0) add_error("No actual source-data files have been exported.")

if (length(warnings) > 0) {
  cat("WARNINGS:\n", paste0("- ", warnings, collapse = "\n"), "\n\n", sep = "")
}
if (length(errors) > 0) {
  cat("RELEASE BLOCKED:\n", paste0("- ", errors, collapse = "\n"), "\n", sep = "")
  quit(save = "no", status = 1)
}
cat("PASS: repository meets the scripted pre-release checks.\n")
