# Run from the repository root.
source("config/config.R")
source("code/01_scRNA_preprocessing.R")
source("code/02_macrophage_EMPIR.R")
if (RUN_ODE_MODEL) source("code/03_ODE_model.R")
source("code/04_export_publication_source_data.R")
if (requireNamespace("openxlsx", quietly = TRUE)) source("code/06_build_source_data_workbooks.R")
source("code/05_capture_session_info.R")
message("Pipeline finished. Review metadata/figure_manifest.csv and run code/99_validate_repository.R.")
