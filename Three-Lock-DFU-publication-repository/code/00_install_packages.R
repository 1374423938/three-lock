# Optional bootstrap installer. For the frozen publication environment, prefer renv.lock.
cran_packages <- c(
  "Seurat", "SeuratObject", "harmony", "data.table", "dplyr", "ggplot2",
  "patchwork", "tibble", "scales", "ggrepel", "tidyr", "ggrastr",
  "deSolve", "FME", "lhs", "openxlsx", "renv"
)
missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) install.packages(missing_cran)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
bioc_packages <- c("AUCell")
missing_bioc <- bioc_packages[!vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc) > 0) BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)

message("Optional packages monocle3, CellChat, and SeuratWrappers should be installed only if their analyses are used in the final manuscript.")
