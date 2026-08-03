# Central configuration for the public analysis repository.
# Run all scripts from the repository root.

PROJECT_DIR <- normalizePath(Sys.getenv("THREELOCK_PROJECT_DIR", "."), mustWork = TRUE)
COUNTS_DIR <- file.path(PROJECT_DIR, "data", "raw_counts")
CLINIC_FILE <- file.path(PROJECT_DIR, "metadata", "sample_grouping.csv")
CLUSTER_ANNOTATION_FILE <- file.path(PROJECT_DIR, "metadata", "cluster_annotations.csv")
MACRO_ANNOTATION_FILE <- file.path(PROJECT_DIR, "metadata", "macrophage_cluster_annotations.csv")
OUTDIR <- file.path(PROJECT_DIR, "results")
SOURCE_DATA_DIR <- file.path(PROJECT_DIR, "source_data")
MODEL_DIR <- file.path(PROJECT_DIR, "model")
ENV_DIR <- file.path(PROJECT_DIR, "environment")

RANDOM_SEED <- 1234L
TARGET_GROUPS <- c("FS", "DFS", "DFU", "DFUH")
# IMPORTANT: define these abbreviations explicitly in metadata/sample_grouping.csv.
# In particular, verify whether DFU denotes non-healing DFU and DFUH denotes healing DFU.

QC_MIN_FEATURE <- 300L
QC_MAX_FEATURE <- 5000L
QC_MIN_COUNT <- 1000L
QC_MAX_COUNT_Q <- 0.97
QC_MAX_MT <- 10
QC_MAX_HB <- 3
N_PCS <- 30L
USE_DIMS <- 1:24
RESOLUTION <- 0.5
DE_LOGFC_GROUP <- 0.25
DE_LOGFC_CELLTYPE <- 0.10
DE_MIN_PCT <- 0.10
MIN_CELLS_TOTAL <- 20L
MIN_CELLS_GROUP <- 3L
GENES_TO_PLOT <- c("FIS1")

# Publication guardrails.
ALLOW_UNVERIFIED_ANNOTATION <- FALSE
RUN_OPTIONAL_AUCELL <- TRUE
RUN_OPTIONAL_MONOCLE3 <- TRUE
RUN_OPTIONAL_CELLCHAT <- TRUE
RUN_ODE_MODEL <- TRUE

# ODE settings. The state coordinate is ordinal and must not be described as real time.
STATE_ORDER <- c(FS = 0, DFS = 1, DFU = 2, DFUH = 3)
ODE_N_SAMPLES <- 10000L
ODE_N_TOP <- 100L
ODE_TREATMENT_STRENGTH <- 0.5
ODE_TREATMENT_START <- 1.5

set.seed(RANDOM_SEED)

result_dirs <- c(
  "01_qc", "02_dimred_cluster", "03_annotation", "04_group_DE",
  "05_celltype_DE", "06_composition", "07_gene_mapping", "08_rds",
  "09_tables", "10_macrophage", "11_EMPIR_scores", "12_correlation",
  "13_subclusters", "14_AUCell", "15_monocle3", "16_cellchat",
  "17_ODE_input", "18_ODE_modeling", "19_publication_exports"
)
for (d in result_dirs) dir.create(file.path(OUTDIR, d), recursive = TRUE, showWarnings = FALSE)
dir.create(SOURCE_DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(MODEL_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(ENV_DIR, recursive = TRUE, showWarnings = FALSE)
