# Script 06: build the exact Excel source-data workbooks requested for submission.
# Run only after code/04_export_publication_source_data.R has completed successfully.
source("config/config.R")
source("code/00_utils.R")
load_required_packages(c("openxlsx", "data.table"))

read_source <- function(path) {
  assert_file(path, "Source-data table")
  data.table::fread(path, data.table = FALSE)
}

write_source_workbook <- function(path, sheets, metadata) {
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "README")
  openxlsx::writeData(wb, "README", metadata)
  openxlsx::setColWidths(wb, "README", cols = 1:ncol(metadata), widths = "auto")
  for (nm in names(sheets)) {
    safe_nm <- substr(gsub("[^A-Za-z0-9_ ]", "_", nm), 1, 31)
    openxlsx::addWorksheet(wb, safe_nm)
    openxlsx::writeDataTable(wb, safe_nm, sheets[[nm]], tableStyle = "TableStyleMedium2")
    openxlsx::freezePane(wb, safe_nm, firstRow = TRUE)
    openxlsx::setColWidths(wb, safe_nm, cols = 1:ncol(sheets[[nm]]), widths = "auto")
  }
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}

common_meta <- data.frame(
  field = c("Dataset", "Repository status", "Statistical unit", "Claim boundary"),
  value = c(
    "NCBI GEO GSE165816 and derived model outputs",
    "Generated from the frozen analysis release",
    "Sample for biological inference; cell for visualization; parameter set for model robustness",
    "Secondary analysis and exploratory hypothesis-generating modeling"
  )
)

write_source_workbook(
  file.path(SOURCE_DATA_DIR, "Figure3_source_data.xlsx"),
  list(
    Global_UMAP = read_source(file.path(SOURCE_DATA_DIR, "Figure3", "global_umap_source_data.tsv.gz")),
    Sample_Composition = read_source(file.path(SOURCE_DATA_DIR, "Figure3", "celltype_composition_by_sample.tsv")),
    Macrophage_UMAP_EMPIR = read_source(file.path(SOURCE_DATA_DIR, "Figure3", "macrophage_umap_EMPIR_source_data.tsv.gz"))
  ), common_meta
)

write_source_workbook(
  file.path(SOURCE_DATA_DIR, "Figure5_source_data.xlsx"),
  list(
    Observed_Ordinal_States = read_source(file.path(SOURCE_DATA_DIR, "Figure5", "ODE_observed_ordinal_states.tsv")),
    Model_Fit = read_source(file.path(SOURCE_DATA_DIR, "Figure5", "ODE_model_fit_timecourse.tsv")),
    Parameter_Envelope = read_source(file.path(SOURCE_DATA_DIR, "Figure5", "ODE_parameter_set_envelope.tsv")),
    Interventions = read_source(file.path(SOURCE_DATA_DIR, "Figure5", "ODE_intervention_timecourses.tsv")),
    Treatment_Timing = read_source(file.path(SOURCE_DATA_DIR, "Figure5", "ODE_treatment_timing_timecourses.tsv"))
  ), common_meta
)

write_source_workbook(
  file.path(SOURCE_DATA_DIR, "Figure6_source_data.xlsx"),
  list(
    Local_Sensitivity = read_source(file.path(SOURCE_DATA_DIR, "Figure6", "local_sensitivity_summary.tsv")),
    Global_PRCC = read_source(file.path(SOURCE_DATA_DIR, "Figure6", "global_PRCC.tsv"))
  ), common_meta
)

write_source_workbook(
  file.path(SOURCE_DATA_DIR, "Supplementary_Figure1_source_data.xlsx"),
  list(QC_By_Sample = read_source(file.path(SOURCE_DATA_DIR, "Supplementary_Figure1", "qc_summary_by_sample.tsv"))),
  common_meta
)

write_source_workbook(
  file.path(SOURCE_DATA_DIR, "Supplementary_Figure2_source_data.xlsx"),
  list(Annotation_Map = read_source(file.path(SOURCE_DATA_DIR, "Supplementary_Figure2", "global_cluster_annotation_map.tsv"))),
  common_meta
)

write_source_workbook(
  file.path(SOURCE_DATA_DIR, "Supplementary_Figure3_source_data.xlsx"),
  list(
    Profile_Likelihood = read_source(file.path(SOURCE_DATA_DIR, "Supplementary_Figure3", "profile_likelihood_raw.tsv")),
    Identifiability = read_source(file.path(SOURCE_DATA_DIR, "Supplementary_Figure3", "parameter_identifiability.tsv"))
  ), common_meta
)

message("Six source-data workbooks created in source_data/.")
