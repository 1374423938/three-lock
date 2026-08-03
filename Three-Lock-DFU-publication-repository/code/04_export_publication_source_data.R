# Script 04: export stable source-data files for repository release.
# Update metadata/figure_manifest.csv to match the final manuscript panel numbering.
source("config/config.R")
source("code/00_utils.R")
load_required_packages(c("data.table"))

copy_checked <- function(source, destination) {
  if (!file.exists(source)) {
    warning("Missing expected source file: ", source)
    return(FALSE)
  }
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  file.copy(source, destination, overwrite = TRUE)
}

exports <- list(
  c(file.path(OUTDIR, "19_publication_exports", "global_umap_source_data.tsv.gz"),
    file.path(SOURCE_DATA_DIR, "Figure3", "global_umap_source_data.tsv.gz")),
  c(file.path(OUTDIR, "19_publication_exports", "celltype_composition_by_sample.tsv"),
    file.path(SOURCE_DATA_DIR, "Figure3", "celltype_composition_by_sample.tsv")),
  c(file.path(OUTDIR, "19_publication_exports", "qc_summary_by_sample.tsv"),
    file.path(SOURCE_DATA_DIR, "Supplementary_Figure1", "qc_summary_by_sample.tsv")),
  c(file.path(OUTDIR, "19_publication_exports", "global_cluster_annotation_map.tsv"),
    file.path(SOURCE_DATA_DIR, "Supplementary_Figure2", "global_cluster_annotation_map.tsv")),
  c(file.path(OUTDIR, "19_publication_exports", "macrophage_umap_EMPIR_source_data.tsv.gz"),
    file.path(SOURCE_DATA_DIR, "Figure3", "macrophage_umap_EMPIR_source_data.tsv.gz")),
  c(file.path(OUTDIR, "18_ODE_modeling", "ODE_model_fit_timecourse.tsv"),
    file.path(SOURCE_DATA_DIR, "Figure5", "ODE_model_fit_timecourse.tsv")),
  c(file.path(OUTDIR, "18_ODE_modeling", "ODE_observed_ordinal_states.tsv"),
    file.path(SOURCE_DATA_DIR, "Figure5", "ODE_observed_ordinal_states.tsv")),
  c(file.path(OUTDIR, "18_ODE_modeling", "ODE_parameter_set_envelope.tsv"),
    file.path(SOURCE_DATA_DIR, "Figure5", "ODE_parameter_set_envelope.tsv")),
  c(file.path(OUTDIR, "18_ODE_modeling", "ODE_intervention_timecourses.tsv"),
    file.path(SOURCE_DATA_DIR, "Figure5", "ODE_intervention_timecourses.tsv")),
  c(file.path(OUTDIR, "18_ODE_modeling", "ODE_treatment_timing_timecourses.tsv"),
    file.path(SOURCE_DATA_DIR, "Figure5", "ODE_treatment_timing_timecourses.tsv")),
  c(file.path(OUTDIR, "18_ODE_modeling", "sensitivity_local_summary_v2.txt"),
    file.path(SOURCE_DATA_DIR, "Figure6", "local_sensitivity_summary.tsv")),
  c(file.path(OUTDIR, "18_ODE_modeling", "PRCC_global_sensitivity_v2.txt"),
    file.path(SOURCE_DATA_DIR, "Figure6", "global_PRCC.tsv")),
  c(file.path(OUTDIR, "18_ODE_modeling", "profile_likelihood_raw.txt"),
    file.path(SOURCE_DATA_DIR, "Supplementary_Figure3", "profile_likelihood_raw.tsv")),
  c(file.path(OUTDIR, "18_ODE_modeling", "parameter_identifiability.txt"),
    file.path(SOURCE_DATA_DIR, "Supplementary_Figure3", "parameter_identifiability.tsv"))
)
status <- vapply(exports, function(x) copy_checked(x[1], x[2]), logical(1))
message(sum(status), "/", length(status), " source-data exports completed.")
write_checksum_manifest(SOURCE_DATA_DIR, file.path(SOURCE_DATA_DIR, "checksums_md5.tsv"))
