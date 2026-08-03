# Shared utility functions.

load_required_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing required R packages: ", paste(missing, collapse = ", "),
      ". Install them before running the pipeline."
    )
  }
  invisible(lapply(packages, function(x) suppressPackageStartupMessages(library(x, character.only = TRUE))))
}

assert_file <- function(path, label = "file") {
  if (!file.exists(path)) stop(label, " not found: ", path)
  invisible(path)
}

assert_columns <- function(df, columns, label = "table") {
  missing <- setdiff(columns, colnames(df))
  if (length(missing) > 0) stop(label, " is missing columns: ", paste(missing, collapse = ", "))
  invisible(TRUE)
}

save_plot3 <- function(p, stem, w = 10, h = 7, dpi = 600) {
  dir.create(dirname(stem), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(paste0(stem, ".pdf"), plot = p, width = w, height = h, useDingbats = FALSE)
  ggplot2::ggsave(paste0(stem, ".png"), plot = p, width = w, height = h, dpi = dpi, bg = "white")
  ggplot2::ggsave(
    paste0(stem, ".tiff"), plot = p, width = w, height = h, dpi = dpi,
    device = "tiff", compression = "lzw", bg = "white"
  )
}

save_tbl_txt <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(data.table::as.data.table(df), file = path, sep = "\t", quote = FALSE, na = "NA")
}

safe_filename <- function(x) gsub("[^[:alnum:]_\\-]+", "_", x)

join_layers_if_needed <- function(obj, assay_use = "RNA") {
  Seurat::DefaultAssay(obj) <- assay_use
  if ("JoinLayers" %in% getNamespaceExports("SeuratObject")) {
    obj <- SeuratObject::JoinLayers(obj, assay = assay_use)
  } else if ("JoinLayers" %in% getNamespaceExports("Seurat")) {
    obj <- Seurat::JoinLayers(obj, assay = assay_use)
  }
  obj
}

filter_genes <- function(genes, obj) {
  present <- genes[genes %in% rownames(obj)]
  missing <- setdiff(genes, present)
  if (length(missing) > 0) message("Genes not detected: ", paste(missing, collapse = ", "))
  present
}

minmax_norm <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng)) || rng[2] == rng[1]) return(rep(0.5, length(x)))
  (x - rng[1]) / (rng[2] - rng[1])
}

theme_pub <- ggplot2::theme_classic(base_size = 14) +
  ggplot2::theme(
    panel.border = ggplot2::element_rect(fill = NA, colour = "black", linewidth = 0.4),
    axis.title = ggplot2::element_text(face = "bold"),
    plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
    legend.title = ggplot2::element_text(face = "bold"),
    strip.background = ggplot2::element_rect(fill = "grey95", colour = NA),
    strip.text = ggplot2::element_text(face = "bold")
  )

write_checksum_manifest <- function(directory, output_file) {
  files <- list.files(directory, recursive = TRUE, full.names = TRUE)
  files <- files[file.info(files)$isdir %in% FALSE]
  if (length(files) == 0) return(invisible(NULL))
  md5 <- tools::md5sum(files)
  manifest <- data.frame(
    file = substring(files, nchar(normalizePath(directory)) + 2),
    md5 = unname(md5),
    stringsAsFactors = FALSE
  )
  data.table::fwrite(manifest, output_file, sep = "\t")
  invisible(manifest)
}
