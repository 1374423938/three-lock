# Script 02: macrophage re-clustering, EMPIR scoring and sample-level summaries.
source("config/config.R")
source("code/00_utils.R")
load_required_packages(c(
  "Seurat", "SeuratObject", "harmony", "dplyr", "ggplot2", "patchwork",
  "tibble", "scales", "ggrepel", "data.table", "ggrastr", "tidyr"
))
set.seed(RANDOM_SEED)
if (!exists("scRNA_harmony")) {
  annotated_rds <- file.path(OUTDIR, "08_rds", "scRNA_harmony_annotated_4groups.rds")
  assert_file(annotated_rds, "Annotated Seurat object")
  scRNA_harmony <- readRDS(annotated_rds)
}
MACRO_DIR <- file.path(OUTDIR, "10_macrophage")
############################################################
# 步骤 3：巨噬细胞提取与重聚类
############################################################

MACRO_CELLTYPES <- c("Macrophage")   # 你的全局注释标签

macro_cells <- colnames(scRNA_harmony)[scRNA_harmony$celltype %in% MACRO_CELLTYPES]
message("巨噬细胞总数：", length(macro_cells))
if (length(macro_cells) < 50) stop("巨噬细胞数量不足，请检查注释标签。")

macro <- subset(scRNA_harmony, cells = macro_cells)
macro$group <- factor(as.character(macro$group), levels = TARGET_GROUPS)

# 独立预处理
macro <- NormalizeData(macro) %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
  ScaleData(vars.to.regress = c("mt_percent","S.Score","G2M.Score")) %>%
  RunPCA(npcs = 30, verbose = TRUE)

# Harmony 去批次
macro <- RunHarmony(macro, group.by.vars = "orig.ident",
                    reduction = "pca", reduction.save = "harmony_macro")

# UMAP + 聚类
macro <- FindNeighbors(macro, reduction = "harmony_macro", dims = 1:15) %>%
  RunUMAP(reduction = "harmony_macro", dims = 1:15, reduction.name = "umap_macro") %>%
  FindClusters(resolution = 0.5)

macro$macro_clusters <- Idents(macro)

p1 <- DimPlot(macro, reduction = "umap_macro", group.by = "macro_clusters", label = TRUE) +
  theme_pub + ggtitle("Macrophage clusters")
p2 <- DimPlot(macro, reduction = "umap_macro", group.by = "group") +
  theme_pub + ggtitle("Macrophage by group")
save_plot3(p1 | p2, file.path(MACRO_DIR, "macro_umap_cluster_group"), w = 16, h = 7)

saveRDS(macro, file.path(OUTDIR, "08_rds", "macrophage_subset.rds"))

############################################################
# 步骤 3b：巨噬细胞功能亚群注释
############################################################

macro_subtype_markers <- list(
  Inflam_Mac   = c("IL1B", "TNF", "CXCL8", "CCL3", "CCL4", "IL6", 
                   "PTGS2", "NFKBIA", "FCN1", "S100A8"),
  Resident_Mac = c("LYVE1", "FOLR2", "CD163", "MRC1", "MAF", 
                   "STAB1", "F13A1", "SELENOP", "SLC40A1", "TIMD4"),
  SPP1_Mac     = c("SPP1", "FABP5", "APOE", "APOC1", "GPNMB", 
                   "TREM2", "CD9", "LGALS3", "CTSD", "MMP9"),
  Prolif_Mac   = c("MKI67", "TOP2A", "STMN1", "HMGB2", "CDK1", 
                   "PCNA", "TYMS", "RRM2", "BIRC5", "UBE2C"),
  IFN_Mac      = c("ISG15", "IFIT1", "IFIT3", "MX1", "IFI44L", 
                   "OAS1", "RSAD2", "IFI6", "CXCL10", "GBP1"),
  C1Q_Mac      = c("C1QA", "C1QB", "C1QC", "HLA-DRA", "HLA-DRB1", 
                   "CD74", "VSIG4", "AXL", "MERTK", "GAS6")
)

macro_subtype_markers <- lapply(macro_subtype_markers, function(genes) {
  genes[genes %in% rownames(macro)]
})
macro_subtype_markers <- macro_subtype_markers[sapply(macro_subtype_markers, length) >= 2]

message("=== 亚群注释基因集 ===")
for (nm in names(macro_subtype_markers)) {
  message("  ", nm, ": ", length(macro_subtype_markers[[nm]]), " genes")
}

# DotPlot 辅助判断
all_sub_markers <- unique(unlist(macro_subtype_markers))
p_dot_sub <- DotPlot(macro, features = all_sub_markers,
                     group.by = "macro_clusters") +
  RotatedAxis() + theme_pub + labs(x = NULL, y = NULL) +
  ggtitle("Macrophage subtype markers by cluster")
save_plot3(p_dot_sub, file.path(MACRO_DIR, "macro_subtype_marker_dotplot"), w = 45, h = 20)

# AddModuleScore 打分
for (st in names(macro_subtype_markers)) {
  macro <- AddModuleScore(macro, features = list(macro_subtype_markers[[st]]),
                          name = paste0("subscore_", st), seed = 1234)
}

subscore_cols <- grep("^subscore_", colnames(macro@meta.data), value = TRUE)

# 亚群得分 UMAP
score_plots <- lapply(subscore_cols, function(sc) {
  FeaturePlot(macro, features = sc, reduction = "umap_macro",
              min.cutoff = "q05", max.cutoff = "q95",
              order = TRUE, raster = TRUE, pt.size = 0.3) + theme_pub
})
p_score_all <- wrap_plots(score_plots, ncol = 3)
save_plot3(p_score_all, file.path(MACRO_DIR, "macro_subtype_scores_umap"), w = 18, h = 12)

# Cluster-level subtype assignment avoids assigning a biological subtype independently to every cell.
cluster_score_means <- macro@meta.data %>%
  dplyr::mutate(macro_clusters = as.character(macro_clusters)) %>%
  dplyr::group_by(macro_clusters) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(subscore_cols), mean), .groups = "drop")
score_matrix_cluster <- as.matrix(cluster_score_means[, subscore_cols, drop = FALSE])
colnames(score_matrix_cluster) <- gsub("^subscore_|1$", "", colnames(score_matrix_cluster))
auto_label <- colnames(score_matrix_cluster)[max.col(score_matrix_cluster, ties.method = "first")]
auto_map <- data.frame(
  cluster = cluster_score_means$macro_clusters,
  auto_subtype = auto_label,
  stringsAsFactors = FALSE
)
save_tbl_txt(auto_map, file.path(MACRO_DIR, "macrophage_cluster_auto_labels.tsv"))

if (file.exists(MACRO_ANNOTATION_FILE)) {
  reviewed_map <- data.table::fread(MACRO_ANNOTATION_FILE, data.table = FALSE)
  assert_columns(reviewed_map, c("cluster", "macro_subtype", "verification_status"), "macrophage annotation table")
  reviewed_map$cluster <- as.character(reviewed_map$cluster)
  missing_macro_clusters <- setdiff(unique(as.character(macro$macro_clusters)), reviewed_map$cluster)
  if (length(missing_macro_clusters) > 0) {
    stop("macrophage_cluster_annotations.csv is missing clusters: ", paste(missing_macro_clusters, collapse = ", "))
  }
  if (!ALLOW_UNVERIFIED_ANNOTATION && any(reviewed_map$verification_status != "VERIFIED")) {
    stop("Macrophage annotations are not fully VERIFIED. Review metadata/macrophage_cluster_annotations.csv first.")
  }
  subtype_lookup <- setNames(reviewed_map$macro_subtype, reviewed_map$cluster)
} else {
  if (!ALLOW_UNVERIFIED_ANNOTATION) {
    stop("metadata/macrophage_cluster_annotations.csv is required for the publication run.")
  }
  subtype_lookup <- setNames(auto_map$auto_subtype, auto_map$cluster)
}
macro$macro_subtype <- factor(unname(subtype_lookup[as.character(macro$macro_clusters)]))
if (anyNA(macro$macro_subtype)) stop("One or more macrophage clusters lack a subtype annotation.")

# 亚群可视化
p_subtype_umap <- DimPlot(macro, reduction = "umap_macro",
                          group.by = "macro_subtype", label = TRUE) +
  theme_pub + ggtitle("Macrophage subtypes")
p_subtype_group <- DimPlot(macro, reduction = "umap_macro",
                           group.by = "macro_subtype", split.by = "group",
                           ncol = 4, label = FALSE, pt.size = 0.3) +
  theme_pub + ggtitle("Macrophage subtypes by group")
save_plot3(p_subtype_umap,  file.path(MACRO_DIR, "macro_subtype_umap"), w = 10, h = 8)
save_plot3(p_subtype_group, file.path(MACRO_DIR, "macro_subtype_split_group"), w = 20, h = 7)

# 亚群组成统计
subtype_comp <- as.data.frame(table(group = macro$group, subtype = macro$macro_subtype))
subtype_comp <- subtype_comp %>% filter(Freq > 0) %>%
  group_by(group) %>% mutate(prop = Freq / sum(Freq)) %>% ungroup()
save_tbl_txt(subtype_comp, file.path(MACRO_DIR, "macro_subtype_composition.txt"))

p_comp_sub <- ggplot(subtype_comp, aes(x = group, y = prop, fill = subtype)) +
  geom_col(width = 0.78, color = "black", linewidth = 0.15) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  theme_pub + labs(x = NULL, y = "Proportion", title = "Macrophage subtype proportions")
save_plot3(p_comp_sub, file.path(MACRO_DIR, "macro_subtype_composition_bar"), w = 10, h = 8)

saveRDS(macro, file.path(OUTDIR, "08_rds", "macrophage_annotated.rds"))


############################################################
# 步骤 4：E/M/P/I/R 评分
############################################################

E_genes <- c("HIF1A","HMGB1","S100A8","S100A9","S100A12","AGER",
             "TLR2","TLR4","IL1B","TNF","IL6","NFKB1","RELA",
             "VEGFA","CXCL2","CXCL3")
M_genes_pos <- c("SLC2A1","HK2","HK3","PFKFB3","PKM","LDHA",
                 "SLC16A3","PDK1","ACOD1")
M_genes_neg <- c("SDHA","SDHB","IDH2","OGDH","CS","PPARGC1A","PPARGC1B")
P_genes <- c("KDM6B","KAT2A","KAT2B","BRD4","EZH2","DNMT3A",
             "HDAC9","SETDB1","ARID1A","SMARCA4")
I_genes <- c("NLRP3","CASP1","IL1B","TNF","CXCL8","CXCL10",
             "CCL2","CCL3","CCL4","NOS2","CD86","PTGS2","IL18")
R_genes <- c("ARG1","MRC1","CD163","IL10","TGFB1","MERTK",
             "STAB1","MSR1","FOLR2","LYVE1","MAF","PPARG")
filter_genes <- function(genes, obj) {
  genes[genes %in% rownames(obj)]
}
message("=== EMPIR 基因集过滤 ===")
message("E genes:");  E_use      <- filter_genes(E_genes, macro)
message("M+ genes:"); M_pos_use  <- filter_genes(M_genes_pos, macro)
message("M- genes:"); M_neg_use  <- filter_genes(M_genes_neg, macro)
message("P genes:");  P_use      <- filter_genes(P_genes, macro)
message("I genes:");  I_use      <- filter_genes(I_genes, macro)
message("R genes:");  R_use      <- filter_genes(R_genes, macro)

# 计算 Module Score
macro <- AddModuleScore(macro, features = list(E_use),      name = "E_score",     seed = 1234)
macro <- AddModuleScore(macro, features = list(M_pos_use),  name = "M_pos_score", seed = 1234)
macro <- AddModuleScore(macro, features = list(M_neg_use),  name = "M_neg_score", seed = 1234)
macro <- AddModuleScore(macro, features = list(P_use),      name = "P_score",     seed = 1234)
macro <- AddModuleScore(macro, features = list(I_use),      name = "I_score",     seed = 1234)
macro <- AddModuleScore(macro, features = list(R_use),      name = "R_score",     seed = 1234)

# M score = M_pos - M_neg
macro$M_score1 <- macro$M_pos_score1 - macro$M_neg_score1

# 归一化到 0-1

macro$E_norm <- minmax_norm(macro$E_score1)
macro$M_norm <- minmax_norm(macro$M_score1)
macro$P_norm <- minmax_norm(macro$P_score1)
macro$I_norm <- minmax_norm(macro$I_score1)
macro$R_norm <- minmax_norm(macro$R_score1)

scores       <- c("E_norm","M_norm","P_norm","I_norm","R_norm")
score_labels <- c("E (microenvironment)","M (metabolic lock)",
                  "P (epigenetic lock)","I (pro-inflammatory)","R (repair)")

# 4a. 小提琴图
vln_list <- lapply(seq_along(scores), function(i) {
  VlnPlot(macro, features = scores[i], group.by = "group", pt.size = 0) +
    theme_pub + ggtitle(score_labels[i]) +
    ylab("Normalized score") + xlab(NULL) + NoLegend()
})
p_vln_empir <- wrap_plots(vln_list, ncol = 5)
save_plot3(p_vln_empir, file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_violin_4groups"),
           w = 25, h = 6)

# 4b. UMAP 叠加评分
feat_list <- lapply(scores, function(sc) {
  FeaturePlot(macro, features = sc, reduction = "umap_macro",
              min.cutoff = "q05", max.cutoff = "q95",
              order = TRUE, raster = TRUE, pt.size = 0.3) + theme_pub
})
p_feat_empir <- wrap_plots(feat_list, ncol = 5)
save_plot3(p_feat_empir, file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_featureplot_umap"),
           w = 25, h = 6)

# 4c. 四组 FeaturePlot 分面
for (i in seq_along(scores)) {
  p_split <- FeaturePlot(macro, features = scores[i], reduction = "umap_macro",
                         split.by = "group",
                         min.cutoff = "q05", max.cutoff = "q95",
                         order = TRUE, raster = TRUE, pt.size = 0.3,
                         ncol = 4) & theme_pub
  save_plot3(p_split, file.path(OUTDIR, "11_EMPIR_scores",
                                paste0("EMPIR_", scores[i], "_split_by_group")),
             w = 20, h = 6)
}

# 4d. 箱线图
empir_meta <- macro@meta.data %>%
  select(group, E_norm, M_norm, P_norm, I_norm, R_norm) %>%
  tidyr::pivot_longer(cols = -group, names_to = "score", values_to = "value") %>%
  mutate(score = factor(score, levels = scores, labels = score_labels))

p_box <- ggplot(empir_meta, aes(x = group, y = value, fill = group)) +
  geom_boxplot(outlier.size = 0.3, width = 0.6) +
  facet_wrap(~ score, nrow = 1, scales = "free_y") +
  theme_pub + labs(x = NULL, y = "Normalized score") +
  ggtitle("E/M/P/I/R scores across four groups") + NoLegend()
save_plot3(p_box, file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_boxplot_4groups"),
           w = 25, h = 6)

# 4e. 保存单细胞评分表
save_tbl_txt(macro@meta.data %>%
               select(group, orig.ident, macro_clusters, macro_subtype,
                      E_norm, M_norm, P_norm, I_norm, R_norm),
             file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_scores_per_cell.txt"))

# ============================================================
# 4f. EMPIR 评分按亚群 x 组 交叉统计 <-- 插入位置在这里
# ============================================================
empir_subtype_group <- macro@meta.data %>%
  group_by(macro_subtype, group) %>%
  summarise(n = n(),
            across(all_of(scores), list(mean = mean, median = median, sd = sd),
                   .names = "{.col}_{.fn}"),
            .groups = "drop")
save_tbl_txt(empir_subtype_group,
             file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_by_subtype_and_group.txt"))

# 按亚群分面的 EMPIR 箱线图（四组着色）
empir_subtype_long <- macro@meta.data %>%
  select(group, macro_subtype, all_of(scores)) %>%
  tidyr::pivot_longer(cols = all_of(scores), names_to = "score", values_to = "value") %>%
  mutate(score = factor(score, levels = scores, labels = score_labels))

p_empir_subtype <- ggplot(empir_subtype_long,
                          aes(x = macro_subtype, y = value, fill = group)) +
  geom_boxplot(outlier.size = 0.2, width = 0.7, position = position_dodge(0.8)) +
  facet_wrap(~ score, nrow = 1, scales = "free_y") +
  theme_pub +
  labs(x = NULL, y = "Normalized score",
       title = "EMPIR scores by macrophage subtype and group") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot3(p_empir_subtype,
           file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_boxplot_subtype_x_group"),
           w = 28, h = 7)

# 亚群均值热图
empir_subtype_mean <- macro@meta.data %>%
  group_by(macro_subtype) %>%
  summarise(across(all_of(scores), mean), .groups = "drop")
save_tbl_txt(empir_subtype_mean,
             file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_mean_by_subtype.txt"))

heatmap_mat <- as.matrix(empir_subtype_mean[, -1])
rownames(heatmap_mat) <- empir_subtype_mean$macro_subtype
colnames(heatmap_mat) <- score_labels

hm_df <- as.data.frame(as.table(heatmap_mat)) %>%
  rename(subtype = Var1, score = Var2, value = Freq)
p_hm <- ggplot(hm_df, aes(x = score, y = subtype, fill = value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(value, 3)), size = 3.5) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0.5) +
  theme_pub + labs(x = NULL, y = NULL, fill = "Mean score",
                   title = "EMPIR profile by macrophage subtype") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot3(p_hm, file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_heatmap_by_subtype"),
           w = 10, h = 7)


############################################################
# 步骤 5：组间比较（统计检验）
############################################################

# 5a. Kruskal-Wallis
kw_results <- lapply(scores, function(sc) {
  kw <- kruskal.test(macro@meta.data[[sc]] ~ macro@meta.data$group)
  data.frame(score = sc, statistic = kw$statistic, p.value = kw$p.value)
}) %>% bind_rows()

# 5b. Wilcoxon 两两比较
pairs <- combn(TARGET_GROUPS, 2, simplify = FALSE)
wilcox_results <- lapply(scores, function(sc) {
  lapply(pairs, function(pair) {
    g1_vals <- macro@meta.data[[sc]][macro$group == pair[1]]
    g2_vals <- macro@meta.data[[sc]][macro$group == pair[2]]
    wt <- wilcox.test(g1_vals, g2_vals)
    data.frame(score = sc, group1 = pair[1], group2 = pair[2],
               W = wt$statistic, p.value = wt$p.value,
               median_g1 = median(g1_vals), median_g2 = median(g2_vals),
               effect = median(g1_vals) - median(g2_vals))
  }) %>% bind_rows()
}) %>% bind_rows()
wilcox_results$p.adj <- p.adjust(wilcox_results$p.value, method = "bonferroni")

save_tbl_txt(kw_results,     file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_KruskalWallis_cell_level_descriptive.tsv"))
save_tbl_txt(wilcox_results, file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_Wilcoxon_pairwise_cell_level_descriptive.tsv"))

# 5c. 汇总表
empir_summary <- macro@meta.data %>%
  group_by(group) %>%
  summarise(n_cells = n(),
            across(all_of(scores), list(mean = mean, median = median, sd = sd),
                   .names = "{.col}_{.fn}"),
            .groups = "drop")
save_tbl_txt(empir_summary, file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_group_summary.txt"))

# 5d. 亚群内组间比较
wilcox_subtype <- list()
for (st in levels(macro$macro_subtype)) {
  sub_st <- macro@meta.data %>% filter(macro_subtype == st)
  if (nrow(sub_st) < 20) next
  for (sc in scores) {
    for (pair in pairs) {
      g1_vals <- sub_st[[sc]][sub_st$group == pair[1]]
      g2_vals <- sub_st[[sc]][sub_st$group == pair[2]]
      if (length(g1_vals) < 3 || length(g2_vals) < 3) next
      wt <- tryCatch(wilcox.test(g1_vals, g2_vals), error = function(e) NULL)
      if (!is.null(wt)) {
        wilcox_subtype[[length(wilcox_subtype) + 1]] <- data.frame(
          subtype = st, score = sc,
          group1 = pair[1], group2 = pair[2],
          p.value = wt$p.value,
          median_g1 = median(g1_vals), median_g2 = median(g2_vals),
          effect = median(g1_vals) - median(g2_vals))
      }
    }
  }
}
if (length(wilcox_subtype) > 0) {
  wilcox_subtype_df <- bind_rows(wilcox_subtype)
  wilcox_subtype_df$p.adj <- p.adjust(wilcox_subtype_df$p.value, method = "BH")
  save_tbl_txt(wilcox_subtype_df,
               file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_Wilcoxon_within_subtype_cell_level_descriptive.tsv"))
}



# 5e. Sample-level summaries and inferential tests (preferred; biological replicate = sample).
empir_per_sample <- macro@meta.data %>%
  dplyr::mutate(group = factor(as.character(group), levels = TARGET_GROUPS)) %>%
  dplyr::group_by(orig.ident, group) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    dplyr::across(dplyr::all_of(scores),
                  list(mean = mean, median = median, sd = sd),
                  .names = "{.col}_{.fn}"),
    .groups = "drop"
  )
save_tbl_txt(empir_per_sample, file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_scores_per_sample.tsv"))

sample_kw <- lapply(scores, function(sc) {
  value_col <- paste0(sc, "_mean")
  fit <- stats::kruskal.test(empir_per_sample[[value_col]] ~ empir_per_sample$group)
  data.frame(score = sc, statistic = unname(fit$statistic), p_value = fit$p.value)
}) %>% dplyr::bind_rows() %>%
  dplyr::mutate(p_adjust_BH = stats::p.adjust(p_value, method = "BH"))
save_tbl_txt(sample_kw, file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_KruskalWallis_sample_level.tsv"))

sample_wilcox <- lapply(scores, function(sc) {
  value_col <- paste0(sc, "_mean")
  lapply(pairs, function(pair) {
    x <- empir_per_sample[[value_col]][empir_per_sample$group == pair[1]]
    y <- empir_per_sample[[value_col]][empir_per_sample$group == pair[2]]
    if (length(x) < 2 || length(y) < 2) return(NULL)
    fit <- suppressWarnings(stats::wilcox.test(x, y, exact = FALSE))
    data.frame(
      score = sc, group1 = pair[1], group2 = pair[2],
      n_samples_group1 = length(x), n_samples_group2 = length(y),
      W = unname(fit$statistic), p_value = fit$p.value,
      median_group1 = median(x), median_group2 = median(y),
      median_difference = median(x) - median(y)
    )
  }) %>% dplyr::bind_rows()
}) %>% dplyr::bind_rows()
if (nrow(sample_wilcox) > 0) {
  sample_wilcox$p_adjust_BH <- stats::p.adjust(sample_wilcox$p_value, method = "BH")
  save_tbl_txt(sample_wilcox, file.path(OUTDIR, "11_EMPIR_scores", "EMPIR_Wilcoxon_pairwise_sample_level.tsv"))
}

############################################################
# 步骤 6：相关性分析
############################################################

# 6a. 细胞水平 Spearman 相关性矩阵
score_mat <- macro@meta.data[, scores]
cor_mat   <- cor(score_mat, method = "spearman")
pval_mat  <- matrix(NA, 5, 5, dimnames = list(scores, scores))
for (i in 1:5) {
  for (j in 1:5) {
    if (i != j) {
      ct <- cor.test(score_mat[[i]], score_mat[[j]], method = "spearman")
      pval_mat[i, j] <- ct$p.value
    } else {
      pval_mat[i, j] <- 0
    }
  }
}

cor_df <- as.data.frame(as.table(cor_mat)) %>%
  rename(Score1 = Var1, Score2 = Var2, rho = Freq)
p_cor <- ggplot(cor_df, aes(Score1, Score2, fill = rho)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(rho, 2)), size = 4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1)) +
  theme_pub + labs(x = NULL, y = NULL, fill = "Spearman rho") +
  ggtitle("EMPIR score correlations (cell level)")
save_plot3(p_cor, file.path(OUTDIR, "12_correlation", "EMPIR_correlation_heatmap"),
           w = 8, h = 7)

save_tbl_txt(as.data.frame(cor_mat) %>% rownames_to_column("score"),
             file.path(OUTDIR, "12_correlation", "EMPIR_spearman_rho.txt"))
save_tbl_txt(as.data.frame(pval_mat) %>% rownames_to_column("score"),
             file.path(OUTDIR, "12_correlation", "EMPIR_spearman_pval.txt"))

# 6b. 反馈环散点图
feedback_pairs <- list(c("E_norm","M_norm"), c("M_norm","P_norm"),
                       c("P_norm","I_norm"), c("I_norm","E_norm"),
                       c("I_norm","R_norm"), c("E_norm","R_norm"))

scatter_list <- lapply(feedback_pairs, function(pair) {
  ggplot(macro@meta.data, aes(.data[[pair[1]]], .data[[pair[2]]], color = group)) +
    geom_point(size = 0.2, alpha = 0.4) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.8) +
    theme_pub + labs(x = pair[1], y = pair[2]) +
    ggtitle(paste0(pair[1], " vs ", pair[2]))
})
p_scatter <- wrap_plots(scatter_list, ncol = 3)
save_plot3(p_scatter, file.path(OUTDIR, "12_correlation", "EMPIR_feedback_scatterplots"),
           w = 18, h = 12)

# 6c. 分组相关性
group_cor_list <- lapply(TARGET_GROUPS, function(g) {
  sub_mat <- macro@meta.data[macro$group == g, scores]
  cr <- cor(sub_mat, method = "spearman")
  as.data.frame(as.table(cr)) %>%
    rename(Score1 = Var1, Score2 = Var2, rho = Freq) %>%
    mutate(group = g)
}) %>% bind_rows()
save_tbl_txt(group_cor_list, file.path(OUTDIR, "12_correlation", "EMPIR_correlation_by_group.txt"))


############################################################
# 步骤 7：巨噬细胞分亚群分析
############################################################

# 7a. cluster marker
DefaultAssay(macro) <- "RNA"
macro <- join_layers_if_needed(macro, assay_use = "RNA")
Idents(macro) <- "macro_clusters"

macro_markers <- FindAllMarkers(macro, assay = "RNA", only.pos = TRUE,
                                min.pct = 0.25, logfc.threshold = 0.25,
                                test.use = "wilcox")
if (!"gene" %in% colnames(macro_markers)) {
  macro_markers <- macro_markers %>% rownames_to_column("gene")
}
save_tbl_txt(macro_markers, file.path(OUTDIR, "13_subclusters", "macro_subcluster_markers.txt"))

macro_top10 <- macro_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE)
save_tbl_txt(macro_top10, file.path(OUTDIR, "13_subclusters", "macro_subcluster_top10.txt"))

p_heat <- DoHeatmap(macro, features = unique(macro_top10$gene)) + NoLegend()
save_plot3(p_heat, file.path(OUTDIR, "13_subclusters", "macro_subcluster_heatmap"), w = 16, h = 14)

# 7b. EMPIR 评分在亚群间比较
empir_by_cluster <- macro@meta.data %>%
  group_by(macro_clusters) %>%
  summarise(n = n(),
            across(all_of(scores), list(mean = mean, median = median), .names = "{.col}_{.fn}"),
            .groups = "drop")
save_tbl_txt(empir_by_cluster,
             file.path(OUTDIR, "13_subclusters", "EMPIR_by_macro_cluster.txt"))

vln_cluster_list <- lapply(seq_along(scores), function(i) {
  VlnPlot(macro, features = scores[i], group.by = "macro_clusters", pt.size = 0) +
    theme_pub + ggtitle(score_labels[i]) + NoLegend()
})
p_vln_cluster <- wrap_plots(vln_cluster_list, ncol = 5)
save_plot3(p_vln_cluster, file.path(OUTDIR, "13_subclusters", "EMPIR_violin_by_cluster"),
           w = 25, h = 6)

# 7c. 亚群在四组中的分布
tab_sub <- as.data.frame(table(group = macro$group, cluster = macro$macro_clusters))
tab_sub$Freq <- as.integer(tab_sub$Freq)
tab_sub <- tab_sub %>% filter(Freq > 0) %>%
  group_by(group) %>% mutate(prop = Freq / sum(Freq)) %>% ungroup()
save_tbl_txt(tab_sub, file.path(OUTDIR, "13_subclusters", "macro_subcluster_composition.txt"))

p_comp <- ggplot(tab_sub, aes(x = group, y = prop, fill = cluster)) +
  geom_col(width = 0.78, color = "black", linewidth = 0.15) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  theme_pub + labs(x = NULL, y = "Proportion", title = "Macrophage sub-cluster composition")
save_plot3(p_comp, file.path(OUTDIR, "13_subclusters", "macro_subcluster_composition_bar"),
           w = 10, h = 8)

# 7d. 亚群内四组两两差异
group_pairs <- combn(TARGET_GROUPS, 2, simplify = FALSE)
for (cl in unique(as.character(macro$macro_clusters))) {
  sub_cl <- subset(macro, subset = macro_clusters == cl)
  sub_cl <- join_layers_if_needed(sub_cl, assay_use = "RNA")
  gp_tab <- table(sub_cl$group)
  for (pair in group_pairs) {
    g1 <- pair[1]; g2 <- pair[2]
    g1_n <- ifelse(g1 %in% names(gp_tab), as.numeric(gp_tab[g1]), 0)
    g2_n <- ifelse(g2 %in% names(gp_tab), as.numeric(gp_tab[g2]), 0)
    if (ncol(sub_cl) < 20 || g1_n < 3 || g2_n < 3) next
    res <- tryCatch({
      FindMarkers(sub_cl, ident.1 = g1, ident.2 = g2,
                  group.by = "group", logfc.threshold = 0.10,
                  min.pct = 0.1, only.pos = FALSE, test.use = "wilcox")
    }, error = function(e) NULL)
    if (!is.null(res) && nrow(res) > 0) {
      res <- res %>% rownames_to_column("gene") %>%
        mutate(cluster = cl, contrast = paste0(g1, "vs", g2))
      save_tbl_txt(res, file.path(OUTDIR, "13_subclusters",
                                  paste0("DEG_cluster", safe_filename(cl), "_",
                                         g1, "vs", g2, ".txt")))
    }
  }
}

############################################################
# 步骤 8a：AUCell 通路活性评分
############################################################

if (RUN_OPTIONAL_AUCELL && requireNamespace("AUCell", quietly = TRUE)) {
  library(AUCell)
  
  genesets <- list(
    Glycolysis     = filter_genes(c("SLC2A1","HK2","HK3","PFKFB3","PKM","LDHA",
                                    "SLC16A3","PDK1","ENO1","GPI","ALDOA","TPI1",
                                    "GAPDH","PGK1","PGAM1"), macro),
    OXPHOS         = filter_genes(c("SDHA","SDHB","SDHC","SDHD","IDH2","OGDH","CS",
                                    "ACO2","FH","MDH2","NDUFA1","NDUFS1","UQCRC1",
                                    "COX5A","ATP5F1A"), macro),
    NLRP3_inflam   = filter_genes(c("NLRP3","CASP1","IL1B","IL18","PYCARD","GSDMD"), macro),
    NF_kB          = filter_genes(c("NFKB1","NFKB2","RELA","RELB","REL","NFKBIA",
                                    "NFKBIB","IKBKB","CHUK"), macro),
    M1_signature   = filter_genes(I_genes, macro),
    M2_signature   = filter_genes(R_genes, macro),
    Efferocytosis  = filter_genes(c("MERTK","TYRO3","AXL","GAS6","STAB1","CD36",
                                    "ANXA1"), macro),
    Epigenetic_act = filter_genes(c("KDM6B","KAT2A","KAT2B","BRD4","EP300",
                                    "CREBBP","SMARCA4"), macro)
  )
  genesets <- genesets[sapply(genesets, length) >= 3]
  
  expr_mat <- GetAssayData(macro, layer = "data")
  cells_rankings <- AUCell_buildRankings(expr_mat, plotStats = FALSE)
  cells_AUC <- AUCell_calcAUC(genesets, cells_rankings)
  
  auc_mat <- as.data.frame(t(getAUC(cells_AUC)))
  colnames(auc_mat) <- paste0("AUC_", colnames(auc_mat))
  macro <- AddMetaData(macro, auc_mat)
  
  auc_cols <- colnames(auc_mat)
  for (ac in auc_cols) {
    p_ac <- FeaturePlot(macro, features = ac, reduction = "umap_macro",
                        min.cutoff = "q05", max.cutoff = "q95",
                        order = TRUE, raster = TRUE, pt.size = 0.3) + theme_pub
    save_plot3(p_ac, file.path(OUTDIR, "14_AUCell", paste0(ac, "_umap")), w = 8, h = 7)
  }
  
  auc_vln_list <- lapply(auc_cols, function(ac) {
    VlnPlot(macro, features = ac, group.by = "group", pt.size = 0) +
      theme_pub + NoLegend()
  })
  p_auc_vln <- wrap_plots(auc_vln_list, ncol = 4)
  save_plot3(p_auc_vln, file.path(OUTDIR, "14_AUCell", "AUCell_violin_4groups"),
             w = 20, h = 5 * ceiling(length(auc_cols)/4))
  
  save_tbl_txt(macro@meta.data %>%
                 select(group, macro_clusters, macro_subtype, all_of(auc_cols)),
               file.path(OUTDIR, "14_AUCell", "AUCell_scores_per_cell.txt"))
  
  message("AUCell 分析完成。")
} else {
  message("AUCell 未安装，跳过。请运行 BiocManager::install('AUCell')")
}


############################################################
# 步骤 8b：Monocle3 伪时序分析
############################################################
if (RUN_OPTIONAL_MONOCLE3 && requireNamespace("monocle3", quietly = TRUE) &&
    requireNamespace("SeuratWrappers", quietly = TRUE)) {
  library(monocle3)
  library(SeuratWrappers)
  
  cds <- as.cell_data_set(macro)
  reducedDims(cds)$UMAP <- Embeddings(macro, "umap_macro")
  cds <- cluster_cells(cds)
  cds <- learn_graph(cds)
  
  # FS 组作为伪时序起点
  fs_cells <- colnames(macro)[macro$group == "FS"]
  if (length(fs_cells) > 0) {
    umap_coords <- Embeddings(macro, "umap_macro")
    fs_umap <- umap_coords[fs_cells, , drop = FALSE]
    root_cell <- fs_cells[which.min(fs_umap[, 1])]
    cds <- order_cells(cds, root_cells = root_cell)
    macro$pseudotime <- pseudotime(cds)
    
    p_pseudo <- FeaturePlot(macro, features = "pseudotime", reduction = "umap_macro",
                            order = TRUE, raster = TRUE, pt.size = 0.3) +
      scale_color_viridis_c() + theme_pub + ggtitle("Pseudotime (Monocle3)")
    save_plot3(p_pseudo, file.path(OUTDIR, "15_monocle3", "pseudotime_umap"), w = 8, h = 7)
    
    p_pseudo_box <- ggplot(macro@meta.data, aes(group, pseudotime, fill = group)) +
      geom_boxplot(outlier.size = 0.3) + theme_pub +
      labs(x = NULL, y = "Pseudotime", title = "Pseudotime by group") + NoLegend()
    save_plot3(p_pseudo_box, file.path(OUTDIR, "15_monocle3", "pseudotime_boxplot_group"),
               w = 8, h = 6)
    
    pseudo_empir <- macro@meta.data %>%
      select(pseudotime, group, all_of(scores)) %>%
      tidyr::pivot_longer(cols = all_of(scores), names_to = "score", values_to = "value") %>%
      mutate(score = factor(score, levels = scores, labels = score_labels))
    
    p_pseudo_empir <- ggplot(pseudo_empir, aes(pseudotime, value, color = group)) +
      geom_point(size = 0.1, alpha = 0.2) +
      geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
      facet_wrap(~ score, nrow = 1, scales = "free_y") +
      theme_pub + labs(x = "Pseudotime", y = "Normalized score") +
      ggtitle("EMPIR scores along pseudotime")
    save_plot3(p_pseudo_empir, file.path(OUTDIR, "15_monocle3", "EMPIR_along_pseudotime"),
               w = 25, h = 6)
  } else {
    warning("FS 组中无巨噬细胞，跳过伪时序。")
  }
  message("Monocle3 分析完成。")
} else {
  message("monocle3/SeuratWrappers 未安装，跳过步骤 8b。")
}

############################################################
# 步骤 8c：CellChat 细胞通讯分析
############################################################
if (RUN_OPTIONAL_CELLCHAT && requireNamespace("CellChat", quietly = TRUE)) {
  library(CellChat)
  
  cellchat_list <- list()
  for (g in TARGET_GROUPS) {
    sub_g <- subset(macro, subset = group == g)
    if (ncol(sub_g) < 30) {
      message("  ", g, " 组巨噬细胞太少，跳过 CellChat")
      next
    }
    sub_g$cellchat_label <- as.character(sub_g$macro_subtype)
    cc_obj <- createCellChat(sub_g, group.by = "cellchat_label")
    CellChatDB <- CellChatDB.human
    cc_obj@DB <- CellChatDB
    cc_obj <- subsetData(cc_obj)
    cc_obj <- identifyOverExpressedGenes(cc_obj)
    cc_obj <- identifyOverExpressedInteractions(cc_obj)
    cc_obj <- computeCommunProb(cc_obj, type = "triMean")
    cc_obj <- filterCommunication(cc_obj, min.cells = 5)
    cc_obj <- computeCommunProbPathway(cc_obj)
    cc_obj <- aggregateNet(cc_obj)
    cellchat_list[[g]] <- cc_obj
    net_df <- subsetCommunication(cc_obj)
    save_tbl_txt(net_df, file.path(OUTDIR, "16_cellchat",
                                   paste0("CellChat_communications_", g, ".txt")))
  }
  
  if (length(cellchat_list) >= 2) {
    cc_merged <- mergeCellChat(cellchat_list, add.names = names(cellchat_list))
    saveRDS(cc_merged, file.path(OUTDIR, "08_rds", "cellchat_merged_macro.rds"))
  }
  saveRDS(cellchat_list, file.path(OUTDIR, "08_rds", "cellchat_list_macro.rds"))
  message("CellChat 分析完成。")
} else {
  message("CellChat 未安装，跳过步骤 8c。")
}

############################################################
# Step 9: export ODE inputs using sample-level summaries
############################################################
# Cross-sectional groups are mapped to an ordinal state coordinate for qualitative modeling.
# This coordinate is not longitudinal time and must not be interpreted as patient progression.
empir_sample_for_ode <- macro@meta.data %>%
  dplyr::mutate(group = factor(as.character(group), levels = TARGET_GROUPS)) %>%
  dplyr::group_by(orig.ident, group) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    E = mean(E_norm), M = mean(M_norm), P = mean(P_norm),
    I = mean(I_norm), R = mean(R_norm),
    .groups = "drop"
  )
save_tbl_txt(empir_sample_for_ode, file.path(OUTDIR, "17_ODE_input", "ODE_EMPIR_per_sample.tsv"))

ode_input <- empir_sample_for_ode %>%
  dplyr::group_by(group) %>%
  dplyr::summarise(
    n_samples = dplyr::n(),
    E = mean(E), M = mean(M), P = mean(P), I = mean(I), R = mean(R),
    E_sd = sd(E), M_sd = sd(M), P_sd = sd(P), I_sd = sd(I), R_sd = sd(R),
    .groups = "drop"
  ) %>%
  dplyr::mutate(state_coordinate = unname(STATE_ORDER[as.character(group)])) %>%
  dplyr::arrange(state_coordinate)
save_tbl_txt(ode_input, file.path(OUTDIR, "17_ODE_input", "ODE_EMPIR_group_sample_means.tsv"))

ode_wide <- ode_input %>%
  dplyr::select(group, state_coordinate, E, M, P, I, R) %>%
  dplyr::rename(t = state_coordinate)
save_tbl_txt(ode_wide, file.path(OUTDIR, "17_ODE_input", "ODE_EMPIR_wide.tsv"))

ode_long <- ode_wide %>%
  tidyr::pivot_longer(cols = c(E, M, P, I, R), names_to = "variable", values_to = "value")
save_tbl_txt(ode_long, file.path(OUTDIR, "17_ODE_input", "ODE_EMPIR_long.tsv"))

# Cell-level values are exported for visualization/bootstrap only, not as independent biological replicates.
save_tbl_txt(
  macro@meta.data %>%
    dplyr::select(group, orig.ident, macro_clusters, macro_subtype,
                  E_norm, M_norm, P_norm, I_norm, R_norm),
  file.path(OUTDIR, "17_ODE_input", "ODE_EMPIR_single_cell_descriptive.tsv.gz")
)

ode_by_subtype <- macro@meta.data %>%
  dplyr::group_by(orig.ident, macro_subtype, group) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    E = mean(E_norm), M = mean(M_norm), P = mean(P_norm),
    I = mean(I_norm), R = mean(R_norm),
    .groups = "drop"
  ) %>%
  dplyr::mutate(state_coordinate = unname(STATE_ORDER[as.character(group)]))
save_tbl_txt(ode_by_subtype, file.path(OUTDIR, "17_ODE_input", "ODE_EMPIR_by_subtype_and_sample.tsv"))

# Publication-facing macrophage source data.
macro_umap <- Seurat::Embeddings(macro, "umap_macro")
macro_source <- data.frame(
  cell_id = colnames(macro),
  sample_id = as.character(macro$orig.ident),
  group = as.character(macro$group),
  macro_cluster = as.character(macro$macro_clusters),
  macro_subtype = as.character(macro$macro_subtype),
  UMAP_1 = unname(macro_umap[, 1]), UMAP_2 = unname(macro_umap[, 2]),
  E = macro$E_norm, M = macro$M_norm, P = macro$P_norm,
  I = macro$I_norm, R = macro$R_norm,
  stringsAsFactors = FALSE
)
save_tbl_txt(macro_source, file.path(OUTDIR, "19_publication_exports", "macrophage_umap_EMPIR_source_data.tsv.gz"))

# ---- 最终保存 ----
saveRDS(macro, file.path(OUTDIR, "08_rds", "macrophage_EMPIR_final.rds"))
message("Script 02 completed.")
