# Script 01: scRNA-seq preprocessing, integration and broad cell annotation.
# Source basis: user-provided code_ode_001.txt, reorganized for public release.
source("config/config.R")
source("code/00_utils.R")
load_required_packages(c(
  "Seurat", "SeuratObject", "harmony", "data.table", "dplyr", "ggplot2",
  "patchwork", "tibble", "scales", "ggrepel", "tidyr"
))
set.seed(RANDOM_SEED)
assert_file(CLINIC_FILE, "Sample grouping table")
##############################
## 5. 读取原始矩阵并创建 Seurat 对象
##############################

setwd(PROJECT_DIR)                                                               # 将工作目录设置到项目根目录

samples <- list.files(COUNTS_DIR, pattern = "\\.csv(\\.gz)?$", full.names = FALSE) # 读取 counts 文件名，支持 csv 和 csv.gz
samples <- sort(samples)                                                          # 对样本文件名排序，保证运行顺序稳定

if (length(samples) == 0) {                                                       # 如果没有检测到表达矩阵文件
  stop("COUNTS_DIR 中未找到 .csv 或 .csv.gz 表达矩阵，请检查 COUNTS_DIR 路径。")      # 停止并提示检查路径
}

scRNAlist <- lapply(samples, function(pro) {                                      # 对每个样本文件循环创建 Seurat 对象
  message("正在读取样本文件：", pro)                                                # 在控制台显示当前读取的文件名
  ct <- data.table::fread(file.path(COUNTS_DIR, pro), data.table = FALSE)          # 读取单个表达矩阵
  rownames(ct) <- ct[, 1]                                                         # 将第一列基因名设置为行名
  ct <- ct[, -1, drop = FALSE]                                                     # 删除已经作为行名的第一列
  sample_id <- sub("\\.csv\\.gz$|\\.csv$", "", pro)                               # 去掉文件后缀，得到与 clinic$orig.ident 对应的样本 ID
  sce <- CreateSeuratObject(counts = ct,                                          # 使用表达矩阵创建 Seurat 对象
                            project = sample_id,                                  # 将样本 ID 写入 orig.ident
                            min.cells = 5,                                        # 至少在 5 个细胞中表达的基因才保留
                            min.features = QC_MIN_FEATURE)                        # 每个细胞至少检测到 QC_MIN_FEATURE 个基因
  return(sce)                                                                     # 返回当前样本的 Seurat 对象
})

names(scRNAlist) <- sapply(scRNAlist, function(x) unique(as.character(x$orig.ident))) # 用 orig.ident 作为 list 名称
save_tbl_txt(data.frame(file = samples, orig.ident = names(scRNAlist)),            # 保存样本文件名与 orig.ident 对应关系
             file.path(OUTDIR, "09_tables", "sample_file_to_orig.ident.txt"))       # 指定对应关系表保存路径

##############################
## 6. 读取 clinic.txt 并写入四组分组信息
##############################

clinic <- data.table::fread(CLINIC_FILE, data.table = FALSE)                      # 读取分组信息文件
clinic$orig.ident <- trimws(as.character(clinic$orig.ident))                      # 去除 orig.ident 前后隐藏空格
clinic$group <- toupper(trimws(as.character(clinic$group)))                       # 将 group 转为大写并去除隐藏空格
if ("Sample" %in% colnames(clinic)) clinic$Sample <- trimws(as.character(clinic$Sample)) # 如果有 Sample 列，也去除隐藏空格

if (!all(c("orig.ident","group") %in% colnames(clinic))) {                        # 检查 clinic 是否包含必要列
  stop("clinic.txt 必须至少包含 orig.ident 和 group 两列。")                        # 若缺列则停止
}

if (!all(TARGET_GROUPS %in% unique(clinic$group))) {                              # 检查 clinic 是否包含 FS、DFS、DFU、DFUH 四组
  stop(paste0("clinic.txt 中未同时检测到四组：", paste(TARGET_GROUPS, collapse = ", "), 
              "；当前检测到：", paste(unique(clinic$group), collapse = ", ")))       # 若缺组则停止
}

scRNAlist <- lapply(scRNAlist, function(seu) {                                    # 对每个样本对象写入 group/Sample 信息
  this_id <- unique(as.character(seu$orig.ident))                                 # 提取当前 Seurat 对象的 orig.ident
  hit <- clinic %>% filter(orig.ident == this_id)                                 # 在 clinic 中查找该样本对应行
  if (nrow(hit) != 1) {                                                           # 如果没有匹配或匹配多行
    stop(paste0("clinic.txt 中无法唯一匹配样本：", this_id, 
                "；请检查文件名去掉 .csv.gz 后是否等于 clinic$orig.ident。"))         # 停止并提示修正 orig.ident
  }
  seu$group <- factor(hit$group, levels = TARGET_GROUPS)                          # 将四组分组写入当前对象 meta.data
  if ("Sample" %in% colnames(hit)) seu$Sample <- hit$Sample                       # 如果存在 Sample 列，则同步写入 Sample 信息
  return(seu)                                                                     # 返回已写入分组信息的对象
})

##############################
## 7. 计算线粒体比例和血红蛋白比例
##############################

HB_genes_ref <- c("HBA1","HBA2","HBB","HBD","HBE1","HBG1","HBG2","HBM","HBQ1","HBZ") # 定义常用血红蛋白相关基因

for (i in seq_along(scRNAlist)) {                                                 # 循环处理每个样本
  sc <- scRNAlist[[i]]                                                            # 取出当前样本对象
  sc[["mt_percent"]] <- PercentageFeatureSet(sc, pattern = "^MT-")                # 计算人类线粒体基因比例
  hb_present <- intersect(HB_genes_ref, rownames(sc))                             # 找出当前数据中实际存在的血红蛋白基因
  sc[["HB_percent"]] <- if (length(hb_present) > 0) {                             # 判断是否检测到血红蛋白基因
    PercentageFeatureSet(sc, features = hb_present)                               # 若存在，则计算血红蛋白基因比例
  } else {                                                                        # 若不存在血红蛋白基因
    rep(0, ncol(sc))                                                              # 将血红蛋白比例设为 0
  }
  scRNAlist[[i]] <- sc                                                            # 将更新后的对象放回列表
  rm(sc)                                                                          # 删除临时变量，减少内存占用
}

##############################
## 8. 质控前小提琴图
##############################

violin_before <- lapply(scRNAlist, function(x) {                                  # 对每个样本生成质控前小提琴图
  VlnPlot(x, features = c("nFeature_RNA","nCount_RNA","mt_percent","HB_percent"), # 绘制基因数、UMI数、线粒体比例和血红蛋白比例
          pt.size = 0.01, ncol = 4) + theme_pub + ggtitle(unique(x$orig.ident))    # 设置点大小、列数、主题和标题
})

pdf(file.path(OUTDIR, "01_qc", "violin_before_all_samples.pdf"),                  # 打开 PDF 设备保存所有样本质控前图
    width = 16, height = 4 * length(violin_before))                               # 根据样本数量自动增加 PDF 高度
for (p in violin_before) print(p)                                                  # 逐个打印小提琴图到 PDF
dev.off()                                                                         # 关闭 PDF 设备

##############################
## 9. 按阈值过滤低质量细胞
##############################

qc_before <- data.frame(orig.ident = sapply(scRNAlist, function(x) unique(x$orig.ident)), # 统计过滤前样本 ID
                        group = sapply(scRNAlist, function(x) unique(as.character(x$group))), # 统计过滤前样本分组
                        nCells_before = sapply(scRNAlist, ncol))                    # 统计过滤前细胞数

scRNAlist <- lapply(scRNAlist, function(x) {                                       # 对每个样本分别过滤细胞
  upper_count <- as.numeric(quantile(x$nCount_RNA, QC_MAX_COUNT_Q))                 # 计算当前样本 UMI 总数的 97% 分位数
  subset(x, subset = nFeature_RNA > QC_MIN_FEATURE &                               # 保留基因数大于下限的细胞
           nFeature_RNA < QC_MAX_FEATURE &                                         # 保留基因数小于上限的细胞
           nCount_RNA > QC_MIN_COUNT &                                             # 保留 UMI/count 大于下限的细胞
           nCount_RNA < upper_count &                                              # 去掉当前样本 count 最高的少量细胞
           mt_percent < QC_MAX_MT &                                                # 保留线粒体比例低于阈值的细胞
           HB_percent < QC_MAX_HB)                                                 # 保留血红蛋白比例低于阈值的细胞
})

qc_after <- data.frame(orig.ident = sapply(scRNAlist, function(x) unique(x$orig.ident)), # 统计过滤后样本 ID
                       group = sapply(scRNAlist, function(x) unique(as.character(x$group))), # 统计过滤后样本分组
                       nCells_after = sapply(scRNAlist, ncol))                    # 统计过滤后细胞数

qc_summary <- left_join(qc_before, qc_after, by = c("orig.ident","group")) %>%     # 合并过滤前后细胞数
  mutate(retention_rate = nCells_after / nCells_before)                            # 计算细胞保留率

save_tbl_txt(qc_summary, file.path(OUTDIR, "01_qc", "qc_summary_before_after.txt")) # 保存质控统计表

##############################
## 10. merge 合并四组所有样本
##############################

sce <- merge(x = scRNAlist[[1]], y = scRNAlist[-1])                                # 合并所有样本为一个 Seurat 对象
sce$group <- factor(as.character(sce$group), levels = TARGET_GROUPS)               # 重新固定四组顺序

save_tbl_txt(as.data.frame(table(orig.ident = sce$orig.ident, group = sce$group)),  # 保存合并后每个样本在每组中的细胞数
             file.path(OUTDIR, "09_tables", "cell_number_by_sample_group_after_merge.txt")) # 指定保存路径

violin_after <- VlnPlot(sce, features = c("nFeature_RNA","nCount_RNA","mt_percent","HB_percent"), # 绘制过滤后整体 QC 小提琴图
                        pt.size = 0.01, ncol = 4) &                                # 设置点大小和每行图数
  scale_x_discrete(expand = expansion(mult = c(0.08, 0.03))) &                      # 增加 x 轴两侧留白
  coord_cartesian(clip = "off") &                                                   # 防止坐标轴文字被裁切
  theme(plot.margin = margin(6, 6, 14, 18, unit = "pt"),                            # 设置图边距
        axis.text.x = element_text(size = 12, angle = 60, hjust = 1, vjust = 1))     # 调整 x 轴标签角度

save_plot3(violin_after, file.path(OUTDIR, "01_qc", "violin_after_qc"), w = 24, h = 12) # 保存过滤后 QC 图

##############################
## 11. 归一化、高变基因、标准化、PCA
##############################

sce <- NormalizeData(sce) %>%                                                       # 对 RNA counts 进行归一化
  FindVariableFeatures(selection.method = "vst", nfeatures = 3000) %>%              # 筛选 3000 个高变基因
  ScaleData() %>%                                                                   # 对表达矩阵进行标准化缩放
  RunPCA(npcs = N_PCS, verbose = TRUE)                                               # 运行 PCA 降维

p_pca_before <- DimPlot(sce, reduction = "pca", group.by = "orig.ident") +          # 绘制按样本着色的 PCA 图
  ggtitle("PCA before Harmony") + theme_pub                                         # 添加标题和统一主题
save_plot3(p_pca_before, file.path(OUTDIR, "02_dimred_cluster", "pca_before_harmony"), w = 8, h = 6) # 保存 PCA 图

top15 <- head(VariableFeatures(sce), 15)                                             # 提取前 15 个高变基因
plot1 <- VariableFeaturePlot(sce)                                                    # 绘制高变基因散点图
plot2 <- LabelPoints(plot = plot1, points = top15, repel = TRUE, size = 3)           # 给前 15 个高变基因添加标签
feat_15 <- plot1 + plot2                                                             # 将未标注和标注图拼接
save_plot3(feat_15, file.path(OUTDIR, "02_dimred_cluster", "variable_features_top15"), w = 15, h = 8) # 保存高变基因图

##############################
## 12. 细胞周期评分
##############################

cc <- Seurat::cc.genes.updated.2019                                                  # 使用 Seurat 更新版细胞周期基因集
s_genes <- CaseMatch(search = cc$s.genes, match = rownames(sce))                     # 匹配当前数据中的 S 期基因
g2m_genes <- CaseMatch(search = cc$g2m.genes, match = rownames(sce))                 # 匹配当前数据中的 G2/M 期基因

sce <- CellCycleScoring(object = sce,                                                # 对合并对象进行细胞周期评分
                        s.features = s_genes,                                       # 指定 S 期基因
                        g2m.features = g2m_genes,                                   # 指定 G2/M 期基因
                        set.ident = FALSE)                                          # 不把细胞身份强制改成细胞周期阶段

p_cc <- ggplot(sce@meta.data, aes(S.Score, G2M.Score, color = Phase)) +              # 绘制 S.Score 与 G2M.Score 散点图
  geom_point(size = 0.3, alpha = 0.7) +                                               # 设置点大小和透明度
  theme_pub + ggtitle("Cell cycle scoring")                                          # 添加主题和标题

save_plot3(p_cc, file.path(OUTDIR, "02_dimred_cluster", "cell_cycle_scatter"), w = 8, h = 7) # 保存细胞周期图

##############################
## 13. Harmony 去批次
##############################

scRNA_harmony <- RunHarmony(sce, group.by.vars = "orig.ident")                       # 以样本 orig.ident 为批次变量运行 Harmony 去批次

p_harmony_after <- DimPlot(scRNA_harmony, reduction = "harmony", group.by = "orig.ident") + # 绘制 Harmony 空间中按样本着色的图
  ggtitle("Harmony after batch correction") + theme_pub                              # 添加标题和主题

p_pca_harmony_compare <- p_pca_before / p_harmony_after                              # 纵向拼接去批次前 PCA 与去批次后 Harmony 图
save_plot3(p_pca_harmony_compare, file.path(OUTDIR, "02_dimred_cluster", "pca_vs_harmony"), w = 8, h = 13) # 保存对比图

##############################
## 14. 聚类、UMAP、tSNE
##############################

p_elbow <- ElbowPlot(scRNA_harmony, ndims = 50, reduction = "harmony") + theme_pub    # 生成 Harmony 维度肘部图
save_plot3(p_elbow, file.path(OUTDIR, "02_dimred_cluster", "elbowplot_harmony"), w = 8, h = 6) # 保存肘部图

scRNA_harmony <- FindNeighbors(scRNA_harmony, reduction = "harmony", dims = USE_DIMS) %>% # 基于 Harmony 维度构建邻近图
  FindClusters(resolution = RESOLUTION)                                                # 基于邻近图进行聚类

scRNA_harmony <- RunTSNE(scRNA_harmony, reduction = "harmony", dims = USE_DIMS)        # 基于 Harmony 维度运行 tSNE
scRNA_harmony <- RunUMAP(scRNA_harmony, reduction = "harmony", dims = USE_DIMS)        # 基于 Harmony 维度运行 UMAP

p_umap_sample <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "orig.ident") + ggtitle("UMAP by sample") + theme_pub # UMAP 按样本着色
p_umap_group  <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "group") + ggtitle("UMAP by group") + theme_pub        # UMAP 按四组着色
p_umap_cluster <- DimPlot(scRNA_harmony, reduction = "umap", label = TRUE) + ggtitle("UMAP by cluster") + theme_pub           # UMAP 按 cluster 标注
p_tsne_sample <- DimPlot(scRNA_harmony, reduction = "tsne", group.by = "orig.ident") + ggtitle("tSNE by sample") + theme_pub  # tSNE 按样本着色
p_tsne_group  <- DimPlot(scRNA_harmony, reduction = "tsne", group.by = "group") + ggtitle("tSNE by group") + theme_pub        # tSNE 按四组着色
p_tsne_cluster <- DimPlot(scRNA_harmony, reduction = "tsne", label = TRUE) + ggtitle("tSNE by cluster") + theme_pub           # tSNE 按 cluster 标注

p_dimred <- (p_tsne_sample | p_tsne_group | p_tsne_cluster) / (p_umap_sample | p_umap_group | p_umap_cluster) # 拼接 tSNE 与 UMAP 图
save_plot3(p_dimred, file.path(OUTDIR, "02_dimred_cluster", "umap_tsne_integrated_4groups"), w = 24, h = 14) # 保存降维图

saveRDS(scRNA_harmony, file.path(OUTDIR, "08_rds", "scRNA_harmony_before_annotation.rds")) # 保存注释前对象

##############################
## 15. cluster marker 寻找
##############################

DefaultAssay(scRNA_harmony) <- "RNA"                                                 # 指定默认 assay 为 RNA
scRNA_harmony <- join_layers_if_needed(scRNA_harmony, assay_use = "RNA")             # Seurat v5 合并 RNA layers，保证差异分析可运行

Idents(scRNA_harmony) <- "seurat_clusters"                                           # 将身份类设置为聚类编号

cluster_markers <- FindAllMarkers(scRNA_harmony,                                     # 对每个 cluster 寻找 marker 基因
                                  assay = "RNA",                                    # 使用 RNA assay
                                  only.pos = TRUE,                                  # 只保留相对上调 marker
                                  min.pct = 0.25,                                   # 至少 25% 细胞表达
                                  logfc.threshold = 0.25,                            # log2FC 阈值设为 0.25
                                  test.use = "wilcox")                              # 使用 Wilcoxon 秩和检验

if (!"gene" %in% colnames(cluster_markers)) {                                        # 如果结果没有 gene 列
  cluster_markers <- cluster_markers %>% rownames_to_column("gene")                  # 将行名转换为 gene 列
}

cluster_markers_sig <- cluster_markers %>% filter(p_val_adj < 0.05)                 # 根据校正 P 值筛选显著 marker
top10 <- cluster_markers %>% group_by(cluster) %>% slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) # 每个 cluster 取 top10 marker

save_tbl_txt(cluster_markers, file.path(OUTDIR, "03_annotation", "all_cluster_markers.txt"))       # 保存全部 cluster marker
save_tbl_txt(cluster_markers_sig, file.path(OUTDIR, "03_annotation", "all_cluster_markers_padj005.txt")) # 保存显著 cluster marker
save_tbl_txt(top10, file.path(OUTDIR, "03_annotation", "top10_markers_each_cluster.txt"))          # 保存每个 cluster top10 marker

p_heat <- DoHeatmap(scRNA_harmony, features = unique(top10$gene)) + NoLegend()       # 绘制 top10 marker 热图
save_plot3(p_heat, file.path(OUTDIR, "03_annotation", "top10_marker_heatmap"), w = 20, h = 20) # 保存 marker 热图

##############################
## 16. 手动细胞注释：保留第一份代码的 marker 体系
##############################

Fibro       <- c("DCN","CFD")                                                       # 成纤维细胞 marker
SMCs        <- c("TAGLN","ACTA2")                                                   # 平滑肌细胞 marker
CD14Mono    <- c("CD14","S100A9","ITGAM")                                           # CD14 单核细胞 marker
VasEndo     <- c("ACKR1")                                                           # 血管内皮细胞 marker
TLympho     <- c("CD3D")                                                            # T 淋巴细胞 marker
DiffKera    <- c("KRT1","KRT10")                                                    # 分化角质形成细胞 marker
BasalKera   <- c("KRT5","KRT14")                                                    # 基底角质形成细胞 marker
HEFibro     <- c("DCN","CFD","CHI3L1")                                             # 炎症/高表达成纤维细胞 marker
BLympho     <- c("MS4A1","CD79A","CD79B","CD74","CD19","TCL1A","IGHM","IGHD","CD27","IGHG1","IGHA1","MZB1","XBP1","SDC1","JCHAIN","PRDM1") # B 细胞/浆细胞相关 marker
M1Macro     <- c("IL1B","TNF","CXCL8","CXCL10","CCL3","PTGS2")                    # M1 样巨噬细胞 marker
NK          <- c("NCAM1","CCL5")                                                    # NK 细胞 marker
NKT         <- c("CCL5")                                                            # NKT 相关 marker
M2Macro     <- c("MRC1","CD163","MSR1","C1QA","C1QB","C1QC","TREM2")             # M2 样巨噬细胞 marker
CD16Mono    <- c("FCGR3A")                                                          # CD16 单核细胞 marker
Melanocytes <- c("MLANA")                                                           # 黑色素细胞 marker
Schwann     <- c("CDH19")                                                           # 施万细胞 marker
Mast        <- c("TPSAB1")                                                          # 肥大细胞 marker
SweatSeba   <- c("DCD")                                                             # 汗腺/皮脂腺相关 marker
LymphEndo   <- c("CCL21")                                                           # 淋巴内皮细胞 marker
Erythro     <- c("HBB")                                                             # 红细胞 marker
Plasma      <- c("MZB1")                                                            # 浆细胞 marker
DCs         <- c("GZMB","IRF8")                                                     # 树突状细胞相关 marker

markerss <- c(Fibro,SMCs,CD14Mono,VasEndo,TLympho,DiffKera,BasalKera,HEFibro,BLympho, # 合并所有 marker
              M1Macro,NK,NKT,M2Macro,CD16Mono,Melanocytes,Schwann,Mast,SweatSeba,     # 继续合并 marker
              LymphEndo,Erythro,Plasma,DCs)                                           # 继续合并 marker

markerss <- unique(markerss[markerss %in% rownames(scRNA_harmony)])                 # 只保留数据中实际存在的 marker

p_dot_cluster <- DotPlot(scRNA_harmony, features = markerss, group.by = "seurat_clusters") + # 按 cluster 展示 marker 点图
  RotatedAxis() + theme_pub + labs(x = NULL, y = NULL)                              # 旋转坐标轴并套用主题
save_plot3(p_dot_cluster, file.path(OUTDIR, "03_annotation", "marker_dotplot_by_cluster"), w = 35, h = 10) # 保存 cluster marker 点图

## 重要：第一次运行到这里后，请根据 marker_dotplot_by_cluster.pdf 手动修改下面这个向量。
## 如果 cluster 数目和下面标签数不一致，代码会自动先用 Cluster_0、Cluster_1 继续跑，避免流程中断。
## 你确认注释后，应把 CLUSTER_LABELS 改成与 levels(scRNA_harmony$seurat_clusters) 完全一致的细胞类型标签。

assert_file(CLUSTER_ANNOTATION_FILE, "Cluster annotation table")
cluster_map <- data.table::fread(CLUSTER_ANNOTATION_FILE, data.table = FALSE)
assert_columns(cluster_map, c("cluster", "celltype", "verification_status"), "cluster annotation table")
cluster_map$cluster <- as.character(cluster_map$cluster)
cluster_levels <- sort(unique(as.character(scRNA_harmony$seurat_clusters)))
missing_clusters <- setdiff(cluster_levels, cluster_map$cluster)
if (length(missing_clusters) > 0) {
  stop("cluster_annotations.csv is missing clusters: ", paste(missing_clusters, collapse = ", "))
}
if (!ALLOW_UNVERIFIED_ANNOTATION && any(cluster_map$verification_status != "VERIFIED")) {
  stop("Cluster annotations are not fully VERIFIED. Review metadata/cluster_annotations.csv first.")
}
cluster_lookup <- setNames(cluster_map$celltype, cluster_map$cluster)
scRNA_harmony$celltype <- unname(cluster_lookup[as.character(scRNA_harmony$seurat_clusters)])
if (anyNA(scRNA_harmony$celltype)) stop("One or more clusters could not be mapped to a cell type.")
scRNA_harmony$celltype <- factor(scRNA_harmony$celltype)                           # 将 celltype 转为因子变量

p_dot_celltype <- DotPlot(scRNA_harmony, features = markerss, group.by = "celltype") + # 按 celltype 展示 marker 点图
  RotatedAxis() + theme_pub + labs(x = NULL, y = NULL)                              # 旋转坐标轴并套用主题
save_plot3(p_dot_celltype, file.path(OUTDIR, "03_annotation", "marker_dotplot_by_celltype"), w = 18, h = 10) # 保存 celltype marker 点图

p_celltype_umap <- DimPlot(scRNA_harmony, group.by = "celltype", label = TRUE, reduction = "umap") + # 绘制细胞类型 UMAP
  ggtitle("Cell type annotation") + theme_pub                                      # 添加标题和主题
save_plot3(p_celltype_umap, file.path(OUTDIR, "03_annotation", "celltype_umap"), w = 12, h = 10) # 保存细胞类型 UMAP

saveRDS(scRNA_harmony, file.path(OUTDIR, "08_rds", "scRNA_harmony_annotated_4groups.rds")) # 保存注释后的 Seurat 对象

##############################
## 17. 四组细胞组成统计与堆叠图
##############################

meta_comp <- data.frame(group = factor(as.character(scRNA_harmony$group), levels = TARGET_GROUPS), # 提取四组信息
                        celltype = as.character(scRNA_harmony$celltype),                            # 提取细胞类型信息
                        orig.ident = as.character(scRNA_harmony$orig.ident),                         # 提取样本 ID
                        stringsAsFactors = FALSE)                                                    # 禁止字符串自动转因子

tab_n <- as.data.frame(table(group = meta_comp$group, celltype = meta_comp$celltype), stringsAsFactors = FALSE) # 统计 group × celltype 细胞数
colnames(tab_n) <- c("group","celltype","n")                                          # 重命名统计表列名
tab_n$n <- as.integer(tab_n$n)                                                        # 将细胞数转为整数
tab_n <- tab_n %>% filter(n > 0)                                                       # 去掉细胞数为 0 的组合
tab_n$group <- factor(tab_n$group, levels = TARGET_GROUPS)                             # 固定四组显示顺序
tab_n <- tab_n %>% group_by(group) %>% mutate(group_total = sum(n), prop = n / group_total) %>% ungroup() # 计算每组总细胞数和比例

celltype_order <- tab_n %>% group_by(celltype) %>% summarise(total_n = sum(n), .groups = "drop") %>% # 计算每种细胞类型总数
  arrange(desc(total_n)) %>% pull(celltype)                                           # 按总细胞数从大到小排列细胞类型
tab_n$celltype <- factor(tab_n$celltype, levels = celltype_order)                     # 固定细胞类型堆叠顺序

save_tbl_txt(tab_n, file.path(OUTDIR, "06_composition", "celltype_composition_4groups.txt")) # 保存四组细胞组成表

p_bar_n <- ggplot(tab_n, aes(x = group, y = n, fill = celltype)) +                    # 初始化细胞数堆叠柱状图
  geom_col(width = 0.78, color = "black", linewidth = 0.15) +                         # 绘制堆叠柱
  theme_pub +                                                                         # 使用统一主题
  labs(x = NULL, y = "Number of cells", title = "Cell-type counts in four groups")    # 设置标题和坐标轴

save_plot3(p_bar_n, file.path(OUTDIR, "06_composition", "celltype_composition_count_4groups"), w = 12, h = 10) # 保存细胞数图

p_bar_prop <- ggplot(tab_n, aes(x = group, y = prop, fill = celltype)) +              # 初始化细胞比例堆叠柱状图
  geom_col(width = 0.78, color = "black", linewidth = 0.15) +                         # 绘制堆叠比例柱
  scale_y_continuous(labels = percent_format(accuracy = 1)) +                         # 将 y 轴格式化为百分比
  theme_pub +                                                                         # 使用统一主题
  labs(x = NULL, y = "Proportion of cells", title = "Cell-type proportions in four groups") # 设置标题和坐标轴

save_plot3(p_bar_prop, file.path(OUTDIR, "06_composition", "celltype_composition_prop_4groups"), w = 12, h = 10) # 保存细胞比例图

p_umap_split_group <- DimPlot(scRNA_harmony, reduction = "umap", group.by = "celltype", # 绘制按四组分面的 UMAP
                              split.by = "group", ncol = 4, label = FALSE, pt.size = 0.35) + # 每组一个分面
  ggtitle("UMAP split by four groups") + theme_pub                                   # 添加标题和主题
save_plot3(p_umap_split_group, file.path(OUTDIR, "06_composition", "umap_celltype_split_by_4groups"), w = 20, h = 8) # 保存四组分面 UMAP


# Publication-facing source data exports.
umap_coords <- Seurat::Embeddings(scRNA_harmony, "umap")
global_umap_source <- data.frame(
  cell_id = colnames(scRNA_harmony),
  sample_id = as.character(scRNA_harmony$orig.ident),
  group = as.character(scRNA_harmony$group),
  cluster = as.character(scRNA_harmony$seurat_clusters),
  celltype = as.character(scRNA_harmony$celltype),
  UMAP_1 = unname(umap_coords[, 1]),
  UMAP_2 = unname(umap_coords[, 2]),
  stringsAsFactors = FALSE
)
save_tbl_txt(global_umap_source, file.path(OUTDIR, "19_publication_exports", "global_umap_source_data.tsv.gz"))

sample_composition <- data.frame(
  sample_id = as.character(scRNA_harmony$orig.ident),
  group = as.character(scRNA_harmony$group),
  celltype = as.character(scRNA_harmony$celltype),
  stringsAsFactors = FALSE
) %>%
  dplyr::count(sample_id, group, celltype, name = "cell_count") %>%
  dplyr::group_by(sample_id, group) %>%
  dplyr::mutate(total_cells = sum(cell_count), proportion = cell_count / total_cells) %>%
  dplyr::ungroup()
save_tbl_txt(sample_composition, file.path(OUTDIR, "19_publication_exports", "celltype_composition_by_sample.tsv"))

qc_public <- dplyr::left_join(qc_summary, clinic, by = c("orig.ident", "group"))
save_tbl_txt(qc_public, file.path(OUTDIR, "19_publication_exports", "qc_summary_by_sample.tsv"))

annotation_public <- cluster_map[, c("cluster", "celltype", "verification_status")]
save_tbl_txt(annotation_public, file.path(OUTDIR, "19_publication_exports", "global_cluster_annotation_map.tsv"))
message("Script 01 completed.")
