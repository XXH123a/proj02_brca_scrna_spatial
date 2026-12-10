t0 <- Sys.time()
suppressPackageStartupMessages({
  library(Seurat)
  library(spacexr)
  library(tidyverse)
  library(patchwork)
})

out_dir <- "04_spatial"

cat("1. 读取 10x Visium 人类乳腺癌空间转录组切片...\n")
visium <- Load10X_Spatial(
  data.dir = "00_rawdata/visium_brca",
  filename = "Visium_Human_Breast_Cancer_filtered_feature_bc_matrix.h5",
  assay = "Spatial"
)
cat(sprintf("   空间捕获点(Spots)数量: %d | 基因数: %d\n", ncol(visium), nrow(visium)))

cat("2. 运行空间基础标准化、降维与空间域聚类...\n")
visium <- NormalizeData(visium, verbose = FALSE)
visium <- FindVariableFeatures(visium, nfeatures = 2000, verbose = FALSE)
visium <- ScaleData(visium, verbose = FALSE)
visium <- RunPCA(visium, assay = "Spatial", verbose = FALSE)
visium <- FindNeighbors(visium, reduction = "pca", dims = 1:20, verbose = FALSE)
visium <- FindClusters(visium, resolution = 0.5, verbose = FALSE)

p1 <- SpatialFeaturePlot(visium, features = "nCount_Spatial", pt.size.factor = 2.5, image.alpha = 0.55) +
  ggtitle("Spatial UMI Counts on H&E") +
  theme(legend.position = "right")
p2 <- SpatialDimPlot(visium, label = TRUE, label.size = 3.5, pt.size.factor = 2.5, image.alpha = 0.55) +
  ggtitle("Spatial Domains (Clusters)")
ggsave(file.path(out_dir, "12_visium_qc_and_clusters.png"), p1 + p2, width = 14, height = 6, dpi = 300)

cat("3. 读入单细胞参考词典并构建 RCTD 对象...\n")
ref_dir <- file.path(out_dir, "sc_ref_for_rctd")
ref_counts <- ReadMtx(
  mtx = file.path(ref_dir, "matrix.mtx"),
  cells = file.path(ref_dir, "barcodes.tsv"),
  features = file.path(ref_dir, "features.tsv"),
  feature.column = 1
)
meta_ref <- read.csv(file.path(ref_dir, "celltype_ref.csv"), row.names = 1)
cell_types <- factor(meta_ref[colnames(ref_counts), "celltype_final"])
names(cell_types) <- colnames(ref_counts)
reference <- Reference(ref_counts, cell_types)

# 构建空间 SpatialRNA 对象 (兼容 Seurat v5 LayerData 与 GetTissueCoordinates)
sp_counts <- LayerData(visium, assay = "Spatial", layer = "counts")
coords_raw <- GetTissueCoordinates(visium)
coord_cols <- intersect(c("x", "y", "imagerow", "imagecol"), colnames(coords_raw))[1:2]
coords <- as.data.frame(coords_raw[, coord_cols])
rownames(coords) <- rownames(coords_raw)
puck <- SpatialRNA(coords, sp_counts)

cat("4. 运行 RCTD 空间反卷积 (full 模式, 16 线程)...\n")
myRCTD <- create.RCTD(puck, reference, max_cores = 16)
myRCTD <- run.RCTD(myRCTD, doublet_mode = "full")

weights <- as.data.frame(as.matrix(normalize_weights(myRCTD@results$weights)))
write.csv(weights, file.path(out_dir, "rctd_spot_celltype_weights.csv"))

# 只保留在 RCTD 中通过 UMI 质控的 Spots，并将细胞比例写入 Seurat metadata
visium_sub <- visium[, rownames(weights)]
visium_sub <- AddMetaData(visium_sub, metadata = weights)

cat("5. 绘制关键肿瘤微环境细胞的空间分布图 (300 dpi PNG + PDF)...\n")
key_cells <- intersect(
  c("Cancer_Epithelial", "CAFs", "T_CD8", "T_Treg", "Myeloid", "Endothelial"),
  colnames(weights)
)
valid_cells <- complete.cases(visium_sub@meta.data[, key_cells])
visium_clean <- visium_sub[, valid_cells]
p_spatial <- SpatialFeaturePlot(visium_clean, features = key_cells, ncol = 3, pt.size.factor = 3.0, image.alpha = 0.45)
ggsave(file.path(out_dir, "13_visium_rctd_spatial_map.png"), p_spatial, width = 15, height = 11, dpi = 300)
ggsave(file.path(out_dir, "13_visium_rctd_spatial_map.pdf"), p_spatial, width = 15, height = 11)

cat("6. 计算并绘制空间共定位相关性热图 (看谁和谁喜欢在空间上扎堆)...\n")
cor_mat <- cor(weights, method = "pearson")
cor_df <- as.data.frame(as.table(cor_mat))
colnames(cor_df) <- c("CellType1", "CellType2", "Correlation")

p_cor <- ggplot(cor_df, aes(x = CellType1, y = CellType2, fill = Correlation)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-1, 1)) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank()) +
  labs(title = "Spatial Co-localization Correlation (RCTD Weights)", x = "", y = "")
ggsave(file.path(out_dir, "14_visium_celltype_correlation.png"), p_cor, width = 9, height = 7.5, dpi = 300)

cat("\n=== 空间切片全片平均细胞构成比例 (%) ===\n")
print(round(colMeans(weights) * 100, 2))

saveRDS(visium_sub, file.path(out_dir, "visium_brca_rctd.rds"))
cat(sprintf("\nPart 4 空间反卷积全部完成！耗时: %.2f 分钟\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
