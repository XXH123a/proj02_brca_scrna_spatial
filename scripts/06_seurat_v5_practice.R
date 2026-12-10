t0 <- Sys.time()
suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(tidyverse)
})

cat("1. 读入 7,500 个均衡抽样乳腺癌细胞构建 Seurat v5 对象...\n")
counts <- ReadMtx(
  mtx = "04_spatial/sc_ref_for_rctd/matrix.mtx",
  cells = "04_spatial/sc_ref_for_rctd/barcodes.tsv",
  features = "04_spatial/sc_ref_for_rctd/features.tsv",
  feature.column = 1
)
meta <- read.csv("04_spatial/sc_ref_for_rctd/celltype_ref.csv", row.names = 1)
# 从 Barcode 前缀 (如 CID3586_xxx) 提取患者编号作为批次变量
meta$patient <- sub("_.*", "", rownames(meta))

seu <- CreateSeuratObject(counts = counts, meta.data = meta, min.cells = 3, min.features = 200)
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
cat(sprintf("   Seurat对象维度: %d 基因 x %d 细胞 (Seurat版本: %s)\n",
            nrow(seu), ncol(seu), as.character(packageVersion("Seurat"))))

cat("2. 标准预处理: 归一化 -> 2000高变基因 -> 标准化 -> PCA...\n")
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)

cat("3. 运行 Harmony 去批次 + 邻域图聚类 + UMAP...\n")
seu <- RunHarmony(seu, group.by.vars = "patient", verbose = FALSE)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:20, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:20, verbose = FALSE)

cat("4. 寻找每个聚类的特异性高表达标记基因 (FindAllMarkers)...\n")
markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5, verbose = FALSE)
top5 <- markers %>% group_by(cluster) %>% slice_max(n = 5, order_by = avg_log2FC)
write.csv(top5, "05_seurat_r/seurat_top5_markers.csv", row.names = FALSE)

p <- DimPlot(seu, reduction = "umap", group.by = c("seurat_clusters", "celltype_final"), label = TRUE, repel = TRUE)
ggsave("05_seurat_r/15_seurat_v5_harmony_umap.png", p, width = 14, height = 6, dpi = 300)

cat(sprintf("Seurat v5 全流程完成！耗时: %.1f 秒 | 检出差异标记记录: %d 条\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")), nrow(markers)))
