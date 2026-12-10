import os
import time
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

t0 = time.time()
sc.settings.verbosity = 2
sc.set_figure_params(dpi=150, facecolor="white", frameon=False)

in_file = "01_qc_cluster/brca_100k_harmony.h5ad"
out_dir = "02_annotation"
os.makedirs(out_dir, exist_ok=True)

print("1. 读取预处理后的 h5ad...")
adata = sc.read_h5ad(in_file)

print("2. 绘制肿瘤微环境经典 Marker 气泡图 (DotPlot)...")
raw_markers = {
    "Epithelial/Tumor": ["EPCAM", "KRT18", "KRT19", "CDH1"],
    "T_cells": ["CD3D", "CD3E", "CD4", "CD8A", "FOXP3", "IL7R"],
    "NK_cells": ["NKG7", "GNLY", "KLRD1"],
    "B_Plasma": ["MS4A1", "CD79A", "MZB1", "JCHAIN"],
    "Myeloid": ["CD68", "CD14", "CD163", "LYZ", "FCGR3A"],
    "CAF_Fibro": ["COL1A1", "COL1A2", "DCN", "FAP", "ACTA2"],
    "Endothelial": ["PECAM1", "VWF", "CLDN5"],
    "Cycling": ["MKI67", "TOP2A"],
}
# 防呆过滤：只保留在基因矩阵里真实存在的 Marker，防止缺某个基因导致报错
valid_markers = {
    k: [g for g in v if g in adata.raw.var_names]
    for k, v in raw_markers.items()
}

sc.pl.dotplot(
    adata,
    var_names=valid_markers,
    groupby="leiden",
    standard_scale="var",
    show=False,
)
plt.savefig(f"{out_dir}/03_canonical_markers_dotplot.png", dpi=200, bbox_inches="tight")
plt.close()

print("3. 计算每个 Leiden 聚类的 Top Marker 基因 (Wilcoxon 检验)...")
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon", use_raw=True)
deg_df = sc.get.rank_genes_groups_df(adata, group=None)
top10 = deg_df.groupby("group", observed=True).head(10)
top10.to_csv(f"{out_dir}/cluster_top10_markers.csv", index=False)

print("4. 绘制 Leiden 聚类 vs 作者金标准细胞注释对比 UMAP...")
fig, axes = plt.subplots(1, 2, figsize=(16, 6))
sc.pl.umap(adata, color="leiden", ax=axes[0], legend_loc="on data", show=False, title="Leiden Clusters (res=0.5)")
sc.pl.umap(adata, color="celltype_major", ax=axes[1], show=False, title="Author Ground-Truth (celltype_major)")
plt.tight_layout()
plt.savefig(f"{out_dir}/04_umap_leiden_vs_author.png", dpi=200, bbox_inches="tight")
plt.close()

print("5. 输出 Cluster vs 细胞类型交叉验证矩阵...")
ct = pd.crosstab(adata.obs["leiden"], adata.obs["celltype_major"])
ct.to_csv(f"{out_dir}/leiden_vs_celltype_crosstab.csv")
print("\n=== Leiden Cluster vs Author celltype_major 交叉表 ===")
print(ct.to_string())

print("6. 保存带差异基因结果的 h5ad...")
adata.write_h5ad(f"{out_dir}/brca_100k_annotated.h5ad")
print(f"全部完成！耗时: {(time.time() - t0)/60:.2f} 分钟")
