import os
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sc.set_figure_params(dpi=150, facecolor="white", frameon=False)
out_dir = "02_annotation"
adata = sc.read_h5ad(f"{out_dir}/brca_100k_annotated.h5ad")

# 1. 根据气泡图与生物学特征进行精细人工注释
cluster2celltype = {
    "0": "Endothelial",
    "1": "Endothelial",
    "2": "CAFs",
    "3": "Epithelial",
    "4": "Epithelial",
    "5": "Epithelial_Cycling",
    "6": "PVL",
    "7": "Myoepithelial",
    "8": "B_cells",
    "9": "T_CD8",
    "10": "T_Cycling",
    "11": "T_Treg",
    "12": "NK_cells",
    "13": "T_CD4",
    "14": "Myeloid",
    "15": "pDC",
    "16": "Doublet_LowQC",
    "17": "Epithelial",
    "18": "Plasmablasts",
}

adata.obs["celltype_manual"] = adata.obs["leiden"].map(cluster2celltype).astype("category")

# 剔除仅13个细胞的残余双细胞群 (Cluster 16)
adata = adata[adata.obs["celltype_manual"] != "Doublet_LowQC"].copy()
adata.obs["celltype_manual"] = adata.obs["celltype_manual"].cat.remove_unused_categories()

# 2. 保存注释后的 UMAP 图 (300 dpi PNG + rasterized PDF)
fig, ax = plt.subplots(figsize=(9, 7))
sc.pl.umap(adata, color="celltype_manual", ax=ax, show=False, title="BRCA TME Manual Annotation (100k Cells)")
plt.savefig(f"{out_dir}/05_umap_manual_annotated.png", dpi=300, bbox_inches="tight")
plt.close()

# 3. 计算各临床亚型中不同细胞类型比例并绘制堆叠柱状图 (双轨导出 PNG + PDF)
prop_df = pd.crosstab(adata.obs["subtype"], adata.obs["celltype_manual"], normalize="index") * 100
prop_df.to_csv(f"{out_dir}/subtype_celltype_proportions.csv")

ax = prop_df.plot(kind="bar", stacked=True, figsize=(10, 6), colormap="tab20", edgecolor="white", linewidth=0.5)
plt.ylabel("Percentage of Cells (%)", fontsize=12)
plt.xlabel("Breast Cancer Subtype", fontsize=12)
plt.title("Cell Type Composition Across Breast Cancer Subtypes", fontsize=13, fontweight="bold")
plt.xticks(rotation=0)
plt.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, ncol=1)
plt.tight_layout()
plt.savefig(f"{out_dir}/06_subtype_proportion_barplot.png", dpi=300, bbox_inches="tight")
plt.savefig(f"{out_dir}/06_subtype_proportion_barplot.pdf", bbox_inches="tight")
plt.close()

# 4. 保存正式注释后的 h5ad
adata.write_h5ad(f"{out_dir}/brca_100k_manual_annotated.h5ad")
print("Part 1 细胞注释与比例图全部完成！细胞总数:", adata.n_obs)
print(prop_df.round(2).to_string())
