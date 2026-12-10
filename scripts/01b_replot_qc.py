import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sc.set_figure_params(dpi=150, facecolor="white", frameon=False)
adata = sc.read_h5ad("01_qc_cluster/brca_100k_harmony.h5ad")

fig, axes = plt.subplots(3, 1, figsize=(15, 10), sharex=True)
metrics = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]
titles = [
    "Genes per Cell (nFeature_RNA)",
    "Total UMI Counts (nCount_RNA)",
    "Mitochondrial Percentage (percent.mt)",
]

for i, (m, t) in enumerate(zip(metrics, titles)):
    # stripplot=False 去掉遮挡轮廓的10万个黑点，按患者样本分组排查单个异常样本
    sc.pl.violin(adata, m, groupby="orig.ident", stripplot=False, ax=axes[i], show=False)
    axes[i].set_title(t, fontsize=12, fontweight="bold")
    axes[i].set_xlabel("")

axes[2].tick_params(axis="x", labelrotation=45)
plt.tight_layout()
plt.savefig("01_qc_cluster/01_qc_violin_clean.png", dpi=200, bbox_inches="tight")
plt.close()
print("Clean QC plot saved OK")
