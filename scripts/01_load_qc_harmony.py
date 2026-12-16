import os
import time
import scipy.io
import pandas as pd
import scanpy as sc
import harmonypy as hm
import matplotlib
matplotlib.use("Agg")  # 无图形界面服务器必须加这一行
import matplotlib.pyplot as plt

t0 = time.time()
sc.settings.verbosity = 2
sc.settings.set_figure_params(dpi=150, facecolor="white", frameon=False)

raw_dir = "00_rawdata/scrna_gse176078/Wu_etal_2021_BRCA_scRNASeq"
out_dir = "01_qc_cluster"
os.makedirs(out_dir, exist_ok=True)

print("1. 正在读取稀疏矩阵与元数据 (100,064 cells)...")
mtx = scipy.io.mmread(f"{raw_dir}/count_matrix_sparse.mtx").T.tocsr()
genes = pd.read_csv(f"{raw_dir}/count_matrix_genes.tsv", header=None)[0].values
barcodes = pd.read_csv(f"{raw_dir}/count_matrix_barcodes.tsv", header=None)[0].values
meta = pd.read_csv(f"{raw_dir}/metadata.csv", index_col=0)

adata = sc.AnnData(X=mtx)
adata.obs_names = barcodes
adata.var_names = genes
adata.var_names_make_unique()
adata.obs = meta.loc[adata.obs_names].copy()
print(f"   读取完成: {adata.shape} (患者数: {adata.obs['orig.ident'].nunique()})")

print("2. 计算 QC 质控指标并出图...")
adata.var["mt"] = adata.var_names.str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.startswith(("RPS", "RPL"))
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo"], percent_top=None, log1p=False, inplace=True)

sc.pl.violin(
    adata,
    ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
    jitter=0.2,
    multi_panel=True,
    show=False,
)
plt.savefig(f"{out_dir}/01_qc_violin.png", bbox_inches="tight")
plt.close()

# 通用防呆质控过滤（确保流水线接入未清洗原始矩阵时自动拦截碎片与死细胞；GSE176078 已满足基线）
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
adata = adata[adata.obs["pct_counts_mt"] <= 20.0].copy()
# 注：若输入为未经去双细胞处理的原始队列，可取消下方注释启用按批次检测双细胞：
# sc.pp.scrublet(adata, batch_key="orig.ident")
# adata = adata[~adata.obs["predicted_doublet"]].copy()

# 保留原始 counts 备份，供后续差异分析或细胞通讯使用
adata.layers["counts"] = adata.X.copy()

print("3. 标准化、高变基因筛选与 PCA...")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.raw = adata  # 锁定 log1p 后的全基因表达矩阵

sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="orig.ident")
adata_hvg = adata[:, adata.var.highly_variable].copy()
sc.pp.scale(adata_hvg, max_value=10)
sc.tl.pca(adata_hvg, n_comps=50, svd_solver="arpack")

print("4. 先算一遍【去批次前】的 UMAP 作为对照...")
sc.pp.neighbors(adata_hvg, use_rep="X_pca", n_neighbors=15, n_pcs=30)
sc.tl.umap(adata_hvg)
adata.obsm["X_umap_before"] = adata_hvg.obsm["X_umap"].copy()
adata.obsm["X_pca"] = adata_hvg.obsm["X_pca"].copy()

print("5. 运行 Harmony 多患者去批次整合...")
ho = hm.run_harmony(adata.obsm["X_pca"][:, :30], adata.obs, "orig.ident", max_iter_harmony=20)
z_corr = ho.Z_corr
# 兼容不同版本 harmonypy 返回维度（确保为 cells x pcs）
if z_corr.shape[0] != adata.n_obs:
    z_corr = z_corr.T
adata.obsm["X_pca_harmony"] = z_corr

sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=15, n_pcs=30)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=0.5, flavor="igraph", n_iterations=2)

print("6. 绘制【Harmony 前 vs 后】对比图...")
fig, axes = plt.subplots(2, 2, figsize=(14, 11))
sc.pl.embedding(adata, basis="X_umap_before", color="orig.ident", ax=axes[0, 0], show=False, legend_loc=None, title="Before Harmony (by Patient)")
sc.pl.umap(adata, color="orig.ident", ax=axes[0, 1], show=False, legend_loc=None, title="After Harmony (by Patient)")
sc.pl.umap(adata, color="subtype", ax=axes[1, 0], show=False, title="After Harmony (by Cancer Subtype)")
sc.pl.umap(adata, color="leiden", ax=axes[1, 1], show=False, legend_loc="on data", title="Leiden Clusters (res=0.5)")
plt.tight_layout()
plt.savefig(f"{out_dir}/02_harmony_compare.png", dpi=200, bbox_inches="tight")
plt.close()

print("7. 保存预处理结果 h5ad...")
adata.write_h5ad(f"{out_dir}/brca_100k_harmony.h5ad")
print(f"全部完成！总耗时: {(time.time() - t0)/60:.2f} 分钟")
