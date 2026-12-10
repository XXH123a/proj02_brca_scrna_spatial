import os
import re
import gzip
import time
import scanpy as sc
import infercnvpy as cnv
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

t0 = time.time()
sc.settings.verbosity = 2
sc.set_figure_params(dpi=150, facecolor="white", frameon=False)

in_file = "02_annotation/brca_100k_manual_annotated.h5ad"
gtf_file = os.path.expanduser("~/med_bioinfo/00_ref_db/refdata-gex-GRCh38-2024-A/genes/genes.gtf.gz")
out_dir = "03_advanced"
os.makedirs(out_dir, exist_ok=True)

print("1. 读取 Part 1 注释好的 10 万细胞矩阵...")
adata = sc.read_h5ad(in_file)

print("2. 用纯 Python 原生解析 GRCh38 GTF 获取基因染色体坐标（零外部依赖）...")
gene_pos = {}
pat = re.compile(r'gene_name "([^"]+)"')
with gzip.open(gtf_file, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        parts = line.split("\t", 9)
        if parts[2] != "gene":
            continue
        chrom = parts[0]
        if not chrom.startswith("chr"):
            continue
        m = pat.search(parts[8])
        if m:
            gname = m.group(1)
            if gname not in gene_pos:
                gene_pos[gname] = (chrom, int(parts[3]), int(parts[4]))

pos_df = pd.DataFrame.from_dict(gene_pos, orient="index", columns=["chromosome", "start", "end"])
adata.var["chromosome"] = adata.var_names.map(pos_df["chromosome"])
adata.var["start"] = adata.var_names.map(pos_df["start"])
adata.var["end"] = adata.var_names.map(pos_df["end"])
matched_genes = adata.var["chromosome"].notna().sum()
print(f"   成功匹配到染色体坐标的基因数: {matched_genes} / {adata.n_vars}")

print("3. 运行 inferCNVpy (以 Endothelial / T_CD4 / T_CD8 / Myeloid 为正常二倍体参考)...")
ref_cats = ["Endothelial", "T_CD4", "T_CD8", "Myeloid"]
cnv.tl.infercnv(
    adata,
    reference_key="celltype_manual",
    reference_cat=ref_cats,
    window_size=250,
    n_jobs=16,
)

print("4. 基于 CNV 谱进行降维、聚类并计算单细胞恶性度 CNV Score...")
cnv.tl.pca(adata)
cnv.pp.neighbors(adata, transformer="sklearn")
cnv.tl.leiden(adata, resolution=0.3)
cnv.tl.umap(adata)
cnv.tl.cnv_score(adata)

print("5. 绘制 1-22 号染色体 CNV 热图与 UMAP 验证图...")
cnv.pl.chromosome_heatmap(adata, groupby="celltype_manual", show=False)
plt.savefig(f"{out_dir}/07_cnv_chromosome_heatmap.png", dpi=300, bbox_inches="tight")
plt.close()

fig, axes = plt.subplots(1, 3, figsize=(20, 5.5))
sc.pl.umap(adata, color="cnv_score", ax=axes[0], cmap="viridis", show=False, title="CNV Score (Malignancy)")
sc.pl.umap(adata, color="cnv_leiden", ax=axes[1], show=False, title="CNV Leiden Clusters")
sc.pl.umap(adata, color="celltype_major", ax=axes[2], show=False, title="Author Ground-Truth")
plt.tight_layout()
plt.savefig(f"{out_dir}/08_cnv_score_validation_umap.png", dpi=300, bbox_inches="tight")
plt.close()

epi = adata[adata.obs["celltype_manual"].isin(["Epithelial", "Epithelial_Cycling", "Myoepithelial"])]
print("\n=== 上皮群体 CNV Score 统计验证 (检验癌上皮得分是否显著高于正常上皮) ===")
print(epi.obs.groupby("celltype_major", observed=True)["cnv_score"].describe().round(4).to_string())

print("6. 保存带 CNV 结果的 h5ad...")
adata.write_h5ad(f"{out_dir}/brca_100k_cnv.h5ad")
print(f"Part 2 inferCNVpy 全部完成！耗时: {(time.time() - t0)/60:.2f} 分钟")
