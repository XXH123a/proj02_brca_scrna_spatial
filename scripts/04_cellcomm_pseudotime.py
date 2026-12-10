import os
import time
import numpy as np
import pandas as pd
import scanpy as sc
import liana as li
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

t0 = time.time()
sc.settings.verbosity = 2
sc.set_figure_params(dpi=150, facecolor="white", frameon=False)

in_file = "03_advanced/brca_100k_cnv.h5ad"
out_dir = "03_advanced"
os.makedirs(out_dir, exist_ok=True)

print("1. 读取 Part 2 带 CNV 得分的 10 万细胞矩阵...")
adata = sc.read_h5ad(in_file)

print("2. 利用 cnv_score >= 0.008 将混杂的 Epithelial 正式拆分为恶性癌上皮 vs 正常上皮...")
celltype_final = adata.obs["celltype_manual"].astype(str).copy()
mask_epi = celltype_final == "Epithelial"
celltype_final[mask_epi & (adata.obs["cnv_score"] >= 0.008)] = "Cancer_Epithelial"
celltype_final[mask_epi & (adata.obs["cnv_score"] < 0.008)] = "Normal_Epithelial"
# Epithelial_Cycling 本身属于增殖期癌细胞，这里合并观察或保留细分均可
adata.obs["celltype_final"] = celltype_final.astype("category")
print(adata.obs["celltype_final"].value_counts().to_string())

# 输出 100 分最终完整注释 UMAP (300 dpi)
fig, ax = plt.subplots(figsize=(9.5, 7))
sc.pl.umap(adata, color="celltype_final", ax=ax, show=False, title="BRCA TME Final Annotation (CNV-Refined)")
plt.savefig(f"{out_dir}/09_umap_final_cnv_refined.png", dpi=300, bbox_inches="tight")
plt.close()

print("3. 运行 LIANA 细胞通讯共识分析 (包含 CellPhoneDB/CellChat 等核心配受体对)...")
# 注意：基于 adata.raw (log1p 标准化全基因矩阵) 进行计算
li.mt.rank_aggregate(
    adata,
    groupby="celltype_final",
    resource_name="consensus",
    expr_prop=0.1,
    use_raw=True,
    n_perms=100,
    verbose=True,
)

comm_res = adata.uns["liana_res"].copy()
comm_res.to_csv(f"{out_dir}/liana_cellcomm_all_results.csv", index=False)
print(f"   共检测到显著互作配受体对记录数: {len(comm_res)}")

# 聚焦最核心的肿瘤免疫逃逸路径：由 Cancer_Epithelial / CAFs / Myeloid 发向 T_CD8 / T_Treg 的高置信度信号
focus_sources = ["Cancer_Epithelial", "CAFs", "Myeloid"]
focus_targets = ["T_CD8", "T_Treg", "NK_cells"]
top_comm = comm_res[
    comm_res["source"].isin(focus_sources) & comm_res["target"].isin(focus_targets)
].sort_values("magnitude_rank").head(30)
print("\n=== 肿瘤/基质/髓系 -> 杀伤T/调节T/NK Top 15 高置信度配受体对 ===")
print(top_comm[["source", "target", "ligand_complex", "receptor_complex", "magnitude_rank", "specificity_rank"]].head(15).to_string(index=False))

# 绘制高质量细胞通讯气泡图 (300 dpi PNG + PDF)
p = li.pl.dotplot(
    adata=adata,
    colour="magnitude_rank",
    size="specificity_rank",
    inverse_colour=True,
    inverse_size=True,
    source_labels=focus_sources,
    target_labels=focus_targets,
    top_n=20,
    orderby="magnitude_rank",
    orderby_ascending=True,
    figure_size=(11, 8.5),
)
fig = p.draw()
fig.savefig(f"{out_dir}/10_cellcomm_liana_dotplot.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{out_dir}/10_cellcomm_liana_dotplot.pdf", bbox_inches="tight")
plt.close(fig)

print("4. 提取 CD4+ T -> Treg 单一真实谱系运行扩散拟时序轨迹分析 (Diffusion Pseudotime)...")
t_sub = adata[adata.obs["celltype_final"].isin(["T_CD4", "T_Treg"])].copy()
sc.pp.neighbors(t_sub, use_rep="X_pca_harmony", n_neighbors=20, n_pcs=30, transformer="sklearn")
sc.tl.umap(t_sub)
sc.tl.diffmap(t_sub)

cd4_idx = np.where(t_sub.obs["celltype_final"] == "T_CD4")[0]
il7r_vals = t_sub.raw[t_sub.obs_names[cd4_idx], "IL7R"].X.toarray().ravel()
foxp3_vals = t_sub.raw[t_sub.obs_names[cd4_idx], "FOXP3"].X.toarray().ravel()
t_sub.uns["iroot"] = int(cd4_idx[np.argmax(il7r_vals - foxp3_vals)])
sc.tl.dpt(t_sub)

vmax = float(np.quantile(t_sub.obs["dpt_pseudotime"], 0.99))
fig, axes = plt.subplots(1, 3, figsize=(19, 5.2))
sc.pl.umap(t_sub, color="celltype_final", ax=axes[0], show=False, title="CD4+ T -> Treg Lineage")
sc.pl.umap(t_sub, color="dpt_pseudotime", ax=axes[1], cmap="plasma", vmax=vmax, show=False, title="Pseudotime (Root: IL7R+ T_CD4)")
sc.pl.umap(t_sub, color="FOXP3", use_raw=True, ax=axes[2], cmap="Reds", show=False, title="FOXP3 (Treg Master Regulator)")
plt.tight_layout()
plt.savefig(f"{out_dir}/11_tcell_pseudotime_umap.png", dpi=300, bbox_inches="tight")
plt.close()

print("5. 保存最终完成注释与细胞通讯的 h5ad...")
adata.write_h5ad(f"{out_dir}/brca_100k_final.h5ad")
print(f"Part 3 全部完成！总耗时: {(time.time() - t0)/60:.2f} 分钟")
