import os
import scipy.io
import pandas as pd
import scanpy as sc

print("1. 读取 Part 3 完成的 10 万细胞最终图谱...")
adata = sc.read_h5ad("03_advanced/brca_100k_final.h5ad")

# 每类细胞最多抽样 500 个，保持各细胞亚群特征均衡且加速 RCTD 计算
sampled_idx = []
for ct, df_sub in adata.obs.groupby("celltype_final", observed=True):
    n_take = min(500, len(df_sub))
    sampled_idx.extend(df_sub.sample(n=n_take, random_state=42).index.tolist())

ref = adata[sampled_idx].copy()
print(f"   抽样完成: 共 {ref.n_obs} 个参考细胞，涵盖 {ref.obs['celltype_final'].nunique()} 种细胞类型")

# 导出原始整数 counts 矩阵（注意转置为 基因 x 细胞，符合 Seurat ReadMtx 格式）
out_dir = "04_spatial/sc_ref_for_rctd"
os.makedirs(out_dir, exist_ok=True)
counts_gx_c = ref.layers["counts"].T.tocsc()
scipy.io.mmwrite(f"{out_dir}/matrix.mtx", counts_gx_c)

pd.Series(ref.var_names).to_csv(f"{out_dir}/features.tsv", index=False, header=False)
pd.Series(ref.obs_names).to_csv(f"{out_dir}/barcodes.tsv", index=False, header=False)
ref.obs[["celltype_final"]].to_csv(f"{out_dir}/celltype_ref.csv")
print("导出完成！准备移交给 R (sc_r) 运行 RCTD...")
