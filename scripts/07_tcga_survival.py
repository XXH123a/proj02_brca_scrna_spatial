import os
import json
import urllib.request
import numpy as np
import pandas as pd
from scipy import stats
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
import seaborn as sns
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out_dir = "06_tcga_clinical"
os.makedirs(out_dir, exist_ok=True)
STUDY = "brca_tcga_pan_can_atlas_2018"
PROFILE = f"{STUDY}_rna_seq_v2_mrna"
BASE = "https://www.cbioportal.org/api"

def api_get(url):
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Python-Bioinfo/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))

def api_post(url, payload):
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(
        url, data=data, method="POST",
        headers={"Accept": "application/json", "Content-Type": "application/json", "User-Agent": "Python-Bioinfo/1.0"}
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))

print("1. 通过 cBioPortal REST API 拉取 TCGA-BRCA 患者临床生存信息...")
clin_raw = api_get(f"{BASE}/studies/{STUDY}/clinical-data?clinicalDataType=PATIENT&pageSize=100000")
clin_df = pd.DataFrame(clin_raw).pivot(index="patientId", columns="clinicalAttributeId", values="value")

# 清洗生存状态与生存时间 (1:DECEASED -> 1, 0:LIVING -> 0)
clin = clin_df[["OS_MONTHS", "OS_STATUS", "SUBTYPE"]].copy()
clin["OS_MONTHS"] = pd.to_numeric(clin["OS_MONTHS"], errors="coerce")
clin["EVENT"] = clin["OS_STATUS"].map({"1:DECEASED": 1, "0:LIVING": 0})
clin = clin.dropna(subset=["OS_MONTHS", "EVENT"])
clin = clin[clin["OS_MONTHS"] > 0]
print(f"   清洗后有效随访患者数: {len(clin)} | 死亡事件数: {int(clin['EVENT'].sum())}")

print("2. 拉取原位肿瘤样本列表及 5 个核心标志基因 RNA-seq 表达量...")
samples = api_get(f"{BASE}/studies/{STUDY}/samples?pageSize=5000")
sample_to_patient = {s["sampleId"]: s["patientId"] for s in samples if s["sampleId"].endswith("-01")}

gene_map = {925: "CD8A", 4288: "MKI67", 3956: "LGALS1", 50943: "FOXP3", 3821: "KLRC1"}
mol_raw = api_post(
    f"{BASE}/molecular-profiles/{PROFILE}/molecular-data/fetch?projection=SUMMARY",
    {"sampleIds": list(sample_to_patient.keys()), "entrezGeneIds": list(gene_map.keys())}
)
mol_df = pd.DataFrame(mol_raw)
mol_df["gene"] = mol_df["entrezGeneId"].map(gene_map)
expr_df = mol_df.pivot_table(index="patientId", columns="gene", values="value", aggfunc="mean")
expr_df = np.log2(expr_df + 1.0)

merged = clin.join(expr_df, how="inner")
merged.to_csv(f"{out_dir}/tcga_brca_merged.csv")
print(f"   成功对齐临床与表达数据患者数: {len(merged)}")

print("3. 进行 Kaplan-Meier 生存分析与 Log-rank 检验...")
fig, axes = plt.subplots(2, 2, figsize=(13, 10))
kmf = KaplanMeierFitter()

for ax, gene in zip([axes[0, 0], axes[0, 1], axes[1, 0]], ["CD8A", "MKI67", "LGALS1"]):
    med = merged[gene].median()
    high = merged[merged[gene] >= med]
    low = merged[merged[gene] < med]
    res = logrank_test(high["OS_MONTHS"], low["OS_MONTHS"], high["EVENT"], low["EVENT"])
    print(f"   [{gene}] High(n={len(high)}) vs Low(n={len(low)}) Log-rank p = {res.p_value:.4e}")

    kmf.fit(high["OS_MONTHS"], high["EVENT"], label=f"{gene} High (n={len(high)})")
    kmf.plot_survival_function(ax=ax, ci_show=False, color="#D62728", linewidth=2)
    kmf.fit(low["OS_MONTHS"], low["EVENT"], label=f"{gene} Low (n={len(low)})")
    kmf.plot_survival_function(ax=ax, ci_show=False, color="#1F77B4", linewidth=2)
    ax.set_title(f"TCGA-BRCA Overall Survival: {gene}\n(Log-rank p = {res.p_value:.4g})", fontweight="bold")
    ax.set_xlabel("Overall Survival (Months)")
    ax.set_ylabel("Survival Probability")
    ax.legend(frameon=False)

# 右下图：用 TCGA 大样本交叉验证单细胞 Part 1 发现（Basal/TNBC 亚型 MKI67 增殖显著最高）
sub_df = merged[merged["SUBTYPE"].isin(["BRCA_LumA", "BRCA_LumB", "BRCA_Her2", "BRCA_Basal"])].copy()
order = ["BRCA_LumA", "BRCA_LumB", "BRCA_Her2", "BRCA_Basal"]
groups = [sub_df[sub_df["SUBTYPE"] == s]["MKI67"].dropna() for s in order]
f_stat, kw_p = stats.kruskal(*groups)
label_map = {"BRCA_LumA": "LumA\n(ER+)", "BRCA_LumB": "LumB\n(ER+)", "BRCA_Her2": "HER2+", "BRCA_Basal": "Basal\n(TNBC)"}
sub_df["SubtypeLabel"] = sub_df["SUBTYPE"].map(label_map)
order_lbl = ["LumA\n(ER+)", "LumB\n(ER+)", "HER2+", "Basal\n(TNBC)"]
sns.boxplot(data=sub_df, x="SubtypeLabel", y="MKI67", hue="SubtypeLabel", order=order_lbl, palette="Set2", showfliers=False, width=0.55, legend=False, ax=axes[1, 1])
sns.stripplot(data=sub_df, x="SubtypeLabel", y="MKI67", order=order_lbl, color="#333333", size=2.0, alpha=0.35, jitter=0.22, ax=axes[1, 1])
axes[1, 1].set_xlabel("")
axes[1, 1].set_title(f"TCGA Validation: MKI67 across Subtypes\n(Kruskal-Wallis p = {kw_p:.2e})", fontweight="bold")
axes[1, 1].set_ylabel("log2(Expression + 1)")
print(f"   [亚型 MKI67 跨队列验证] Kruskal-Wallis p = {kw_p:.4e}")

plt.tight_layout()
plt.savefig(f"{out_dir}/16_tcga_brca_survival_subtype.png", dpi=300, bbox_inches="tight")
plt.savefig(f"{out_dir}/16_tcga_brca_survival_subtype.pdf", bbox_inches="tight")
plt.close()
print("[Part 6] TCGA-BRCA 临床队列验证全部完成！")
