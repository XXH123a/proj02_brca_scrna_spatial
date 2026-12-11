# 人类乳腺癌单细胞与空间转录组多组学自动化分析流程 (BRCA scRNA-seq & Spatial Pipeline)

基于 **Snakemake 9**、**Python (`Scanpy` / `inferCNVpy` / `LIANA`)**、**R (`Seurat v5` / `RCTD`)** 与 **`pytest`** 搭建的可复现肿瘤微环境（TME）多组学分析与自动化交付管线。

---

## 一、 核心架构与业务产出

| 模块 | 核心技术栈 | 数据规模与工程/生物学成果 |
| :--- | :--- | :--- |
| **Part 1: 质控、去批次与精细注释** | `Scanpy` + `Harmony` + `Wilcoxon` | 整合 `GSE176078` 26 例原发性乳腺癌共 `100,064` 个细胞，剔除残余双细胞后保留 **`100,051` 个细胞**；在原文 9 大类基础上精细拆分出 **16 个功能亚群**（含 `T_CD4`、`T_CD8`、`T_Treg`、`T_Cycling`、`NK_cells`、`pDC`、`CAFs`、`PVL` 等），并揭示 `ER+` / `HER2+` / `TNBC` 亚型间的免疫浸润差异。 |
| **Part 2: 恶性肿瘤上皮鉴定** | `inferCNVpy` + `GRCh38-2024-A GTF` | 匹配 `19,432` 个基因染色体坐标，以正常免疫/内皮细胞为二倍体基线，精准识别 `chr1q` 扩增、`chr6` 缺失等肿瘤特征（并排查出浆母细胞 `chr2` 免疫球蛋白高表达导致的假阳性滑窗信号），将混杂上皮成功拆分为 `Cancer_Epithelial`（CNV 均值 `0.0120`）与 `Normal_Epithelial`（均值 `0.0053`）。 |
| **Part 3: 细胞通讯与发育轨迹** | `LIANA` (`CellPhoneDB`/`CellChat`共识) + `DPT` | 检出 `40,972` 条配受体互作记录，锁定 `CAFs/Myeloid -> T_CD8/T_Treg/NK` 免疫抑制轴（`LGALS1-CD69/PTPRC`、`B2M/HLA-B-KLRC1`）；构建 `T_CD4 -> T_Treg` 单一真实谱系扩散拟时序，验证主控转录因子 `FOXP3` 沿伪时间激活上升。 |
| **Part 4: 空间转录组反卷积** | `Seurat v5` + `RCTD (spacexr)` | 将 10 万单细胞图谱映射至 `10x Visium` 乳腺癌切片，无监督空间域聚类高度吻合 H&E 病理癌巢边界，定量揭示 `Cancer_Epithelial`（占切片 `66.3%`）与间质免疫走廊（`CAFs` / `Myeloid` / `T_Treg` 共定位）之间的空间免疫排斥结构，修正单细胞解离造成的细胞比例偏倚。 |
| **Part 6: TCGA 临床队列生存验证** | `cBioPortal API` + `lifelines` + `SciPy` | 拉取并清洗 `1,069` 例 TCGA-BRCA 患者临床随访与表达数据，验证 `CD8A` 高表达显著延长总生存期（`Log-rank p = 0.0103`），并在千例大队列跨库复现 `TNBC` 亚型 `MKI67` 显著高表达特征（`Kruskal-Wallis p = 2.42e-90`）。 |
| **Part 5: 跨语言复现与工程化封装** | `R Seurat 5.5` + `Snakemake 9` + `pytest` | 在 R 端独立抽样复现 `Harmony` 聚类验证一致性；通过 `Snakemake` 实现 **4 套独立 Mamba 沙盒环境**动态调度，导出 `envs/*.yaml` 固化环境，并编写 `pytest` 自动化质量校验测试（图件完整性、配受体库、反卷积权重归一化检验全部 `PASSED`）。 |

---

## 二、 核心结果图展示

### Part 1: 质控、Harmony 去批次与细胞注释
![样本级质控小提琴图](01_qc_cluster/01_qc_violin_clean.png)
![Harmony去批次前后对比](01_qc_cluster/02_harmony_compare.png)
![肿瘤微环境经典Marker气泡图](02_annotation/03_canonical_markers_dotplot.png)
![三大乳腺癌亚型细胞比例堆叠图](02_annotation/06_subtype_proportion_barplot.png)

### Part 2: 拷贝数变异鉴定恶性癌上皮
![1-22号染色体CNV热图](03_advanced/07_cnv_chromosome_heatmap.png)
![CNV得分验证UMAP](03_advanced/08_cnv_score_validation_umap.png)
![CNV修正后最终16群注释图谱](03_advanced/09_umap_final_cnv_refined.png)

### Part 3: 细胞通讯与 CD4 -> Treg 拟时序分化
![LIANA配受体细胞通讯气泡图](03_advanced/10_cellcomm_liana_dotplot.png)
![CD4向Treg分化拟时序与FOXP3验证](03_advanced/11_tcell_pseudotime_umap.png)

### Part 4: 10x Visium 空间域识别与 RCTD 反卷积
![Visium空间UMI与空间域聚类](04_spatial/12_visium_qc_and_clusters.png)
![RCTD细胞空间分布映射](04_spatial/13_visium_rctd_spatial_map.png)
![空间细胞共定位相关性热图](04_spatial/14_visium_celltype_correlation.png)

### Part 5: R 语言 Seurat v5 独立交叉验证
![Seurat v5 R语言交叉验证](05_seurat_r/15_seurat_v5_harmony_umap.png)

---


### Part 6: TCGA-BRCA 临床生存与跨队列亚型验证
![TCGA生存曲线与亚型验证](06_tcga_clinical/16_tcga_brca_survival_subtype.png)

## 三、 自动化校验与快速复现

```bash
# 1. Snakemake 全流程依赖图试运行检验
snakemake -s workflow/Snakefile -n --cores 4

# 2. pytest 自动化交付质量测试
pytest -v tests/test_pipeline.py
