# 人类乳腺癌单细胞转录组与空间转录组自动化分析流程 (BRCA scRNA-seq & Spatial Pipeline)

本项目围绕乳腺癌肿瘤微环境，联合分析十万级单细胞转录组、10x Visium 空间切片与千例 TCGA-BRCA 外部临床队列，完整覆盖质控去批次、细胞精细注释、恶性上皮推断、细胞通讯与拟时序分析、空间反卷积及生存预后验证。工程层面上，以 Snakemake 统筹调度 Python（Scanpy / inferCNVpy / LIANA / lifelines）与 R（RCTD / Seurat v5  ）跨语言模块，结合 Mamba 多环境依赖隔离与 pytest 自动化校验，实现分析流程的标准化执行与可复现开源交付。

---

## 一、 核心架构与业务产出

| 模块 | 核心技术栈 | 数据规模与工程/生物学成果 |
| :--- | :--- | :--- |
| **Part 1: 质控、去批次与精细注释** | `Scanpy` + `Harmony` + `Wilcoxon` | 整合 `GSE176078` 26 例原发性乳腺癌共 100,064 个细胞，剔除残余双细胞后保留 100,051 个细胞；结合经典标记基因精细注释出 16 个微环境亚群（含 `T_CD4`、`T_CD8`、`T_Treg`、`NK_cells`、`pDC`、`CAFs`、`PVL` 等），并对比 `ER+` / `HER2+` / `TNBC` 亚型间的细胞组成差异。 |
| **Part 2: 恶性肿瘤上皮推断** | `inferCNVpy` + `GRCh38-2024-A GTF` | 匹配 19,432 个基因染色体坐标，以正常免疫/内皮细胞为二倍体基线，推断出上皮细胞大尺度染色体拷贝数偏移（如 `chr1q` 扩增、`chr6` 缺失趋势），并主动排查浆母细胞 `chr2` 免疫球蛋白高表达导致的假阳性滑窗信号；结合 `0.008` 阈值拆分 `Cancer_Epithelial` 与 `Normal_Epithelial`（原文金标准组间均值 `0.0120` 对比 `0.0053`）。 |
| **Part 3: 细胞通讯预测与状态轨迹** | `LIANA` (`CellPhoneDB`/`CellChat`共识) + `DPT` | 基于多算法共识排秩筛选高置信度配受体组合，提示 `CAFs/Myeloid` 与 `T_CD8/T_Treg/NK` 之间存在潜在免疫调控信号（如 `LGALS1-CD69/PTPRC`、`B2M/HLA-B-KLRC1`）；构建 `CD4+ T` 至 `Treg` 单一谱系扩散拟时序，刻画连续转录状态过渡特征及 `FOXP3` 沿伪时间梯度升高趋势。 |
| **Part 4: 空间转录组反卷积与 R 端复现** | `R Seurat v5` + `RCTD (spacexr)` | 将单细胞图谱映射至 `10x Visium` 乳腺癌公开切片，估算全片恶性上皮转录特征平均权重约 66.3%（`T_CD8` 仅 0.61%），空间相关性提示恶性上皮富集区与 `CAFs`/`Myeloid`/`T_Treg` 共定位基质区呈明显空间互斥分布特征；并在 R 端 `Seurat v5` 独立抽样复现 `Harmony` 聚类验证跨语言一致性。 |
| **Part 5: 独立外部临床队列验证（TCGA）** | `cBioPortal API` + `lifelines` + `SciPy` | 作为独立外部队列验证分支，拉取并清洗 1,069 例 TCGA-BRCA 患者临床随访与表达数据，提示 `CD8A` 高表达与较好总生存期显著相关（`Log-rank p = 0.0103`），并在千例队列复现 `TNBC` 亚型 `MKI67` 显著高表达特征（`Kruskal-Wallis p = 2.42e-90`）。 |
| **Part 6: 全流程工程化封装与自动化校验** | `Snakemake` + `Mamba YAML` + `pytest` | 将全流程串联封装为统一有向无环图（DAG），实现 4 套独立沙盒环境动态调度，导出 `envs/*.yaml` 环境固化清单，并编写 `pytest` 自动化交付校验（图件完整性、配受体结果、空间反卷积权重归一化检验全部 `PASSED`）。 |

---

## 二、 核心结果图展示

### Part 1: 质控、Harmony 去批次与细胞注释
![样本级质控小提琴图](01_qc_cluster/01_qc_violin_clean.png)
![Harmony去批次前后对比](01_qc_cluster/02_harmony_compare.png)
![肿瘤微环境经典Marker气泡图](02_annotation/03_canonical_markers_dotplot.png)
![三大乳腺癌亚型细胞比例堆叠图](02_annotation/06_subtype_proportion_barplot.png)

### Part 2: 拷贝数变异推断恶性癌上皮
![1-22号染色体CNV热图](03_advanced/07_cnv_chromosome_heatmap.png)
![CNV得分验证UMAP](03_advanced/08_cnv_score_validation_umap.png)
![CNV修正后最终16群注释图谱](03_advanced/09_umap_final_cnv_refined.png)

### Part 3: 细胞通讯预测与 CD4 -> Treg 状态轨迹
![LIANA配受体细胞通讯气泡图](03_advanced/10_cellcomm_liana_dotplot.png)
![CD4向Treg分化拟时序与FOXP3趋势](03_advanced/11_tcell_pseudotime_umap.png)

### Part 4: 10x Visium 空间域识别、RCTD 反卷积与 R 语言交叉验证
![Visium空间UMI与空间域聚类](04_spatial/12_visium_qc_and_clusters.png)
![RCTD细胞空间分布映射](04_spatial/13_visium_rctd_spatial_map.png)
![空间细胞共定位相关性热图](04_spatial/14_visium_celltype_correlation.png)
![Seurat v5 R语言交叉验证](05_seurat_r/15_seurat_v5_harmony_umap.png)

### Part 5: TCGA-BRCA 独立临床生存与亚型交叉验证
![TCGA生存曲线与亚型验证](06_tcga_clinical/16_tcga_brca_survival_subtype.png)

---

## 三、 Part 6 自动化校验与快速复现

```bash
# 1. Snakemake 全流程依赖图试运行检验
snakemake -s workflow/Snakefile -n --cores 4

# 2. pytest 自动化交付质量测试
pytest -v tests/test_pipeline.py
