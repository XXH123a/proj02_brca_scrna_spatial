# Multi-Omics Tumor Microenvironment Pipeline: scRNA-seq & Spatial Transcriptomics (BRCA)

An automated, reproducible single-cell & spatial transcriptomics bioinformatics pipeline built with **Snakemake 9**, **Python (Scanpy / inferCNVpy / LIANA)**, **R (Seurat v5 / RCTD)**, and **pytest**.

## Pipeline Architecture
- **Part 1 (QC, Batch Correction & Annotation):** Processed 100,064 breast cancer cells across 26 patients (`GSE176078`) using `Scanpy` + `Harmony`, identifying 16 TME subpopulations (including CD4/CD8/Treg/Cycling T, NK cells, pDCs, CAFs, PVL) and removing residual doublets (`100,051` cells retained).
- **Part 2 (Malignant Cell Identification):** Implemented chromosomal copy number variation inference (`inferCNVpy`) using GRCh38 GTF coordinates (`19,432` matched genes), separating `Cancer_Epithelial` (mean CNV score `0.0120`) from `Normal_Epithelial` (`0.0053`), including chr1q gain / chr6 loss signatures.
- **Part 3 (Cell-Cell Communication & Pseudotime):** Ran consensus ligand-receptor analysis (`LIANA`: CellPhoneDB/CellChat/Connectome/NATMI/SingleCellSignalR) and lineage-specific Diffusion Pseudotime (`DPT`: `T_CD4 -> T_Treg` with `FOXP3` activation), uncovering `CAFs/Myeloid -> T_CD8/T_Treg/NK` immunosuppressive axes (`LGALS1-CD69/PTPRC`, `B2M/HLA-B-KLRC1`).
- **Part 4 (Spatial Deconvolution):** Integrated scRNA-seq atlas with 10x Visium BRCA slice via `Seurat v5` + `RCTD`, revealing spatial immune exclusion and peri-tumoral co-localization of `CAFs`, `Myeloid`, and `T_Treg`.
- **Part 5 (Cross-Language R Validation & Engineering Automation):** Independently validated clustering & Harmony integration in `R Seurat v5.5.1`; orchestrated multi-environment workflows via `Snakemake 9`, frozen Conda specs (`envs/*.yaml`), and automated output validation (`pytest 9`).

## Key Results Showcase

### Part 1: Quality Control, Harmony Integration & Subtype Composition
![Per-Sample QC Violin](01_qc_cluster/01_qc_violin_clean.png)
![Harmony Integration](01_qc_cluster/02_harmony_compare.png)
![Canonical Markers](02_annotation/03_canonical_markers_dotplot.png)
![Subtype Composition](02_annotation/06_subtype_proportion_barplot.png)

### Part 2: Malignant Cell Separation via inferCNVpy
![CNV Heatmap](03_advanced/07_cnv_chromosome_heatmap.png)
![CNV Validation UMAP](03_advanced/08_cnv_score_validation_umap.png)
![Final CNV-Refined Annotation](03_advanced/09_umap_final_cnv_refined.png)

### Part 3: Cell-Cell Communication & CD4-to-Treg Pseudotime
![Cell-Cell Communication](03_advanced/10_cellcomm_liana_dotplot.png)
![CD4 to Treg Pseudotime](03_advanced/11_tcell_pseudotime_umap.png)

### Part 4: 10x Visium Spatial Domains & RCTD Deconvolution
![Visium QC and Spatial Domains](04_spatial/12_visium_qc_and_clusters.png)
![Spatial Deconvolution](04_spatial/13_visium_rctd_spatial_map.png)
![Spatial Co-localization](04_spatial/14_visium_celltype_correlation.png)

### Part 5: R Seurat v5 Cross-Validation
![Seurat v5 R Validation](05_seurat_r/15_seurat_v5_harmony_umap.png)

## Quick Verification
```bash
# Dry-run Snakemake DAG
snakemake -s workflow/Snakefile -n --cores 4

# Run automated pytest quality checks
pytest -v tests/test_pipeline.py
