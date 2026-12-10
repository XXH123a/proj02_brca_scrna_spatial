# Multi-Omics Tumor Microenvironment Pipeline: scRNA-seq & Spatial Transcriptomics (BRCA)

An automated, reproducible single-cell & spatial transcriptomics bioinformatics pipeline built with **Snakemake**, **Python (Scanpy / inferCNVpy / LIANA)**, **R (Seurat v5 / RCTD)**, and **pytest**.

## Pipeline Architecture
- **Part 1 (QC, Batch Correction & Annotation):** Processed 100,064 breast cancer cells across 26 patients (`GSE176078`) using `Scanpy` + `Harmony`, identifying 16 TME subpopulations (including CD4/CD8/Treg/Cycling T, NK cells, pDCs, CAFs, PVL) and removing residual doublets (100,051 cells retained).
- **Part 2 (Malignant Cell Identification):** Implemented chromosomal copy number variation inference (`inferCNVpy`) using GRCh38 GTF coordinates (`19,432` matched genes), separating `Cancer_Epithelial` (mean CNV score `0.0120`) from `Normal_Epithelial` (`0.0053`), including chr1q gain / chr6 loss signatures.
- **Part 3 (Cell-Cell Communication & Pseudotime):** Ran consensus ligand-receptor analysis (`LIANA`: CellPhoneDB/CellChat/Connectome/NATMI/SingleCellSignalR) and Diffusion Pseudotime (`DPT`), uncovering `CAFs/Myeloid -> T_CD8/T_Treg/NK` immunosuppressive axes (`LGALS1-CD69/PTPRC`, `B2M/HLA-B-KLRC1`).
- **Part 4 (Spatial Deconvolution):** Integrated scRNA-seq atlas with 10x Visium BRCA slice via `Seurat v5` + `RCTD`, revealing spatial immune exclusion and peri-tumoral co-localization of `CAFs`, `Myeloid`, and `T_Treg`.
- **Engineering & QC Automation:** Modular multi-environment orchestration via `Snakemake 9`, frozen Conda specs (`envs/*.yaml`), and automated output validation (`pytest`).

## Key Results
![Harmony Integration](01_qc_cluster/02_harmony_compare.png)
![Canonical Markers](02_annotation/03_canonical_markers_dotplot.png)
![CNV Heatmap](03_advanced/07_cnv_chromosome_heatmap.png)
![Cell-Cell Communication](03_advanced/10_cellcomm_liana_dotplot.png)
![Spatial Deconvolution](04_spatial/13_visium_rctd_spatial_map.png)
![Spatial Co-localization](04_spatial/14_visium_celltype_correlation.png)

## Quick Verification
```bash
# Dry-run Snakemake DAG
snakemake -s workflow/Snakefile -n --cores 4

# Run automated pytest quality checks
pytest -v tests/test_pipeline.py
![CD4 to Treg Pseudotime](03_advanced/11_tcell_pseudotime_umap.png)
![Seurat v5 R Validation](05_seurat_r/15_seurat_v5_harmony_umap.png)
