import csv
from pathlib import Path

def test_expected_figures_exist_and_nonempty():
    figures = [
        "01_qc_cluster/01_qc_violin_clean.png",
        "01_qc_cluster/02_harmony_compare.png",
        "02_annotation/03_canonical_markers_dotplot.png",
        "02_annotation/05_umap_manual_annotated.png",
        "02_annotation/06_subtype_proportion_barplot.png",
        "03_advanced/07_cnv_chromosome_heatmap.png",
        "03_advanced/08_cnv_score_validation_umap.png",
        "03_advanced/10_cellcomm_liana_dotplot.png",
        "03_advanced/11_tcell_pseudotime_umap.png",
        "04_spatial/12_visium_qc_and_clusters.png",
        "04_spatial/13_visium_rctd_spatial_map.png",
        "04_spatial/14_visium_celltype_correlation.png",
        "05_seurat_r/15_seurat_v5_harmony_umap.png",
        "06_tcga_clinical/16_tcga_brca_survival_subtype.png",
    ]
    for fig in figures:
        p = Path(fig)
        assert p.exists(), f"Missing figure: {fig}"
        assert p.stat().st_size > 10_000, f"Figure too small/corrupt: {fig}"

def test_liana_cellcomm_results_valid():
    p = Path("03_advanced/liana_cellcomm_all_results.csv")
    assert p.exists()
    with p.open() as f:
        reader = csv.reader(f)
        header = next(reader)
        assert "ligand_complex" in header and "receptor_complex" in header
        rows = sum(1 for _ in reader)
    assert rows > 10_000

def test_rctd_weights_normalized():
    p = Path("04_spatial/rctd_spot_celltype_weights.csv")
    assert p.exists()
    valid_spots = 0
    total_spots = 0
    with p.open() as f:
        reader = csv.reader(f)
        header = next(reader)
        assert len(header) >= 16
        for row in reader:
            total_spots += 1
            if "NA" in row[1:] or "NaN" in row[1:]:
                continue
            s = sum(float(x) for x in row[1:])
            assert abs(s - 1.0) < 1e-2
            valid_spots += 1
    assert total_spots > 3000
    assert valid_spots / total_spots > 0.95

def test_tcga_clinical_cohort_valid():
    p = Path("06_tcga_clinical/tcga_brca_merged.csv")
    assert p.exists()
    with p.open() as f:
        reader = csv.reader(f)
        header = next(reader)
        assert "OS_MONTHS" in header and "EVENT" in header and "CD8A" in header
        rows = sum(1 for _ in reader)
    assert rows > 1000
