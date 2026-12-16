#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate an 8-slide BRCA bioinformatics interview portfolio.

Requirements:
    pip install python-pptx pillow

Usage:
    1. Put this script in the project root beside the image folders.
    2. Keep the image names/folder structure listed in IMAGE_FILES below.
    3. Run: python generate_ppt.py

Missing images do not stop generation. A placeholder or the specified fallback
metrics/workflow will be rendered instead. All inserted images are fitted
proportionally inside their target boxes (never stretched).
"""

from __future__ import annotations

import argparse
import logging
import math
from pathlib import Path
from typing import Optional, Sequence, Tuple

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE, MSO_CONNECTOR
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt


# -----------------------------------------------------------------------------
# Theme and page geometry
# -----------------------------------------------------------------------------
SLIDE_W = 13.333
SLIDE_H = 7.5

NAVY = "0F4C81"
BLUE = "1B6CA8"
RED = "D9534F"
TEAL = "0D9488"
LIGHT = "F4F7FA"
BORDER = "DCE4EE"
TEXT = "263445"
MUTED = "657487"
WHITE = "FFFFFF"
PALE_BLUE = "EAF1F7"
PALE_RED = "FBEFEE"
PALE_TEAL = "EAF6F4"

FONT_CN = "Microsoft YaHei"
FONT_LATIN = "Arial"

BODY_TOP = 1.72
BODY_BOTTOM = 7.15
BODY_H = BODY_BOTTOM - BODY_TOP

logging.basicConfig(level=logging.INFO, format="[%(levelname)s] %(message)s")


# -----------------------------------------------------------------------------
# Image paths (relative to the script / selected asset directory)
# -----------------------------------------------------------------------------
IMAGE_FILES = {
    "cellranger_qc": "00_cellranger_qc.png",
    "qc_violin": "01_qc_cluster/01_qc_violin_clean.png",
    "harmony_compare": "01_qc_cluster/02_harmony_compare.png",
    "marker_dotplot": "02_annotation/03_canonical_markers_dotplot.png",
    "subtype_proportion": "02_annotation/06_subtype_proportion_barplot.png",
    "cnv_heatmap": "03_advanced/07_cnv_chromosome_heatmap.png",
    "cnv_umap": "03_advanced/08_cnv_score_validation_umap.png",
    "liana_dotplot": "03_advanced/10_cellcomm_liana_dotplot.png",
    "tcell_pseudotime": "03_advanced/11_tcell_pseudotime_umap.png",
    "visium_map": "04_spatial/13_visium_rctd_spatial_map.png",
    "visium_corr": "04_spatial/14_visium_celltype_correlation.png",
    "tcga_survival": "06_tcga_clinical/16_tcga_brca_survival_subtype.png",
    "seurat_umap": "05_seurat_r/15_seurat_v5_harmony_umap.png",
}


# -----------------------------------------------------------------------------
# Low-level drawing helpers
# -----------------------------------------------------------------------------
def rgb(hex_color: str) -> RGBColor:
    value = hex_color.strip().replace("#", "")
    return RGBColor(int(value[0:2], 16), int(value[2:4], 16), int(value[4:6], 16))


def set_fill(shape, color: str) -> None:
    shape.fill.solid()
    shape.fill.fore_color.rgb = rgb(color)


def set_line(shape, color: Optional[str] = BORDER, width: float = 0.7) -> None:
    if color is None:
        shape.line.fill.background()
    else:
        shape.line.color.rgb = rgb(color)
        shape.line.width = Pt(width)


def add_rect(
    slide,
    left: float,
    top: float,
    width: float,
    height: float,
    fill: str = WHITE,
    line: Optional[str] = BORDER,
    line_width: float = 0.7,
    rounded: bool = False,
):
    shape_type = MSO_SHAPE.ROUNDED_RECTANGLE if rounded else MSO_SHAPE.RECTANGLE
    shape = slide.shapes.add_shape(
        shape_type, Inches(left), Inches(top), Inches(width), Inches(height)
    )
    set_fill(shape, fill)
    set_line(shape, line, line_width)
    if rounded:
        # Keep rounded corners subtle; this is a visual restraint, not decoration.
        try:
            shape.adjustments[0] = 0.08
        except Exception:
            pass
    return shape


def add_text(
    slide,
    text: str,
    left: float,
    top: float,
    width: float,
    height: float,
    *,
    size: float = 11.0,
    color: str = TEXT,
    bold: bool = False,
    align=PP_ALIGN.LEFT,
    valign=MSO_ANCHOR.MIDDLE,
    margin: float = 0.03,
    font_name: str = FONT_CN,
    italic: bool = False,
):
    """Add a predictable text box with explicit margins and font settings."""
    box = slide.shapes.add_textbox(
        Inches(left), Inches(top), Inches(width), Inches(height)
    )
    tf = box.text_frame
    tf.clear()
    tf.word_wrap = True
    tf.vertical_anchor = valign
    tf.margin_left = Inches(margin)
    tf.margin_right = Inches(margin)
    tf.margin_top = Inches(margin)
    tf.margin_bottom = Inches(margin)

    lines = str(text).split("\n")
    for idx, line in enumerate(lines):
        paragraph = tf.paragraphs[0] if idx == 0 else tf.add_paragraph()
        paragraph.alignment = align
        paragraph.space_before = Pt(0)
        paragraph.space_after = Pt(0)
        paragraph.line_spacing = 1.0
        run = paragraph.add_run()
        run.text = line
        run.font.name = font_name
        run.font.size = Pt(size)
        run.font.bold = bold
        run.font.italic = italic
        run.font.color.rgb = rgb(color)
        # Explicitly set both Latin and East Asian typefaces for PowerPoint.
        try:
            rpr = run._r.get_or_add_rPr()
            rpr.set("{http://schemas.openxmlformats.org/drawingml/2006/main}latin", font_name)
            rpr.set("{http://schemas.openxmlformats.org/drawingml/2006/main}ea", FONT_CN)
        except Exception:
            pass
    return box


def add_rule(slide, x1: float, y1: float, x2: float, y2: float, color: str = BORDER, width: float = 0.8):
    line = slide.shapes.add_connector(
        MSO_CONNECTOR.STRAIGHT,
        Inches(x1), Inches(y1), Inches(x2), Inches(y2)
    )
    line.line.color.rgb = rgb(color)
    line.line.width = Pt(width)
    return line


def resolve_image_path(img_path: str | Path, asset_dir: Path) -> Path:
    path = Path(img_path)
    return path if path.is_absolute() else (asset_dir / path)


def add_picture_fit(
    slide,
    img_path,
    left,
    top,
    max_w,
    max_h,
):
    """Insert an image proportionally, centered inside a bounding rectangle.

    The image's native width/height ratio is always preserved. The function
    returns the inserted picture shape, or None if the image is missing/invalid.
    Relative paths are resolved against the script's asset directory.
    """
    path = Path(img_path)
    if not path.is_absolute():
        path = ASSET_DIR / path

    if not path.exists() or not path.is_file():
        logging.warning("Image not found; placeholder will be used: %s", path)
        return None

    try:
        with Image.open(path) as im:
            img_w, img_h = im.size
            if img_w <= 0 or img_h <= 0:
                raise ValueError("Image has zero width or height")
    except Exception as exc:
        logging.warning("Cannot read image %s (%s); placeholder will be used", path, exc)
        return None

    scale = min(max_w / float(img_w), max_h / float(img_h))
    draw_w = img_w * scale
    draw_h = img_h * scale
    draw_left = left + (max_w - draw_w) / 2.0
    draw_top = top + (max_h - draw_h) / 2.0

    try:
        return slide.shapes.add_picture(
            str(path),
            Inches(draw_left),
            Inches(draw_top),
            width=Inches(draw_w),
            height=Inches(draw_h),
        )
    except Exception as exc:
        logging.warning("PowerPoint could not insert %s (%s)", path, exc)
        return None


def add_image_placeholder(slide, x, y, w, h, label: str, detail: str = "请检查图片路径"):
    add_rect(slide, x, y, w, h, fill=LIGHT, line=BORDER, line_width=0.8)
    add_text(
        slide, label, x + 0.12, y + h * 0.36, w - 0.24, 0.35,
        size=12, color=NAVY, bold=True, align=PP_ALIGN.CENTER,
    )
    add_text(
        slide, detail, x + 0.12, y + h * 0.36 + 0.38, w - 0.24, 0.28,
        size=9.5, color=MUTED, align=PP_ALIGN.CENTER,
    )


def add_image_panel(slide, rel_path: str, x, y, w, h, label: str, *, inner_pad: float = 0.10):
    """Card frame + title + aspect-preserved image or placeholder."""
    add_rect(slide, x, y, w, h, fill=WHITE, line=BORDER, line_width=0.8)
    add_text(slide, label, x + 0.12, y + 0.05, w - 0.24, 0.28,
             size=10.3, color=NAVY, bold=True)
    img_x = x + inner_pad
    img_y = y + 0.38
    img_w = w - 2 * inner_pad
    img_h = h - 0.48
    result = add_picture_fit(slide, ASSET_DIR / rel_path, img_x, img_y, img_w, img_h)
    if result is None:
        add_image_placeholder(slide, img_x, img_y, img_w, img_h,
                              "科研图片待插入", rel_path)
    return result


def add_metric_card(slide, x, y, w, h, value, label, *, accent=NAVY, fill=LIGHT, note=None):
    add_rect(slide, x, y, w, h, fill=fill, line=BORDER, line_width=0.7)
    add_rect(slide, x, y, 0.055, h, fill=accent, line=None)
    add_text(slide, value, x + 0.15, y + 0.20, w - 0.28, 0.48,
             size=22, color=accent, bold=True)
    add_text(slide, label, x + 0.15, y + 0.74, w - 0.28, 0.40,
             size=10.7, color=TEXT, bold=True)
    if note:
        add_text(slide, note, x + 0.15, y + h - 0.45, w - 0.28, 0.28,
                 size=9.0, color=MUTED)


def add_info_card(slide, x, y, w, h, title, body, *, accent=BLUE, fill=LIGHT,
                  title_size=11.2, body_size=10.0):
    add_rect(slide, x, y, w, h, fill=fill, line=BORDER, line_width=0.7)
    add_rect(slide, x, y, 0.055, h, fill=accent, line=None)
    add_text(slide, title, x + 0.16, y + 0.10, w - 0.28, 0.34,
             size=title_size, color=NAVY, bold=True)
    add_text(slide, body, x + 0.16, y + 0.49, w - 0.28, h - 0.58,
             size=body_size, color=TEXT, valign=MSO_ANCHOR.TOP)


def add_panel_title(slide, x, y, w, title):
    add_text(slide, title, x + 0.12, y + 0.05, w - 0.24, 0.27,
             size=10.3, color=NAVY, bold=True)


def add_slide_header(slide, title: str, part_label: str, takehome: str):
    # Minimal top strip.
    add_rect(slide, 0, 0, SLIDE_W, 0.075, fill=NAVY, line=None)
    add_text(slide, title, 0.55, 0.18, 10.65, 0.49,
             size=20, color=NAVY, bold=True)
    add_rect(slide, 11.40, 0.24, 1.38, 0.34, fill=LIGHT, line=BORDER, line_width=0.7)
    add_text(slide, part_label, 11.44, 0.245, 1.30, 0.32,
             size=9.2, color=NAVY, bold=True, align=PP_ALIGN.CENTER, margin=0.01)
    # Take-home banner.
    add_rect(slide, 0.55, 0.82, 12.23, 0.66, fill=NAVY, line=None)
    add_text(slide, takehome, 0.76, 0.86, 11.80, 0.57,
             size=12.2, color=WHITE, bold=True, valign=MSO_ANCHOR.MIDDLE, margin=0.02)


def add_slide_bg(slide, color: str = WHITE):
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = rgb(color)


def add_cover_badge(slide, x, y, w, value, label, accent=NAVY):
    add_rect(slide, x, y, w, 1.24, fill=LIGHT, line=BORDER, line_width=0.8)
    add_text(slide, value, x + 0.12, y + 0.16, w - 0.24, 0.53,
             size=23, color=accent, bold=True, align=PP_ALIGN.CENTER)
    add_text(slide, label, x + 0.12, y + 0.72, w - 0.24, 0.34,
             size=10.2, color=TEXT, bold=True, align=PP_ALIGN.CENTER)


# ASSET_DIR is assigned in main() and defaults to the script directory.
ASSET_DIR = Path(__file__).resolve().parent


# -----------------------------------------------------------------------------
# Slide builders
# -----------------------------------------------------------------------------
def build_slide_1(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_slide_bg(slide)

    # Deep-blue vertical accent bar.
    add_rect(slide, 0, 0, 0.18, SLIDE_H, fill=NAVY, line=None)
    add_rect(slide, 0.18, 0, 0.035, SLIDE_H, fill=BLUE, line=None)

    add_text(slide, "BIOINFORMATICS PORTFOLIO  /  BRCA", 0.82, 0.72, 5.5, 0.30,
             size=10.5, color=TEAL, bold=True)
    add_text(slide, "端到端单细胞与空间转录组\n多组学自动化交付管线",
             0.82, 1.35, 11.75, 1.45, size=29, color=NAVY, bold=True,
             valign=MSO_ANCHOR.MIDDLE)
    add_text(
        slide,
        "从 10x 上游原始测序定量，到 10 万级肿瘤微环境解析、\n临床验证与 Snakemake 工程化封装",
        0.86, 3.02, 11.25, 0.92, size=15, color=TEXT,
        valign=MSO_ANCHOR.TOP,
    )
    add_rule(slide, 0.84, 4.20, 12.55, 4.20, BORDER, 1.0)

    badge_y = 4.62
    left = 0.82
    gap = 0.18
    width = (11.72 - 3 * gap) / 4
    badges = [
        ("100,051", "高质量肿瘤单细胞", NAVY),
        ("16", "精细细胞亚群", TEAL),
        ("1,069", "TCGA 临床队列验证", BLUE),
        ("4", "独立环境自动化调度", RED),
    ]
    for idx, (value, label, color) in enumerate(badges):
        add_cover_badge(slide, left + idx * (width + gap), badge_y, width, value, label, color)

    add_text(slide, "汇报人：211 高校基因组学与生物信息学硕士",
             0.84, 6.35, 7.6, 0.34, size=11.5, color=NAVY, bold=True)
    add_text(slide, "线上面试汇报｜建议时长 6–8 分钟",
             0.84, 6.76, 7.6, 0.28, size=10.2, color=MUTED)
    add_text(slide, "BRCA scRNA-seq  ×  Spatial Transcriptomics",
             8.0, 6.68, 4.55, 0.30, size=10.5, color=BLUE,
             align=PP_ALIGN.RIGHT, bold=True, font_name=FONT_LATIN)
    return slide


def build_slide_2(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_slide_bg(slide)
    add_slide_header(
        slide,
        "Part 1｜上游原始测序定量与质控排雷",
        "Part 1 / 02",
        "基于 Cell Ranger 11.0.0 完成上游定量与指标判读，并结合质控信号定位低活性和环境 RNA 风险。",
    )

    left_x, left_w = 0.55, 8.12
    right_x, right_w = 8.88, 3.90
    image = add_picture_fit(slide, ASSET_DIR / IMAGE_FILES["cellranger_qc"],
                            left_x, BODY_TOP, left_w, BODY_H)
    if image is None:
        # Graceful fallback: six core Cell Ranger QC metrics.
        metrics = [
            ("1,221", "Cells", NAVY),
            ("54,547", "Mean Reads / Cell", BLUE),
            ("95.6%", "Reads in Cells", TEAL),
            ("70.8%", "Sequencing Saturation", BLUE),
            ("3,290", "Median Genes / Cell", NAVY),
            ("94.1%", "Q30 Barcodes", TEAL),
        ]
        gap_x, gap_y = 0.18, 0.20
        card_w = (left_w - 2 * gap_x) / 3
        card_h = (BODY_H - gap_y) / 2
        for i, (value, label, color) in enumerate(metrics):
            row, col = divmod(i, 3)
            add_metric_card(slide,
                            left_x + col * (card_w + gap_x),
                            BODY_TOP + row * (card_h + gap_y),
                            card_w, card_h, value, label, accent=color)

    gap = 0.16
    card_h = (BODY_H - 2 * gap) / 3
    cards = [
        ("Reads in Cells < 70%", "优先排查游离 RNA、\n细胞破裂与环境 RNA 污染。", RED),
        ("测序饱和度偏低", "结合文库复杂度评估，\n必要时考虑增加测序深度。", BLUE),
        ("低基因数 + 高线粒体比例", "警惕低活性或死细胞比例升高，\n结合样本活性与建库情况判断。", TEAL),
    ]
    for i, (title, body, color) in enumerate(cards):
        add_info_card(slide, right_x, BODY_TOP + i * (card_h + gap), right_w, card_h,
                      title, body, accent=color, title_size=11.0, body_size=10.0)
    return slide


def build_slide_3(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_slide_bg(slide)
    add_slide_header(
        slide,
        "Part 2A｜乳腺癌队列质控与 Harmony 去批次",
        "Part 2A / 05",
        "按 26 例患者开展质控并识别低活性样本；Harmony 降低技术批次影响，同时保留 ER+ 与 TNBC 的肿瘤异质性。",
    )

    gap = 0.22
    x1, w = 0.55, 6.00
    x2 = x1 + w + gap
    panel_y, panel_h = BODY_TOP, 4.63
    add_image_panel(slide, IMAGE_FILES["qc_violin"], x1, panel_y, w, panel_h,
                    "患者分层质控：识别低活性样本（如 CID4290A）")
    add_image_panel(slide, IMAGE_FILES["harmony_compare"], x2, panel_y, w, panel_h,
                    "Harmony 前后：批次混合与亚型结构保留")

    add_rect(slide, 0.55, 6.50, 12.23, 0.59, fill=PALE_BLUE, line=BORDER, line_width=0.7)
    add_text(slide,
             "判断依据：正常免疫群跨亚型融合；癌上皮群仍保留 ER+ / TNBC 分层，提示去批次力度较为适当。",
             0.77, 6.55, 11.80, 0.47, size=11.0, color=NAVY, bold=True)
    return slide


def build_slide_4(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_slide_bg(slide)
    add_slide_header(
        slide,
        "Part 2B｜肿瘤微环境精细注释与亚型差异",
        "Part 2B / 05",
        "结合 Wilcoxon 差异检验与经典 Marker 气泡图，注释 16 个微环境亚群，并观察到 TNBC 增殖癌细胞比例升高。",
    )

    left_x, left_w = 0.55, 7.62
    right_x, right_w = 8.38, 4.40
    add_image_panel(slide, IMAGE_FILES["marker_dotplot"], left_x, BODY_TOP, left_w, BODY_H,
                    "经典 Marker 表达：细胞亚群精细注释")

    top_h = 2.48
    add_image_panel(slide, IMAGE_FILES["subtype_proportion"], right_x, BODY_TOP,
                    right_w, top_h, "不同分子亚型的细胞组成比例")
    gap = 0.16
    remaining_y = BODY_TOP + top_h + gap
    card_h = (BODY_H - top_h - 2 * gap) / 2
    add_info_card(slide, right_x, remaining_y, right_w, card_h,
                  "亚型差异", "TNBC 增殖癌细胞占比约为 ER+ 型的 7 倍。",
                  accent=RED, title_size=11.2, body_size=10.2)
    add_info_card(slide, right_x, remaining_y + card_h + gap, right_w, card_h,
                  "注释策略", "人工 Marker 交叉验证；将 NK 细胞与 pDC 从原有大类中独立拆分。",
                  accent=TEAL, title_size=11.2, body_size=10.0)
    return slide


def build_slide_5(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_slide_bg(slide)
    add_slide_header(
        slide,
        "Part 2C｜inferCNVpy 恶性上皮推断与假阳性排查",
        "Part 2C / 05",
        "匹配 GRCh38 基因坐标推断大尺度拷贝数偏移，辅助区分癌与正常上皮，并排查浆母细胞免疫球蛋白表达造成的假阳性。",
    )

    left_x, left_w = 0.55, 7.85
    gap_y = 0.16
    panel_h = (BODY_H - gap_y) / 2
    add_image_panel(slide, IMAGE_FILES["cnv_heatmap"], left_x, BODY_TOP,
                    left_w, panel_h, "染色体尺度 CNV 模式")
    add_image_panel(slide, IMAGE_FILES["cnv_umap"], left_x, BODY_TOP + panel_h + gap_y,
                    left_w, panel_h, "CNV score 与上皮细胞状态验证")

    right_x, right_w = 8.62, 4.16
    metric_gap = 0.14
    metric_w = (right_w - metric_gap) / 2
    add_metric_card(slide, right_x, BODY_TOP, metric_w, 1.48,
                    "0.0120", "恶性上皮均值", accent=RED, note="CNV score")
    add_metric_card(slide, right_x + metric_w + metric_gap, BODY_TOP, metric_w, 1.48,
                    "0.0053", "正常上皮均值", accent=TEAL, note="CNV score")
    add_info_card(slide, right_x, BODY_TOP + 1.64, right_w, 1.47,
                  "染色体偏移趋势", "chr1q 扩增\nchr6 缺失趋势", accent=BLUE)
    add_info_card(slide, right_x, BODY_TOP + 3.27, right_w, 1.98,
                  "假阳性排查", "浆母细胞 chr2 免疫球蛋白高表达可能造成异常 CNV 信号；结合细胞类型与表达特征进行排查。",
                  accent=RED, body_size=9.8)
    return slide


def build_slide_6(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_slide_bg(slide)
    add_slide_header(
        slide,
        "Part 2D｜细胞通讯共识预测与 Treg 状态轨迹",
        "Part 2D / 05",
        "LIANA 多算法共识提示潜在免疫调控信号；CD4+ T 至 Treg 扩散拟时序刻画连续转录状态变化。",
    )

    left_x, left_w = 0.55, 8.10
    gap = 0.18
    panel_w = (left_w - gap) / 2
    add_image_panel(slide, IMAGE_FILES["liana_dotplot"], left_x, BODY_TOP,
                    panel_w, BODY_H, "LIANA 配体–受体共识结果")
    add_image_panel(slide, IMAGE_FILES["tcell_pseudotime"], left_x + panel_w + gap,
                    BODY_TOP, panel_w, BODY_H, "CD4+ T → Treg 扩散拟时序")

    right_x, right_w = 8.85, 3.93
    add_info_card(slide, right_x, BODY_TOP, right_w, 2.38,
                  "候选免疫调控信号", "LGALS1–CD69 / PTPRC\nB2M / HLA-B–KLRC1\n\n提示 CAFs / Myeloid 与 T / NK 间存在潜在信号联系。",
                  accent=BLUE, body_size=9.8)
    add_info_card(slide, right_x, BODY_TOP + 2.58, right_w, 2.67,
                  "解释边界与验证", "FOXP3 沿伪时间梯度呈上升趋势。\n\n拟时序反映转录状态连续性，不等同于体内谱系关系已获实验确认。",
                  accent=TEAL, body_size=10.0)
    return slide


def build_slide_7(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_slide_bg(slide)
    add_slide_header(
        slide,
        "Part 2E｜Visium 空间反卷积与 TCGA 临床验证",
        "Part 2E / 05",
        "RCTD 估算恶性上皮转录特征平均权重约 66.3%；在 1,069 例 TCGA-BRCA 队列中观察到 CD8A 与较好总生存期相关。",
    )

    gallery_x, gallery_w = 0.55, 8.38
    gap = 0.16
    top_h = 2.48
    small_w = (gallery_w - gap) / 2
    add_image_panel(slide, IMAGE_FILES["visium_map"], gallery_x, BODY_TOP,
                    small_w, top_h, "Visium 细胞类型空间分布")
    add_image_panel(slide, IMAGE_FILES["visium_corr"], gallery_x + small_w + gap,
                    BODY_TOP, small_w, top_h, "空间细胞类型相关性")
    add_image_panel(slide, IMAGE_FILES["tcga_survival"], gallery_x,
                    BODY_TOP + top_h + gap, gallery_w, BODY_H - top_h - gap,
                    "TCGA-BRCA：生存与分子亚型验证")

    right_x, right_w = 9.12, 3.66
    gap_y = 0.16
    card_h = (BODY_H - 2 * gap_y) / 3
    add_info_card(slide, right_x, BODY_TOP, right_w, card_h,
                  "空间反卷积", "恶性上皮特征权重：66.3%\nT_CD8：0.61%\n\n提示恶性区与基质免疫区空间分布互斥。",
                  accent=BLUE, body_size=9.5)
    add_info_card(slide, right_x, BODY_TOP + card_h + gap_y, right_w, card_h,
                  "临床生存验证", "TCGA-BRCA：1,069 例\nCD8A 与较好 OS 相关\np = 0.0103",
                  accent=TEAL, body_size=10.0)
    add_info_card(slide, right_x, BODY_TOP + 2 * (card_h + gap_y), right_w, card_h,
                  "跨队列复现", "TNBC 中 MKI67 高表达\np = 2.42e-90\n\nSeurat v5 + RCTD 跨语言分析。",
                  accent=RED, body_size=9.6)
    return slide


def add_workflow_node(slide, x, y, w, h, title, subtitle):
    add_rect(slide, x, y, w, h, fill=LIGHT, line=BORDER, line_width=0.8)
    add_text(slide, title, x + 0.08, y + 0.12, w - 0.16, 0.34,
             size=10.8, color=NAVY, bold=True, align=PP_ALIGN.CENTER)
    add_text(slide, subtitle, x + 0.08, y + 0.52, w - 0.16, h - 0.60,
             size=9.2, color=MUTED, align=PP_ALIGN.CENTER)


def build_slide_8(prs):
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    add_slide_bg(slide)
    add_slide_header(
        slide,
        "工程化闭环交付架构与总结",
        "DELIVERY / 01",
        "以模块化脚本、隔离环境和自动化测试串联分析任务，形成可追踪、可复现的多组学交付流程。",
    )

    left_x, left_w = 0.55, 8.02
    add_rect(slide, left_x, BODY_TOP, left_w, BODY_H, fill=WHITE, line=BORDER, line_width=0.8)
    add_panel_title(slide, left_x, BODY_TOP, left_w, "端到端分析与交付流程")
    image_path = ASSET_DIR / IMAGE_FILES["seurat_umap"]
    pic = add_picture_fit(slide, image_path,
                          left_x + 0.12, BODY_TOP + 0.42,
                          left_w - 0.24, BODY_H - 0.54)
    if pic is None:
        # Elegant process-diagram fallback when the optional UMAP image is absent.
        node_x = [0.82, 2.78, 4.74, 6.70]
        node_w, node_h = 1.58, 1.20
        y_top = BODY_TOP + 1.12
        nodes = [
            ("FASTQ / Cell Ranger", "上游定量\n基础质控"),
            ("Scanpy / Harmony", "整合分析\n细胞注释"),
            ("inferCNVpy / LIANA", "恶性推断\n通讯预测"),
            ("RCTD / TCGA", "空间映射\n临床验证"),
        ]
        for i, (title, subtitle) in enumerate(nodes):
            add_workflow_node(slide, node_x[i], y_top, node_w, node_h, title, subtitle)
            if i < len(nodes) - 1:
                add_text(slide, "→", node_x[i] + node_w + 0.04, y_top + 0.40,
                         0.28, 0.34, size=16, color=BLUE, bold=True,
                         align=PP_ALIGN.CENTER)
        add_rect(slide, 1.45, BODY_TOP + 3.20, 6.15, 1.25,
                 fill=PALE_BLUE, line=BORDER, line_width=0.8)
        add_text(slide, "Snakemake 统一调度  ·  Mamba 环境隔离  ·  pytest 自动校验",
                 1.72, BODY_TOP + 3.40, 5.62, 0.34,
                 size=12, color=NAVY, bold=True, align=PP_ALIGN.CENTER)
        add_text(slide, "配置、日志、结果文件与代码版本共同支撑可复现交付",
                 1.72, BODY_TOP + 3.82, 5.62, 0.30,
                 size=10.2, color=TEXT, align=PP_ALIGN.CENTER)

    right_x, right_w = 8.82, 3.96
    gap_y = 0.14
    card_h = 1.42
    add_info_card(slide, right_x, BODY_TOP, right_w, card_h,
                  "多语言多环境自动化", "Snakemake 调度 4 套独立 Mamba 环境；\nYAML 固化依赖与参数。",
                  accent=BLUE, body_size=9.7)
    add_info_card(slide, right_x, BODY_TOP + card_h + gap_y, right_w, card_h,
                  "自动化质量保证", "pytest 校验交付产物；\n检查配体–受体结果与 RCTD 权重归一化。",
                  accent=TEAL, body_size=9.6)
    add_info_card(slide, right_x, BODY_TOP + 2 * (card_h + gap_y), right_w, card_h,
                  "在线开源作品集", "代码、文档、配置与复现记录持续沉淀；\n包含环境兼容问题排查记录。",
                  accent=RED, body_size=9.6)
    add_text(slide, "感谢聆听  ·  期待交流",
             right_x, BODY_TOP + 4.78, right_w, 0.40,
             size=13, color=NAVY, bold=True, align=PP_ALIGN.CENTER)
    add_text(slide, "Gitee / GitHub 项目仓库可按面试版本更新",
             right_x, BODY_TOP + 5.10, right_w, 0.18,
             size=8.5, color=MUTED, align=PP_ALIGN.CENTER)
    return slide


# -----------------------------------------------------------------------------
# Build / validation
# -----------------------------------------------------------------------------
def build_presentation(output_path: Path, asset_dir: Path) -> Path:
    global ASSET_DIR
    ASSET_DIR = asset_dir.resolve()

    prs = Presentation()
    prs.slide_width = Inches(SLIDE_W)
    prs.slide_height = Inches(SLIDE_H)

    # A clean blank layout keeps all coordinates explicit and predictable.
    build_slide_1(prs)
    build_slide_2(prs)
    build_slide_3(prs)
    build_slide_4(prs)
    build_slide_5(prs)
    build_slide_6(prs)
    build_slide_7(prs)
    build_slide_8(prs)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    prs.save(output_path)
    logging.info("Created: %s", output_path)
    logging.info("Slides: %d | Canvas: %.3f x %.2f inches (16:9)",
                 len(prs.slides), SLIDE_W, SLIDE_H)
    return output_path


def main():
    parser = argparse.ArgumentParser(
        description="Generate the BRCA bioinformatics interview PowerPoint."
    )
    parser.add_argument(
        "--asset-dir", type=Path, default=Path(__file__).resolve().parent,
        help="Directory containing image folders (default: script directory)."
    )
    parser.add_argument(
        "--output", type=Path,
        default=Path(__file__).resolve().parent / "Bioinfo_Portfolio_BRCA_Report.pptx",
        help="Output PPTX path."
    )
    args = parser.parse_args()

    build_presentation(args.output, args.asset_dir)


if __name__ == "__main__":
    main()
