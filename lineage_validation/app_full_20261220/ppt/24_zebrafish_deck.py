"""Figures-only deck for the zebrafish application (user 2026-12-29): one slide per Figure 3 panel (cropped from the
400-dpi composite of 23_zebrafish_fig3_complete.py), then one slide per supplementary page. No PDX.
Captions go to the speaker notes. Usage: python 24_zebrafish_deck.py"""
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[3]
FIN = ROOT / "results" / "app_full_20261220" / "figures" / "zebrafish_complete" / "final"
PAN = FIN / "ppt_panels"
OUT = FIN / "Zebrafish_Figure3_panels.pptx"
INK = RGBColor(0x33, 0x33, 0x33)

MAIN = [
    ("a", "Figure 3a  Experimental design",
     "Adult zebrafish, ventricular cryoinjury, untreated arm (Hu et al., Nat. Genet. 2022). Hearts collected uninjured (Ctrl) "
     "and 3, 7, 30 days post injury, dissociated, single-cell RNA-seq. Cells and hearts per time point. Every author QC "
     "cell enters ConfidenceOT-UOT under the frozen configuration."),
    ("b", "Figure 3b  Joint UMAP and composition",
     "Joint UMAP of all 140,379 cells (CP10k, log1p, 2,000 HVGs, 50 PCs, 15 neighbours, min_dist 0.3, seed 0; display only, "
     "not used by OT). Ten author fibroblast subtypes shown one by one, perivascular cells apart, other families pooled. "
     "Bars: composition per time point."),
    ("c", "Figure 3c  ConfidenceOT calls per pair and side",
     "Retained (navy) and rejected (magenta) cells per pair (rows) and side (columns); grey, cells of other time points."),
    ("d", "Figure 3d  Fibroblast subtypes over time",
     "Per time point: its fibroblasts as target of the previous pair (left bar) and as source of the next (right bar). "
     "Segment: subtype share of the time point's fibroblasts, solid retained, hatched rejected; number: % of the bar "
     "rejected. Bands: retained-to-retained coupling mass between fibroblast subtypes; each end is that mass as a share "
     "of all retained-to-retained mass leaving / entering the subtype, times its retained share; unbanded retained part "
     "= mass exchanged with other cell types (g)."),
    ("ef", "Figure 3e, f  Rejection and mass accounting per fibroblast subtype",
     "e, rejected fraction per subtype, pair and side (hatched: fewer than 10 cells; N/A: no cells). f, each subtype's "
     "input mass (n / N, uniform marginals summing to 1) split into retained-to-retained to fibroblasts, to other types, "
     "mass that involves a rejected cell, and mass not transported by the UOT relaxation."),
    ("g", "Figure 3g  Retained-to-retained correspondence of fibroblast subtypes",
     "Share of each fibroblast subtype's retained-to-retained coupling mass by target group, including non-fibroblast "
     "targets (rows sum to 1). Correspondence is not lineage."),
    ("h", "Figure 3h  col12a1a fibroblasts at 7 dpi",
     "7 dpi col12a1a fibroblasts on the fixed UMAP as target of 3 to 7 dpi and as source of 7 to 30 dpi. The 236 rejected "
     "cells on the target side come mostly from one heart (Hr9: 125); the 1,092 rejected on the source side are spread "
     "over the hearts (77-89% in five of seven)."),
    ("i", "Figure 3i  Marker expression on the same zoom",
     "log1p CP10k, 0 to the 99th percentile in the zoom. Genes: exported markers with heart-level FDR < 0.05 in j, two "
     "per direction."),
    ("j", "Figure 3j  Rejected vs retained, heart-level DEG",
     "Pseudobulk DESeq2, rejected vs retained 7 dpi col12a1a fibroblasts as source of 7 to 30 dpi, paired by heart "
     "(5 hearts with at least 10 cells in both groups), BH FDR: 100 up, 214 down."),
    ("k", "Figure 3k  Hallmark GSEA, heart level",
     "gseapy prerank on the Wald statistic (ZFIN orthologs), the two 7 dpi col12a1a contrasts; the 15 sets at FDR < 0.05 "
     "in the 7 to 30 dpi contrast. Magenta: higher in rejected; open: FDR >= 0.05."),
    ("l", "Figure 3l  Program scores per heart",
     "scanpy score_genes averaged per heart, retained vs rejected, for the 5 hearts of j; n/5 = hearts with rejected > "
     "retained."),
]
SUPP = [
    ("FigS_zebrafish_all_types_rejection", "Supplementary  All 32 author cell types: composition and rejection"),
    ("FigS_zebrafish_correspondence_32x32_raw", "Supplementary  32 x 32 correspondence, share of the pair's mass"),
    ("FigS_zebrafish_correspondence_32x32_row", "Supplementary  32 x 32 correspondence, share of the source row"),
    ("FigS_zebrafish_all_types_alluvial", "Supplementary  All 32 cell types over time"),
    ("FigS_zebrafish_heart_library_robustness", "Supplementary  Heart- and library-level robustness"),
    ("FigS_zebrafish_types_x_hearts", "Supplementary  Rejection, 32 cell types x hearts"),
    ("FigS_zebrafish_deg_counts", "Supplementary  DEG counts, heart level and cell level"),
    ("FigS_zebrafish_gsea_all", "Supplementary  Hallmark GSEA, all fibroblast, perivascular and Myelin contrasts"),
    ("FigS_zebrafish_myelin", "Supplementary  Myelin cells (exploratory)"),
    ("FigS_zebrafish_technical", "Supplementary  Technical diagnostics per pair"),
]

prs = Presentation()
prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
BLANK = prs.slide_layouts[6]


def add(title, img, notes):
    s = prs.slides.add_slide(BLANK)
    tb = s.shapes.add_textbox(Inches(0.5), Inches(0.3), Inches(12.3), Inches(0.6))
    tf = tb.text_frame; tf.word_wrap = True
    r = tf.paragraphs[0].add_run(); r.text = title
    r.font.size = Pt(24); r.font.bold = True; r.font.name = "Arial"; r.font.color.rgb = INK
    w, h = Image.open(img).size
    bw, bh = 12.33, 6.2
    sc = min(bw / w, bh / h)
    pw, ph = w * sc, h * sc
    s.shapes.add_picture(str(img), Inches(0.5 + (bw - pw) / 2), Inches(1.05 + (bh - ph) / 2), Inches(pw), Inches(ph))
    s.notes_slide.notes_text_frame.text = notes


# title slide
s = prs.slides.add_slide(BLANK)
tb = s.shapes.add_textbox(Inches(0.8), Inches(2.6), Inches(11.7), Inches(2.2))
tf = tb.text_frame; tf.word_wrap = True
r = tf.paragraphs[0].add_run(); r.text = "ConfidenceOT on zebrafish heart regeneration"
r.font.size = Pt(40); r.font.bold = True; r.font.name = "Arial"; r.font.color.rgb = INK
p = tf.add_paragraph(); r = p.add_run()
r.text = "Untreated arm, Ctrl → 3 → 7 → 30 dpi; Figure 3 panels and supplementary figures"
r.font.size = Pt(20); r.font.name = "Arial"; r.font.color.rgb = INK
for key, title, cap in MAIN:
    add(title, PAN / f"Fig3_{key}.png", cap)
add("Figure 3  Full figure", FIN / "Figure3_zebrafish.png", "Figure 3 as composed, 183 x 246 mm.")
for stem, title in SUPP:
    add(title, FIN / f"{stem}.png", f"{stem}.pdf / .png in results/app_full_20261220/figures/zebrafish_complete/final/; "
        "captions in CELL_AUDIT_20261216.md section 8.9.")
prs.save(OUT)
print("wrote", OUT, len(prs.slides), "slides")
