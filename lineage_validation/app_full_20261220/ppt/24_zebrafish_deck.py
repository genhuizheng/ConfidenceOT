"""Figures-only zebrafish deck on the user's Oden template (user 2026-12-29): no text, only figures; one slide per
Figure 3 panel (cropped from the 400-dpi composite of 23_zebrafish_fig3_complete.py), then the full figure, then one
slide per supplementary page. No PDX. The template (D:/Xia_lab/ConfidenceOT_report_20260916.pptx) is read, never
written: its slides are dropped from the copy and its chrome is redrawn on every slide (Oden logo top left,
burnt-orange bottom bar, slide-number block). Usage: python 24_zebrafish_deck.py"""
import io
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[3]
TEMPLATE = ROOT.parent / "ConfidenceOT_report_20260916.pptx"
FIN = ROOT / "results" / "app_full_20261220" / "figures" / "zebrafish_complete" / "final"
PAN = FIN / "ppt_panels"
OUT = FIN / "Zebrafish_Figure3_Oden.pptx"

FIGS = [PAN / f"Fig3_{k}.png" for k in ("a", "b", "c", "d", "ef", "g", "h", "i", "j", "k", "l")]
FIGS += [FIN / "Figure3_zebrafish.png"]
FIGS += [FIN / f"{s}.png" for s in (
    "FigS_zebrafish_all_types_rejection", "FigS_zebrafish_correspondence_32x32_raw",
    "FigS_zebrafish_correspondence_32x32_row", "FigS_zebrafish_all_types_alluvial",
    "FigS_zebrafish_heart_library_robustness", "FigS_zebrafish_types_x_hearts", "FigS_zebrafish_deg_counts",
    "FigS_zebrafish_gsea_all", "FigS_zebrafish_myelin", "FigS_zebrafish_technical")]

prs = Presentation(str(TEMPLATE))
logo = None
for sh in prs.slides[1].shapes:                       # the Oden logo of a content slide
    if sh.shape_type == 13:
        logo = sh.image.blob; break
assert logo is not None
# drop the template's own slides from this copy
sldIdLst = prs.slides._sldIdLst
for sldId in list(sldIdLst):
    prs.part.drop_rel(sldId.rId); sldIdLst.remove(sldId)
BLANK = [l for l in prs.slide_layouts if l.name == "Blank"][0]
SW, SH = prs.slide_width / 914400, prs.slide_height / 914400


def rect(s, x, y, w, h, rgb):
    r = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    r.fill.solid(); r.fill.fore_color.rgb = RGBColor.from_string(rgb); r.line.fill.background(); r.shadow.inherit = False
    return r


for n, img in enumerate(FIGS, 1):
    s = prs.slides.add_slide(BLANK)
    for ph in list(s.placeholders):
        ph._element.getparent().remove(ph._element)
    s.shapes.add_picture(io.BytesIO(logo), Inches(0.1), Inches(0.1), Inches(3.29), Inches(0.57))
    rect(s, 0.0, 7.16, 11.94, 0.34, "BF5700")
    box = rect(s, 11.94, 7.16, 1.39, 0.34, "EB8F2F")
    tf = box.text_frame; tf.margin_top = tf.margin_bottom = 0; tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]; p.alignment = PP_ALIGN.CENTER
    r = p.add_run(); r.text = str(n); r.font.size = Pt(12); r.font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
    # figure area: below the logo, above the bar
    x0, y0, bw, bh = 0.35, 0.80, SW - 0.70, 7.16 - 0.80 - 0.12
    w, h = Image.open(img).size
    sc = min(bw / w, bh / h)
    pw, ph_ = w * sc, h * sc
    s.shapes.add_picture(str(img), Inches(x0 + (bw - pw) / 2), Inches(y0 + (bh - ph_) / 2), Inches(pw), Inches(ph_))
prs.save(OUT)
print("wrote", OUT, len(prs.slides), "slides")
