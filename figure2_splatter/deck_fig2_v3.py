"""Figure 2 v3 review deck: one slide per panel (figures only, short titles, no conclusions).

    D:/miniconda/python.exe figure2_splatter/deck_fig2_v3.py [--fig DIR] [--out FILE]

Reads the PNGs written by fig2_v3.py (Figure2_v3.png and Figure2_v3_panel_<x>.png). Slide a uses the top band of the
full figure (design + method key), since the panel-a crop leaves the method key out.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.util import Inches, Pt

HERE = Path(__file__).resolve().parent
ap = argparse.ArgumentParser()
ap.add_argument("--fig", default=str(HERE / "out_v3_preview_20261217/Figure2_v3"))
ap.add_argument("--out", default=str(HERE / "out_v3_preview_20261217/Figure2_v3_review.pptx"))
ap.add_argument("--note", default="Draft for review, 2026-12-17. Panel f scatter pending (TACC job 1245737).")
args = ap.parse_args()
FIG = Path(args.fig)
W, H = 13.333, 7.5
INK = RGBColor(0x22, 0x22, 0x22)

prs = Presentation()
prs.slide_width, prs.slide_height = Inches(W), Inches(H)
blank = prs.slide_layouts[6]


def text(slide, s, x, y, w, h, size, bold=False):
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = tb.text_frame; tf.word_wrap = True
    for i, line in enumerate(s.split("\n")):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        r = p.add_run(); r.text = line; r.font.size = Pt(size); r.font.bold = bold; r.font.color.rgb = INK


def picture(slide, path, x, y, w, h):
    """Place an image inside the box (x, y, w, h), aspect kept, centred."""
    iw, ih = Image.open(path).size
    s = min(w / iw, h / ih)
    pw, ph = iw * s, ih * s
    slide.shapes.add_picture(str(path), Inches(x + (w - pw) / 2), Inches(y + (h - ph) / 2), Inches(pw), Inches(ph))


def slide(title, images, note=None):
    s = prs.slides.add_slide(blank)
    text(s, title, 0.4, 0.2, W - 0.8, 0.6, 24, bold=True)
    top, bottom = 0.95, H - (0.55 if note else 0.25)
    gap = 0.15
    hh = (bottom - top - gap * (len(images) - 1)) / len(images)
    for i, p in enumerate(images):
        picture(s, p, 0.35, top + i * (hh + gap), W - 0.7, hh)
    if note:
        text(s, note, 0.4, H - 0.5, W - 0.8, 0.4, 12)
    return s


# top band of the full figure = panel a + method key
full = FIG / "Figure2_v3.png"
im = Image.open(full)
dpi = im.size[0] / 7.2
band = FIG / "Figure2_v3_band_a_methods.png"
im.crop((0, 0, im.size[0], int(round((12.70 - 10.84) * dpi)))).save(band)

s = prs.slides.add_slide(blank)
text(s, "Figure 2 (v3 layout)\nSplatter benchmark, N = 5,000 cells per side, levels L0-L6", 0.6, 2.4, 8.0, 1.6, 30, bold=True)
text(s, args.note, 0.6, 4.3, 8.0, 0.6, 14)
picture(s, full, 9.0, 0.3, 4.0, 6.9)

P = lambda x: FIG / f"Figure2_v3_panel_{x}.png"  # noqa: E731
slide("a  Design and methods", [band])
slide("b, c  Case 1 all shared; Case 2 source population lost", [P("b"), P("c")])
slide("d, e  Case 2 target population emerged; Case 3 none shared", [P("d"), P("e")])
slide("f  Cell-level gate vs known truth (L5, simulation 1)", [P("f")],
      note="Scatter pending: UMAP coordinates from TACC job 1245737. Bars and counts are the stored S1 gates.")
slide("g  Case 2 Rejection F1, C1;  h  C1-C4 sensitivity (ConfidenceOT-UOT)", [P("g"), P("h")])

prs.save(args.out)
print("wrote", args.out, len(prs.slides), "slides")
