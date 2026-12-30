"""Build the LTL331 slides from individually rendered plots, one PowerPoint picture per plot.

The manuscript figure and the slides are two outputs, not one. `31_ltl331_figure_v3.py --what assets`
calls each plotting function again at the size that plot will occupy on its slide and writes it to its own
file; this script inserts each of those files as its own picture, and adds the panel letters as native
PowerPoint text boxes. Nothing is cropped from the page, and no composite slide image is made, so every
plot on a slide can be selected, moved, resized or replaced on its own.

  slide 1  design, joint UMAP, the eight collections          the global landscape
  slide 2  the fourteen gate UMAPs, the alluvial              ConfidenceOT's results
  slide 3  state rejection, state mass, transport matrices    state-specific correspondence
  slide 4  the focal population, its two gates, its transport, its markers
  slide 5  volcano, hallmark GSEA, programme violins          molecular characterisation

Usage: python 32_ltl331_slides_v3.py --version X3 --base <deck.pptx> --out <deck.pptx>
"""
from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path

from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RES = ROOT / "results" / "app_full_20261220"

LOGO = (0.10, 0.10, 3.29, 0.57)        # the deck's own geometry, measured from its existing slides
TITLES = {1: "LTL331 PDX: the global cellular landscape",
          2: "ConfidenceOT: retained and rejected cells, and the transported mass",
          3: "State-specific correspondence across the seven adjacent pairs",
          4: "The global molecular landscape and GSEA across every comparison",
          5: "The 12-week AR-low PRAD population: two gates, and where its mass goes",
          6: "Rejection and marker expression on the same cells (exploratory)"}
INK = RGBColor(0x33, 0x33, 0x33)


def chrome(src, slide, number: int, logo_png: Path, title: str) -> None:
    """The deck's own logo, footer bar and number, plus a native title text box."""
    slide.shapes.add_picture(str(logo_png), Inches(LOGO[0]), Inches(LOGO[1]),
                             Inches(LOGO[2]), Inches(LOGO[3]))
    for sh in [s for s in src.shapes if s.shape_type == 1]:
        slide.shapes._spTree.append(copy.deepcopy(sh._element))
    [s for s in slide.shapes if s.shape_type == 1][-1].text_frame.paragraphs[0].runs[0].text = str(number)
    tb = slide.shapes.add_textbox(Inches(3.60), Inches(0.14), Inches(9.50), Inches(0.46))
    r = tb.text_frame.paragraphs[0].add_run(); r.text = title
    r.font.size = Pt(18); r.font.bold = False; r.font.color.rgb = INK


def letter(slide, x: float, y: float, text: str) -> None:
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(0.34), Inches(0.30))
    tf = tb.text_frame; tf.margin_left = tf.margin_top = 0
    r = tf.paragraphs[0].add_run(); r.text = text
    r.font.size = Pt(16); r.font.bold = True; r.font.color.rgb = INK


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="X3")
    ap.add_argument("--base", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    adir = RES / "figures" / "ltl331" / a.version / "assets"
    man = json.loads((adir / "manifest.json").read_text())
    missing = [m["name"] for m in man["assets"] if not (adir / m["png"]).exists()]
    assert not missing, f"run 31_ --what assets first; missing {missing}"

    prs = Presentation(a.base)
    src = prs.slides[-1]
    logo = [sh for sh in src.shapes if sh.shape_type == 13][0]
    logo_png = adir / "_logo.png"
    logo_png.write_bytes(logo.image.blob)

    blank = next(l for l in prs.slide_layouts if l.name == "Blank")
    n0 = len(prs.slides)
    slides = {}
    for n in sorted({m["slide"] for m in man["assets"]}):
        s = prs.slides.add_slide(blank)
        chrome(src, s, n0 + n, logo_png, TITLES[n])
        slides[n] = s

    for m in man["assets"]:
        s = slides[m["slide"]]
        s.shapes.add_picture(str(adir / m["png"]), Inches(m["left"]), Inches(m["top"]),
                             Inches(m["width"]), Inches(m["height"]))
        if m["letter"]:
            letter(s, m["left"] - 0.30, m["top"] - 0.10, m["letter"])
        print(f"  slide {n0 + m['slide']}: {m['name']} at ({m['left']}, {m['top']})")
    logo_png.unlink()
    prs.save(a.out)

    # verification: every plot must be its own picture shape, selectable on its own
    chk = Presentation(a.out)
    for n in sorted(slides):
        sl = chk.slides[n0 + n - 1]
        pics = [sh for sh in sl.shapes if sh.shape_type == 13]
        txt = [sh for sh in sl.shapes if sh.has_text_frame and sh.text_frame.text.strip()]
        want = sum(1 for m in man["assets"] if m["slide"] == n)
        assert len(pics) == want + 1, f"slide {n}: {len(pics) - 1} plots, expected {want}"
        print(f"  slide {n0 + n}: {len(pics) - 1} separately inserted plots, {len(txt)} text boxes")
    print("wrote", a.out, f"({len(chk.slides)} slides)")


if __name__ == "__main__":
    main()
