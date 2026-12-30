"""Put the slide sheets into the progress report's deck, one sheet per slide.

Nothing is cropped. `31_ltl331_figure_v3.py --what slides` lays the same panel functions out a second time,
at slide proportions, on sheets that are exactly the deck's content box (12.14 x 6.24 in). So the type is
at its own size on the slide instead of being magnified with a picture of the printed page, and each slide
gets the space the page could not give it.

  slide1_abc   a, b and the eight collections     Level I   the global landscape
  slide2_de    d and e                            Level II  state-specific correspondence
  slide3_fg    f and g                            Level II
  slide4_hij   h, i and j                         Level III the focal population
  slide5_kl    k and l                            Level III its molecules

Usage: python 32_ltl331_slides_v3.py --version W9 --base <deck.pptx> --out <deck.pptx>
"""
from __future__ import annotations

import argparse
import copy
from pathlib import Path

from pptx import Presentation
from pptx.util import Inches

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RES = ROOT / "results" / "app_full_20261220"

SHEETS = ["slide1_abc", "slide2_de", "slide3_fg", "slide4_hij", "slide5_kl"]
LOGO = (0.10, 0.10, 3.29, 0.57)          # the deck's own geometry, measured from its existing slides
BODY = (0.60, 0.80, 12.14, 6.24)         # left, top, width, height: the box every slide's picture fills


def chrome(src, slide, number: int, logo_png: Path) -> None:
    """The deck's own logo, footer bar and number, copied from one of its existing slides."""
    slide.shapes.add_picture(str(logo_png), Inches(LOGO[0]), Inches(LOGO[1]),
                             Inches(LOGO[2]), Inches(LOGO[3]))
    for sh in [s for s in src.shapes if s.shape_type == 1]:
        slide.shapes._spTree.append(copy.deepcopy(sh._element))
    [s for s in slide.shapes if s.shape_type == 1][-1].text_frame.paragraphs[0].runs[0].text = str(number)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="W9")
    ap.add_argument("--base", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    sdir = RES / "figures" / "ltl331" / a.version / "slides"
    pngs = [sdir / f"{n}.png" for n in SHEETS]
    missing = [p for p in pngs if not p.exists()]
    assert not missing, f"run 31_ --what slides first; missing {missing}"

    prs = Presentation(a.base)
    src = prs.slides[-1]
    logo = [sh for sh in src.shapes if sh.shape_type == 13][0]
    logo_png = sdir / "_logo.png"
    logo_png.write_bytes(logo.image.blob)

    blank = next(l for l in prs.slide_layouts if l.name == "Blank")
    n0 = len(prs.slides)
    for i, png in enumerate(pngs):
        s = prs.slides.add_slide(blank)
        chrome(src, s, n0 + i + 1, logo_png)
        s.shapes.add_picture(str(png), Inches(BODY[0]), Inches(BODY[1]),
                             Inches(BODY[2]), Inches(BODY[3]))
        print(f"  slide {n0 + i + 1}: {png.name}")
    logo_png.unlink()
    prs.save(a.out)
    print("wrote", a.out, f"({len(prs.slides)} slides)")


if __name__ == "__main__":
    main()
