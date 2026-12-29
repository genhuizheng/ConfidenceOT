"""Figure 4 as slides: one band of the page per slide, pictures only, in the progress report's own template.

The page is cut into four bands at gaps that exist in the layout, so no cut crosses a panel, a title or a tick
label. The boundaries below are read off 23_ltl331_figure.py's own block arithmetic (page 9.72 in tall, measured
from the bottom):

  a + b   6.865 - 9.720   b2's axes stop at 6.86, c's title starts at 6.77 and ends at 6.86
  c       5.075 - 6.865   c's lower row stops at 5.10, d's title ends at 5.05
  d + e   2.315 - 5.075   e's links stop at 2.34, f's title ends at 2.29
  f + g   0.000 - 2.315   g's rotated column labels run to the page foot

Each band is placed on a Blank slide with the deck's own chrome: the logo at the top left, the burnt-orange
footer bar, and the slide number. No text is added: the slides carry the figure and nothing else.

Usage: python 27_ltl331_slides.py --version V18 --base <deck.pptx> --out <deck.pptx>
"""
from __future__ import annotations

import argparse
import copy
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.util import Emu, Inches

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
RES = ROOT / "results" / "app_full_20261220"

PAGE_H = 9.72                      # the figure's page height, in inches
BANDS = [("ab", 6.865, 9.720),     # name, bottom, top - in inches from the foot of the page
         ("c", 5.075, 6.865),
         ("de", 2.315, 5.075),
         ("fg", 0.000, 2.315)]

# the deck's own geometry, measured from its existing slides
LOGO = (0.10, 0.10, 3.29, 0.57)    # left, top, width, height
BODY_TOP, BODY_H = 0.80, 6.24      # the content band every slide uses
BODY_W_MAX = 12.14                 # the widest picture the deck places


def crop_bands(png: Path, outdir: Path) -> list[Path]:
    im = Image.open(png)
    dpi = im.info.get("dpi", (400, 400))[1]
    assert abs(im.height / dpi - PAGE_H) < 0.02, f"{im.height} px at {dpi} dpi is not a {PAGE_H} in page"
    outdir.mkdir(parents=True, exist_ok=True)
    out = []
    for name, y0, y1 in BANDS:
        top = round((PAGE_H - y1) * dpi)
        bot = round((PAGE_H - y0) * dpi)
        p = outdir / f"Figure4_{name}.png"
        im.crop((0, top, im.width, bot)).save(p, dpi=(dpi, dpi))
        print(f"  {name:3s} {y0:.3f}-{y1:.3f} in -> rows {top}-{bot}  {im.width}x{bot - top}")
        out.append(p)
    return out


def chrome(prs: Presentation, src, slide, number: int, logo_png: Path) -> None:
    """Give a new slide the deck's own logo, footer bar and number, copied from an existing slide."""
    slide.shapes.add_picture(str(logo_png), Inches(LOGO[0]), Inches(LOGO[1]),
                             Inches(LOGO[2]), Inches(LOGO[3]))
    rects = [sh for sh in src.shapes if sh.shape_type == 1]
    for sh in rects:
        slide.shapes._spTree.append(copy.deepcopy(sh._element))
    new = [sh for sh in slide.shapes if sh.shape_type == 1]
    new[-1].text_frame.paragraphs[0].runs[0].text = str(number)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="V18")
    ap.add_argument("--base", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    vdir = RES / "figures" / "ltl331" / a.version
    bands = crop_bands(vdir / "Figure4_ltl331.png", vdir / "slides")

    prs = Presentation(a.base)
    src = prs.slides[-1]                                   # the slide whose chrome is copied
    logo = [sh for sh in src.shapes if sh.shape_type == 13][0]
    logo_png = vdir / "slides" / "_logo.png"
    logo_png.write_bytes(logo.image.blob)

    blank = next(l for l in prs.slide_layouts if l.name == "Blank")
    n0 = len(prs.slides)
    for i, band in enumerate(bands):
        s = prs.slides.add_slide(blank)
        chrome(prs, src, s, n0 + i + 1, logo_png)
        im = Image.open(band)
        asp = im.width / im.height
        w = min(BODY_W_MAX, BODY_H * asp)                  # every band is wider than the body is tall
        h = w / asp
        s.shapes.add_picture(str(band), Inches((13.3333 - w) / 2),
                             Inches(BODY_TOP + (BODY_H - h) / 2), Inches(w), Inches(h))
        print(f"  slide {n0 + i + 1}: {band.name}  {w:.2f} x {h:.2f} in")
    logo_png.unlink()
    prs.save(a.out)
    print("wrote", a.out, f"({len(prs.slides)} slides)")


if __name__ == "__main__":
    main()
