"""Vectorise the four line-art icons in assets/ into closed polygon rings, so Figure 4 panel a is drawn as
vector paths rather than as an embedded bitmap, and so the icons can be recoloured onto the project's palette.

The icons are flat-colour drawings on a transparent ground, which makes the conversion exact rather than a
trace: every pixel is assigned to one of four classes by its own colour, and the class masks are contoured.

  stroke   achromatic and dark          -> the outline, drawn last and on top
  blue     b clearly above r            -> the kidney
  pink     r clearly above (g + b) / 2  -> ears, paws, tail, tumour tissue
  fill     everything else opaque       -> the pale body / silhouette

Each fill mask is dilated by half the stroke width before contouring, so no white seam shows between a fill
and the outline that sits on it. The classes are drawn back to front, so the small overlap this creates is
covered by the class above.

Output: assets/cartoons.json, read by 23_ltl331_figure.py. Rerun only if the artwork changes.

Usage: python 26_cartoon_assets.py
"""
from __future__ import annotations

import hashlib
import json
from datetime import date
from pathlib import Path

import cv2
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
ASSETS = HERE / "assets"

ICONS = {
    "mouse": "mouse.webp",
    "mouse_graft": "mouse_kidney_graft.webp",
    "patient_prad": "patient_tumour_prad.webp",
    "patient_nepc": "patient_tumour_nepc.webp",
}
ORDER = ["fill", "blue", "pink", "stroke"]       # back to front

ALPHA = 128          # a pixel counts as drawn above this
DARK_L = 150         # mean channel below this, and nearly grey, is outline
DARK_SAT = 50
PINK_D = 12          # r - (g + b) / 2 above this is pink
BLUE_D = 8           # b - r above this is blue
MIN_AREA = 40        # px; drops speckle left by anti-aliasing
EPS = 0.9            # px; Douglas-Peucker tolerance, on images ~1,500-1,800 px wide
GROW = 3             # px; half the stroke width, to close the seam under the outline


def classify(rgba: np.ndarray) -> dict[str, np.ndarray]:
    """One boolean mask per class. Every opaque pixel lands in exactly one."""
    a = rgba[..., 3] >= ALPHA
    rgb = rgba[..., :3].astype(np.int16)
    r, g, b = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    lum = rgb.mean(2)
    sat = rgb.max(2) - rgb.min(2)

    stroke = a & (lum < DARK_L) & (sat < DARK_SAT)
    rest = a & ~stroke
    pink = rest & ((r - (g + b) / 2) > PINK_D)
    blue = rest & ~pink & ((b - r) > BLUE_D)
    fill = rest & ~pink & ~blue
    return {"stroke": stroke, "pink": pink, "blue": blue, "fill": fill}


def rings(mask: np.ndarray, grow: int) -> list[list[list[float]]]:
    """Closed rings of one mask, outer and holes, in pixel coordinates (y down)."""
    m = (mask.astype(np.uint8)) * 255
    k = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (3, 3))
    m = cv2.morphologyEx(m, cv2.MORPH_CLOSE, k)
    m = cv2.morphologyEx(m, cv2.MORPH_OPEN, k)
    if grow > 0:
        m = cv2.dilate(m, cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * grow + 1, 2 * grow + 1)))
    cs, hier = cv2.findContours(m, cv2.RETR_CCOMP, cv2.CHAIN_APPROX_SIMPLE)
    out = []
    for c in cs:
        if cv2.contourArea(c) < MIN_AREA:
            continue
        p = cv2.approxPolyDP(c, EPS, True).reshape(-1, 2).astype(float)
        if len(p) < 3:
            continue
        out.append(p.tolist())
    return out


def main() -> None:
    icons, src = {}, {}
    for name, fn in ICONS.items():
        path = ASSETS / fn
        src[fn] = hashlib.md5(path.read_bytes()).hexdigest()
        rgba = np.asarray(Image.open(path).convert("RGBA")).astype(np.int16)
        H, W = rgba.shape[:2]
        masks = classify(rgba)

        # the drawing's own bounding box, so the icon is normalised to its ink and not to the canvas
        drawn = np.zeros((H, W), bool)
        for m in masks.values():
            drawn |= m
        ys, xs = np.where(drawn)
        x0, x1, y0, y1 = xs.min(), xs.max() + 1, ys.min(), ys.max() + 1
        h = float(y1 - y0)

        layers = []
        for cls in ORDER:
            rr = rings(masks[cls], grow=0 if cls == "stroke" else GROW)
            polys = []
            for p in rr:
                q = np.asarray(p)
                q[:, 0] = (q[:, 0] - x0) / h              # unit height, y flipped to maths orientation
                q[:, 1] = (y1 - q[:, 1]) / h
                # cv2 gives an outer ring and its holes opposite orientations, which is all the
                # nonzero winding rule needs to cut the hole out; the y flip reverses both.
                polys.append(np.round(q, 4).tolist())
            if polys:
                layers.append({"class": cls, "polys": polys})
        icons[name] = {"source": fn, "aspect": float(x1 - x0) / h, "layers": layers}
        n = sum(len(p) for L in layers for p in L["polys"])
        print(f"{name:14s} {W}x{H}  aspect {icons[name]['aspect']:.3f}  "
              f"{sum(len(L['polys']) for L in layers)} rings, {n} points")

    doc = {"generated": str(date.today()), "generator": Path(__file__).name,
           "note": "polygon rings in a unit-height, y-up coordinate system; classes drawn in the listed order",
           "order": ORDER, "source_md5": src, "icons": icons}
    out = ASSETS / "cartoons.json"
    out.write_text(json.dumps(doc), encoding="utf-8")
    print("wrote", out, f"{out.stat().st_size / 1024:.0f} KB")


if __name__ == "__main__":
    main()
