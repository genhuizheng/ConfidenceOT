"""ConfidenceOT-UOT biological application deck, built from report_20261201_bio/framework/<app>/.

Per application: one overview slide (main figure + question, findings, validation, limits), one slide per figure row
(the panel crops side by side, under each panel what it shows and its result, numbers from source_data), and the
supplementary QC figure. Before the applications (added 2026-12-02): Figure 1 (framework, out/Figure1) and Figure 2
(Splatter benchmark, figure2_splatter/out/Figure2), overview + panel slides each. After the applications (added 2026-12-02): CRISPR lineage tables (RNA arm per mouse, RNA + CNV per tool), numbers
read from results/rna_cnv_clade_20261123 at build time. Slide text: bio_deck_content.py. Branding (logo, bars) is copied from the 2026-11-18 deck.

    python -I build_bio_deck.py --template out/ConfidenceOT_20261118_v4.pptx --out out/ConfidenceOT_bio_applications_20261202.pptx
"""
from __future__ import annotations

import argparse
import copy
import io
import json
import sys
from pathlib import Path

from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from build_deck import ACC, FONT, GRN, INK, ORANGE, SRC, SUB, txt  # noqa: E402
import bio_deck_content as C  # noqa: E402

FW = HERE.parent / "report_20261201_bio" / "framework"
SW, SH = 13.333, 7.5
LIGHT = RGBColor(0xF3, 0xF4, 0xF5); EDGE = RGBColor(0xB0, 0xB5, 0xB9)


class Deck:
    def __init__(self, template: Path):
        self.prs = Presentation(str(template))
        ref = self.prs.slides[2]
        self.brand_xml, self.logo = [], None
        for sh in ref.shapes:
            if sh.name in ("Rectangle 5", "Rectangle 6"):
                self.brand_xml.append(copy.deepcopy(sh._element))
            elif sh.shape_type == 13 and self.logo is None and sh.top < Inches(0.3):   # the logo, top-left
                self.logo = (sh.image.blob, sh.left, sh.top, sh.width, sh.height)
        assert len(self.brand_xml) == 2 and self.logo, "branding not found in template"
        sld = self.prs.slides._sldIdLst
        for s in list(sld):
            self.prs.part.drop_rel(s.rId); sld.remove(s)
        self.blank = self.prs.slide_layouts[6]
        self.n = 0

    def slide(self, title, notes=None):
        s = self.prs.slides.add_slide(self.blank)
        for ph in list(s.placeholders):
            ph._element.getparent().remove(ph._element)
        for el in self.brand_xml:
            s.shapes._spTree.append(copy.deepcopy(el))
        blob, l, t, w, h = self.logo
        s.shapes.add_picture(io.BytesIO(blob), l, t, w, h)
        if title:
            txt(s, 4.45, 0.04, 8.75, 0.62, [[(title, {"size": 22 if len(title) <= 60 else 18})]], anchor=MSO_ANCHOR.MIDDLE)
        if notes:
            s.notes_slide.notes_text_frame.text = notes
        self.n += 1
        return s

    def picture(self, s, path: Path, box):
        x, y, w, h = box
        with Image.open(path) as im:
            iw, ih = im.size
        r = iw / ih
        pw, ph = (w, w / r) if w / h < r else (h * r, h)
        px, py = x + (w - pw) / 2, y + (h - ph) / 2
        s.shapes.add_picture(str(path), Inches(px), Inches(py), Inches(pw), Inches(ph))
        return px, py, pw, ph


def P(text, **o):
    return [(text, o)]


def sp(pts, para):
    return ("__space__", pts, para)


def bullets(items, size):
    out = []
    for i, t in enumerate(items):
        para = [("-  ", {"size": size, "color": ORANGE, "bold": True}), (t, {"size": size})]
        out.append(para if i == 0 else sp(5, para))
    return out


# ---------------------------------------------------------------- opening / closing
def opening(D: Deck):
    s = D.slide(None)
    txt(s, 0.9, 2.0, 11.6, 1.7, [P("ConfidenceOT-UOT in biological applications", size=36, bold=True, color=ORANGE),
                                 sp(8, P("Eight applications, one standard figure framework", size=22))])
    txt(s, 0.9, 4.2, 11.6, 1.4, [P("sciPlex2  |  zebrafish cryoinjury  |  IWR-1  |  Kang IFN-β  |  LARRY  |  França 2024 (2)  |  Watermelon",
                                   size=16, color=SUB),
                                 sp(14, P("Research report, 2026-12-02", size=16, color=SUB))])

    s = D.slide("Eight applications at a glance")
    rows = [("Application", "System", "Shown OT unit", "Main result", "Evidence the OT never sees")]
    rows += [(a["name"], a["system"], a["unit"], a["summary"], a["evidence"]) for a in C.APPS]
    widths = [1.75, 3.0, 1.85, 4.25, 1.75]
    tb = s.shapes.add_table(len(rows), 5, Inches(0.35), Inches(0.82), Inches(sum(widths)), Inches(6.3)).table
    for j, w in enumerate(widths):
        tb.columns[j].width = Inches(w)
    for i, r in enumerate(rows):
        for j, v in enumerate(r):
            c = tb.cell(i, j); c.text = ""
            c.margin_left = c.margin_right = Inches(0.05); c.margin_top = c.margin_bottom = Inches(0.025)
            p = c.text_frame.paragraphs[0]; run = p.add_run(); run.text = v
            f = run.font; f.name = FONT; f.size = Pt(10.5 if i else 11); f.bold = (i == 0 or j == 0)
            f.color.rgb = RGBColor(0xFF, 0xFF, 0xFF) if i == 0 else (ORANGE if j == 0 else INK)
            c.fill.solid(); c.fill.fore_color.rgb = RGBColor(0x5A, 0x60, 0x66) if i == 0 else (LIGHT if i % 2 else RGBColor(0xFF, 0xFF, 0xFF))

    s = D.slide("One framework for every figure")
    txt(s, 0.5, 0.8, 12.3, 0.8, [P("Only ConfidenceOT-UOT is shown (M4-E gate, acceptance 0.99, production preprocessing). "
                                   "A rejected cell has no counterpart in the other sample; this is not death and not ancestry.", size=15)])
    n, cols = len(C.FRAMEWORK), 4
    w, h, gx, gy, x0, y0 = 2.95, 1.42, 0.17, 0.17, 0.5, 1.75
    for k, (lt, title, desc) in enumerate(C.FRAMEWORK):
        x, y = x0 + (k % cols) * (w + gx), y0 + (k // cols) * (h + gy)
        b = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
        b.fill.solid(); b.fill.fore_color.rgb = LIGHT; b.line.color.rgb = EDGE; b.adjustments[0] = 0.07
        txt(s, x + 0.08, y + 0.06, w - 0.16, h - 0.1, [[(f"{lt}  ", {"bold": True, "color": ORANGE, "size": 14}), (title, {"bold": True, "size": 14})],
                                                    sp(3, P(desc, size=10.5))])
    txt(s, x0 + 3 * (w + gx), y0 + 2 * (h + gy), w, h,
        [P("Per application", bold=True, size=13, color=ORANGE),
         sp(3, P("overview slide, one slide per figure row (what each panel shows + its result), QC figure", size=10.5))])


def closing(D: Deck):
    s = D.slide("Summary")
    paras = []
    for i, a in enumerate(C.APPS):
        para = [(f"{a['label']}   ", {"bold": True, "color": ORANGE, "size": 15}), (a["summary"], {"size": 15})]
        paras.append(para if i == 0 else sp(9, para))
    txt(s, 0.7, 0.95, 12.0, 6.2, paras)
    s = D.slide("Limits and what is not done")
    txt(s, 0.8, 1.1, 11.8, 5.6, bullets(C.NOT_DONE, 17))


# ---------------------------------------------------------------- method figures 1 and 2 (added 2026-12-02)
FIG1_DIR = HERE / "out" / "Figure1"
FIG2_DIR = HERE.parent / "figure2_splatter" / "out" / "Figure2"
ASSETS = HERE / "out" / "deck_assets"


def method_overview(D: Deck, F: dict, png: Path, img_w: float, notes: str):
    s = D.slide(F["title"], notes=notes)
    _, _, pw, _ = D.picture(s, png, (0.3, 0.76, img_w, 6.62))
    x = 0.3 + img_w + 0.3
    body = [P("Question", bold=True, color=ORANGE, size=14), sp(2, P(F["question"], size=14)),
            sp(10, P("Findings", bold=True, color=ORANGE, size=14))]
    for t in F["findings"]:
        body.append(sp(4, [("-  ", {"size": 13.5, "color": ORANGE, "bold": True}), (t, {"size": 13.5})]))
    body += [sp(10, [("Validation  ", {"bold": True, "color": GRN, "size": 12.5}), (F["validation"], {"size": 12.5})]),
             sp(6, [("Limits  ", {"bold": True, "color": ACC, "size": 12.5}), (F["limits"], {"size": 12.5})])]
    txt(s, x, 0.85, SW - x - 0.3, 6.4, body)


def panel_text(k, p, fs):
    return [[(f"{k}  ", {"bold": True, "color": ORANGE, "size": fs + 2}), (p[0], {"bold": True, "size": fs + 1})],
            sp(3, [("Shown  ", {"bold": True, "color": SRC, "size": fs}), (p[1], {"size": fs})]),
            sp(4, [("Result  ", {"bold": True, "color": GRN, "size": fs}), (p[2], {"size": fs})])]


def method_row(D: Deck, F: dict, label: str, items, notes=None):
    """Panels side by side, each with its text underneath (as row_slide). items: [(letter, png)]."""
    title = f"{label} | " + ", ".join(f"{k} {F['panels'][k][0]}" for k, _ in items)
    s = D.slide(title, notes=notes)
    sizes = []
    for _, png in items:
        with Image.open(png) as im:
            dpi = im.info.get("dpi", (600, 600))[0]
            sizes.append((im.size[0] / dpi, im.size[1] / dpi))
    gap, maxw, maxh = 0.28, 12.75, 4.0
    sc = min((maxw - gap * (len(items) - 1)) / sum(w for w, _ in sizes), maxh / max(h for _, h in sizes))
    tot = sum(w for w, _ in sizes) * sc + gap * (len(items) - 1)
    x, y = (SW - tot) / 2, 0.8
    hmax = max(h for _, h in sizes) * sc
    for (k, png), (w, h) in zip(items, sizes):
        s.shapes.add_picture(str(png), Inches(x), Inches(y), Inches(w * sc), Inches(h * sc))
        ty = y + hmax + 0.14
        txt(s, x, ty, w * sc, SH - ty - 0.12, panel_text(k, F["panels"][k], 12))
        x += w * sc + gap


def method_wide(D: Deck, F: dict, label: str, items, notes=None):
    """Wide panels stacked, each with its text to the right. items: [(letter, png)]."""
    title = f"{label} | " + ", ".join(f"{k} {F['panels'][k][0]}" for k, _ in items)
    s = D.slide(title, notes=notes)
    iw, x_txt = 9.0, 9.55
    y = 0.85
    for k, png in items:
        with Image.open(png) as im:
            r = im.size[1] / im.size[0]
        h = iw * r
        s.shapes.add_picture(str(png), Inches(0.3), Inches(y), Inches(iw), Inches(h))
        txt(s, x_txt, y + 0.05, SW - x_txt - 0.3, max(h, 1.6), panel_text(k, F["panels"][k], 12))
        y += max(h, 1.75) + 0.3


def fig2_design_crop() -> Path:
    """Top band of Figure 2 (panel a + method key), cut from the composite at panel b's top edge."""
    meta = json.loads((FIG2_DIR / "Figure2_panels.json").read_text())
    H = meta["size_in"][1]; top_b = meta["panels"]["b"][3]
    ASSETS.mkdir(parents=True, exist_ok=True)
    out = ASSETS / "Figure2_design_and_key.png"
    with Image.open(FIG2_DIR / "Figure2.png") as im:
        px = im.size[1] / H
        im.crop((0, 0, im.size[0], int((H - top_b - 0.04) * px))).save(out)
    return out


def method_figures(D: Deck):
    F1, F2 = C.FIG1, C.FIG2
    cap1 = (FIG1_DIR / "caption.md").read_text(encoding="utf-8")
    cap2 = (FIG2_DIR.parent.parent / "CAPTION.md").read_text(encoding="utf-8")
    method_overview(D, F1, FIG1_DIR / "Figure1.png", 7.6, cap1)
    method_row(D, F1, "Figure 1", [(k, FIG1_DIR / f"Figure1_panel_{k}.png") for k in "ab"])
    method_wide(D, F1, "Figure 1", [(k, FIG1_DIR / f"Figure1_panel_{k}.png") for k in "cd"])
    method_overview(D, F2, FIG2_DIR / "Figure2.png", 5.3, cap2)
    s = D.slide(f"Figure 2 | a {F2['panels']['a'][0]}", notes=None)
    _, py, _, ph = D.picture(s, fig2_design_crop(), (0.3, 0.8, 12.75, 4.3))
    ty = py + ph + 0.2
    txt(s, 0.5, ty, 12.3, SH - ty - 0.15, panel_text("a", F2["panels"]["a"], 13))
    method_wide(D, F2, "Figure 2", [(k, FIG2_DIR / f"Figure2_panel_{k}.png") for k in "bc"])
    method_wide(D, F2, "Figure 2", [(k, FIG2_DIR / f"Figure2_panel_{k}.png") for k in "de"])
    method_row(D, F2, "Figure 2", [(k, FIG2_DIR / f"Figure2_panel_{k}.png") for k in "fg"])


# ---------------------------------------------------------------- per application
def caption_lines(app_dir: Path):
    t = (app_dir / "captions.md").read_text(encoding="utf-8")
    return t


def overview(D: Deck, a: dict, d: Path):
    s = D.slide(a["name"], notes=caption_lines(d))
    D.picture(s, d / "main_figure.png", (0.3, 0.76, 4.1, 6.62))
    x, w = 4.65, 8.4
    body = [P("Question", bold=True, color=ORANGE, size=14), sp(2, P(a["question"], size=14)),
            sp(8, [("Data  ", {"bold": True, "color": SRC, "size": 12}), (a["system"] + ".  ", {"size": 12}),
                   ("Shown unit: ", {"bold": True, "size": 12}), (a["unit"], {"size": 12})]),
            sp(10, P("Findings", bold=True, color=ORANGE, size=14))]
    for i, t in enumerate(a["findings"]):
        body.append(sp(4, [("-  ", {"size": 13.5, "color": ORANGE, "bold": True}), (t, {"size": 13.5})]))
    body += [sp(10, [("Validation  ", {"bold": True, "color": GRN, "size": 12.5}), (a["validation"], {"size": 12.5})]),
             sp(6, [("Limits  ", {"bold": True, "color": ACC, "size": 12.5}), (a["limits"], {"size": 12.5})])]
    txt(s, x, 0.85, w, 6.4, body)


def rows_of(d: Path):
    meta = json.loads((d / "main_figure_panels.json").read_text())["panels"]
    by = {}
    for k, (x0, y0, x1, y1) in meta.items():
        by.setdefault(round(y1, 2), []).append((x0, k))
    return [[k for _, k in sorted(v)] for _, v in sorted(by.items(), reverse=True)]


def row_slide(D: Deck, a: dict, d: Path, letters):
    pans = [a["panels"][k] for k in letters]
    title = f"{a['label']} | " + ", ".join(f"{k} {p[0]}" for k, p in zip(letters, pans))
    cap = caption_lines(d)
    notes = "\n".join(l for l in cap.splitlines() if any(l.lstrip("- ").startswith(f"**{k}**") for k in letters))
    s = D.slide(title, notes=notes or None)
    sizes = []
    for k in letters:
        with Image.open(d / "panels" / f"panel_{k}.png") as im:
            sizes.append((im.size[0] / 600, im.size[1] / 600))
    gap, maxw, maxh = 0.28, 12.75, 3.85
    sc = min((maxw - gap * (len(letters) - 1)) / sum(w for w, _ in sizes), maxh / max(h for _, h in sizes))
    tot = sum(w for w, _ in sizes) * sc + gap * (len(letters) - 1)
    x, y = (SW - tot) / 2, 0.8
    hmax = max(h for _, h in sizes) * sc
    fs = 12 if len(letters) == 2 else 11
    for k, (w, h), p in zip(letters, sizes, pans):
        s.shapes.add_picture(str(d / "panels" / f"panel_{k}.png"), Inches(x), Inches(y), Inches(w * sc), Inches(h * sc))
        ty = y + hmax + 0.14
        txt(s, x, ty, w * sc, SH - ty - 0.12,
            [[(f"{k}  ", {"bold": True, "color": ORANGE, "size": fs + 2}), (p[0], {"bold": True, "size": fs + 1})],
             sp(3, [("Shown  ", {"bold": True, "color": SRC, "size": fs}), (p[1], {"size": fs})]),
             sp(4, [("Result  ", {"bold": True, "color": GRN, "size": fs}), (p[2], {"size": fs})])])
        x += w * sc + gap


def qc_slide(D: Deck, a: dict, d: Path):
    s = D.slide(f"{a['label']} | Supplementary QC")
    D.picture(s, d / "supplementary_qc.png", (0.3, 0.85, 12.75, 4.6))
    txt(s, 0.5, 5.65, 12.3, 1.5,
        [[("Shown  ", {"bold": True, "color": SRC, "size": 13}),
          ("sequencing depth, detected genes, mitochondrial and ribosomal fractions of retained and rejected cells, per side of the shown unit.", {"size": 13})],
         sp(5, [("Note  ", {"bold": True, "color": ACC, "size": 13}),
                ("per-cell confidence scores were not saved by the refits (gates only), so they are not shown.", {"size": 13})])])


# ---------------------------------------------------------------- CRISPR lineage tables (added 2026-12-02)
RES = HERE.parent / "results" / "rna_cnv_clade_20261123"
STRATA = [("KPTracer", "L1", "KP pair"), ("KPTracer", "L23", "KP pooled"), ("Quinn2021", "L23", "Quinn")]
TOOLS = [("rna", "RNA"), ("infercnvpy", "infercnvpy"), ("infercnv", "inferCNV"), ("pyinfercnv", "pyinfercnv"),
         ("copykat", "CopyKAT"), ("pycopykat", "pycopykat"), ("conicsmat", "CONICSmat"),
         ("genomicinstability_noref", "genomicInstability")]
HEAD = RGBColor(0x5A, 0x60, 0x66); WHITE = RGBColor(0xFF, 0xFF, 0xFF)


def table(s, rows, widths, x, y, h, fs=10.5, bold_cols=(0, 1), group_col=0):
    tb = s.shapes.add_table(len(rows), len(widths), Inches(x), Inches(y), Inches(sum(widths)), Inches(h)).table
    for j, w in enumerate(widths):
        tb.columns[j].width = Inches(w)
    band, prev = 0, None
    for i, r in enumerate(rows):
        if i and r[group_col] != prev:
            band ^= 1; prev = r[group_col]
        tb.rows[i].height = Inches(h / len(rows))
        for j, v in enumerate(r):
            c = tb.cell(i, j); c.text = ""
            c.margin_left = c.margin_right = Inches(0.05); c.margin_top = c.margin_bottom = Inches(0.01)
            c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]; p.alignment = PP_ALIGN.LEFT if j in bold_cols else PP_ALIGN.CENTER
            p.font.size = Pt(fs)   # also sizes the end-of-paragraph mark, so empty cells do not grow the row
            run = p.add_run(); run.text = v
            f = run.font; f.name = FONT; f.size = Pt(fs); f.bold = (i == 0 or j in bold_cols)
            f.color.rgb = WHITE if i == 0 else (ORANGE if j == 0 else INK)
            c.fill.solid(); c.fill.fore_color.rgb = HEAD if i == 0 else (LIGHT if band else WHITE)
    return tb


def crispr_tables():
    import pandas as pd
    u = pd.read_csv(RES / "cot_clade_flow_l5best" / "rna" / "units.tsv", sep="\t")
    t = pd.read_csv(RES / "score_tools_20261201" / "units.tsv", sep="\t")
    t = t[t.config == "l5best"]
    rna = t[t.arm == "rna"].set_index("unit").same_clade
    chk = u.set_index("unit").same_clade.reindex(rna.index)
    assert (chk - rna).abs().max() < 1e-4, "flow-figure RNA rows disagree with 10_score_arms"
    order = []
    for ds, lv, lab in STRATA:
        g = u[(u.dataset == ds) & (u.level == lv)].groupby("mouse")
        for m, gg in sorted(g, key=lambda kv: -kv[1].same_clade.mean()):
            order.append((ds, lv, lab, str(m), gg))
    return order, t


def fmt(v):
    return "" if v != v else f"{v:.3f}"


FLOW = RES / "cot_clade_flow_l5best" / "rna"


def unit_title(unit: str) -> str:
    parts = unit.split("__")
    if parts[0] == "L1":
        return f"{parts[2]} -> {parts[3]}"
    if "Quinn" in parts[1]:
        return f"{parts[2]} -> {parts[3]}"
    return f"{parts[2]} -> all metastases of the family"


def crispr_figures(D: Deck, order):
    K = C.CRISPR
    s = D.slide(K["title_key"])
    txt(s, 0.6, 0.9, 12.1, 6.3, [sp(0 if i == 0 else 7, [(f"{a}  ", {"bold": True, "color": SRC, "size": 14}), (b, {"size": 14})])
                                 for i, (a, b) in enumerate(K["key"])])
    folder = {"KP pair": "KP_pair_", "KP pooled": "KP_pooled_", "Quinn": "Quinn_"}
    for ds, lv, lab, m, g in order:
        if lv != "L23":   # figures: pooled level only (KP pooled + Quinn); the table has every unit (user 2026-12-02)
            continue
        for _, r in g.sort_values("unit").iterrows():
            png = FLOW / f"{folder[lab]}{m}" / f"{r.unit}.png"
            assert png.exists(), png
            s = D.slide(f"CRISPR lineage | {lab} {m}: {unit_title(r.unit)}", notes=f"{r.unit}  {png}")
            _, _, pw, _ = D.picture(s, png, (0.25, 0.75, 8.0, 6.3))
            x = 0.25 + pw + 0.35
            dc = r.diff_clade_named_source + r.diff_clade_source_without_clade
            def kv(k, v):
                return sp(5, [(f"{k}  ", {"bold": True, "color": SRC, "size": 14}), (v, {"size": 14})])
            body = [P(f"{lab} {m}", bold=True, color=ORANGE, size=16), sp(2, P(unit_title(r.unit), size=13)),
                    sp(14, P("Same-clade overlap", bold=True, color=ORANGE, size=14)),
                    kv("This unit", f"{r.same_clade:.3f}")]
            if len(g) > 1:
                body.append(kv(f"Mean over the {len(g)} units of this mouse", f"{g.same_clade.mean():.3f}"))
            body += [sp(16, P(K["defs"][0][1][0].upper() + K["defs"][0][1][1:], size=11.5))]
            txt(s, x, 0.9, SW - x - 0.3, 6.3, body)


def crispr_section(D: Deck):
    K = C.CRISPR
    order, t = crispr_tables()
    ok = t[t.status == "ok"]
    rows = [("Stratum", "Mouse / sample", "Units") + tuple(n for _, n in TOOLS)]
    for ds, lv, lab, m, g in order:
        r = [lab, m, str(len(g))]
        units = set(g.unit)
        for a, _ in TOOLS:
            x = ok[(ok.arm == a) & ok.unit.isin(units)]
            v = fmt(x.same_clade.mean()) if len(x) else ""
            if len(x) and len(x) < len(units):
                v += f" ({len(x)}/{len(units)})"
            r.append(v)
        rows.append(tuple(r))
    notes = K["setup"] + "\n\n" + "\n".join(f"{a}: {b}" for a, b in K["defs"]) + "\n\n" + "\n".join(K["read"]) + "\n\n" + K["coverage"]
    s = D.slide(K["title"], notes=notes)
    table(s, rows, [1.0, 1.15, 0.55] + [1.08] * 7 + [1.45], 0.3, 0.85, min(5.1, 0.45 * len(rows)), fs=10)
    txt(s, 0.3, 5.98, 12.75, 1.15,
        [[("Same-clade overlap  ", {"bold": True, "color": SRC, "size": 10.5}), (K["defs"][0][1], {"size": 10.5}),
          ("  " + K["defs"][2][1][0].upper() + K["defs"][2][1][1:], {"size": 10.5})],
         sp(2, [("RNA + CNV  ", {"bold": True, "color": SRC, "size": 10.5}), (K["cnv_arm"], {"size": 10.5})]),
         sp(2, [("Coverage  ", {"bold": True, "color": ACC, "size": 10.5}), (K["coverage"], {"size": 10.5})])])
    s = D.slide(K["title_read"], notes=K["setup"])
    txt(s, 0.7, 1.0, 11.9, 4.6, bullets(K["read"], 16))
    txt(s, 0.7, 5.7, 11.9, 1.3, [P(K["setup"], size=12)])
    crispr_figures(D, order)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--template", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    D = Deck(a.template)
    opening(D)
    method_figures(D)
    for app in C.APPS:
        d = FW / app["key"]
        overview(D, app, d)
        rows = rows_of(d)
        assert sorted(sum(rows, [])) == sorted(app["panels"]), (app["key"], rows)
        for r in rows:
            row_slide(D, app, d, r)
        qc_slide(D, app, d)
    crispr_section(D)
    closing(D)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    D.prs.save(str(a.out))
    print("slides", D.n, "->", a.out)


if __name__ == "__main__":
    main()
