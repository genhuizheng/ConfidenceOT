"""Split the (hand-edited) bio deck into a main deck with two application figures and a companion deck with the rest.

Works on the edited .pptx itself (no rebuild, so manual edits survive). Slides are kept or dropped by their title,
so the split does not depend on slide numbers. Slide-number fields renumber themselves.

    python -I split_bio_deck.py --src out/ConfidenceOT_bio_applications_20261202.pptx \
        --main out/ConfidenceOT_bio_20261202_main.pptx --more out/ConfidenceOT_bio_20261202_more_applications.pptx
"""
from __future__ import annotations

import argparse
from pathlib import Path

from pptx import Presentation
from pptx.util import Emu

MAIN_APPS = ("sciPlex2", "Zebrafish")            # title prefixes of the two applications kept in the main deck
MORE_APPS = ("IWR-1", "Kang", "LARRY", "França", "Watermelon")
APP_OVERVIEW = {"sciPlex2 Nutlin-3a": "sciPlex2", "Zebrafish heart cryoinjury": "Zebrafish",
                "Zebrafish IWR-1 (supporting)": "IWR-1", "Kang PBMC IFN-β": "Kang", "LARRY haematopoiesis": "LARRY",
                "França 2024: olaparib escalation": "França", "França 2024: acute persisters vs adapted lines": "França",
                "Watermelon PC9 + osimertinib": "Watermelon"}
CLOSING = ("Summary", "Limits and what is not done")


def title_of(s) -> str:
    ts = [(sh.top, sh.text_frame.text) for sh in s.shapes
          if sh.has_text_frame and sh.text_frame.text.strip() and not sh.text_frame.text.strip().isdigit()]
    ts = [t for top, t in sorted(ts) if Emu(top).inches < 0.7]
    return ts[0].strip() if ts else ""


def group_of(title: str) -> str:
    if not title:
        return "title"
    if title in APP_OVERVIEW:
        return APP_OVERVIEW[title]
    head = title.split(" | ")[0]
    for g in MAIN_APPS + MORE_APPS:
        if head.startswith(g):
            return g
    if head.startswith(("Figure 1", "Figure 2")):
        return "method"
    if head.startswith("CRISPR"):
        return "crispr"
    if title in CLOSING:
        return "closing"
    raise ValueError(f"unassigned slide: {title!r}")


def set_runs(shape, lines):
    """Replace paragraph texts run-by-run (first run gets the text, the others are emptied), keeping formatting."""
    paras = shape.text_frame.paragraphs
    assert len(paras) == len(lines), (len(paras), lines)
    for p, t in zip(paras, lines):
        runs = p.runs
        runs[0].text = t
        for r in runs[1:]:
            r.text = ""


def keep_only(prs, keep):
    sld = prs.slides._sldIdLst
    for s, sid in zip(list(prs.slides), list(sld)):
        if not keep(s):
            prs.part.drop_rel(sid.rId); sld.remove(sid)


def retitle(prs, title_lines, list_lines):
    s = prs.slides[0]
    boxes = [sh for sh in s.shapes if sh.has_text_frame and sh.text_frame.text.startswith(("ConfidenceOT-UOT", "sciPlex2"))]
    assert len(boxes) == 2, [b.text_frame.text for b in boxes]
    set_runs(boxes[0], title_lines)
    set_runs(boxes[1], list_lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", type=Path, required=True)
    ap.add_argument("--main", type=Path, required=True)
    ap.add_argument("--more", type=Path, required=True)
    a = ap.parse_args()

    groups = [group_of(title_of(s)) for s in Presentation(str(a.src)).slides]
    for g in MAIN_APPS + MORE_APPS:
        assert g in groups, f"no slides for {g}"

    prs = Presentation(str(a.src))
    keep = {id(s): g not in MORE_APPS for s, g in zip(prs.slides, groups)}
    keep_only(prs, lambda s: keep[id(s)])
    retitle(prs, ["ConfidenceOT-UOT in biological applications",
                  "Framework, Splatter benchmark, two applications and CRISPR lineage"],
            ["sciPlex2  |  zebrafish cryoinjury   (IWR-1, Kang, LARRY, França 2024 (2), Watermelon: companion deck)",
             "Research report, 2026-12-02"])
    prs.save(str(a.main))
    n_main = len(prs.slides)

    prs = Presentation(str(a.src))
    keep = {id(s): g in MORE_APPS + ("title", "closing") for s, g in zip(prs.slides, groups)}
    keep_only(prs, lambda s: keep[id(s)])
    retitle(prs, ["ConfidenceOT-UOT in biological applications (continued)",
                  "Six further applications, same standard figure framework"],
            ["IWR-1  |  Kang IFN-β  |  LARRY  |  França 2024 (2)  |  Watermelon",
             "Research report, 2026-12-02  (companion to the main deck: Figures 1-2, sciPlex2, zebrafish, CRISPR lineage)"])
    prs.save(str(a.more))
    print("source", len(groups), "| main", n_main, "->", a.main, "| more", len(prs.slides), "->", a.more)
    print("groups:", ascii({g: groups.count(g) for g in dict.fromkeys(groups)}))


if __name__ == "__main__":
    main()
