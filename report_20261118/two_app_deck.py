"""Deck with the two applications sciPlex2 and zebrafish only (user 2026-12-16), cut from the hand-edited main deck.

Keeps the title slide (subtitle rewritten) and every sciPlex2 / zebrafish slide unchanged; drops Figures 1-2, CRISPR
lineage, Summary and Limits (those two cover all eight applications).

    python -I two_app_deck.py --src out/ConfidenceOT_bio_20261202_main.pptx --out out/ConfidenceOT_bio_20261202_sciplex2_zebrafish.pptx
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from pptx import Presentation

sys.path.insert(0, str(Path(__file__).resolve().parent))
from split_bio_deck import group_of, keep_only, retitle, title_of  # noqa: E402

KEEP = ("title", "sciPlex2", "Zebrafish")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    prs = Presentation(str(a.src))
    groups = [group_of(title_of(s)) for s in prs.slides]
    assert groups[0] == "title" and groups.count("title") == 1
    keep = {id(s): g in KEEP for s, g in zip(prs.slides, groups)}
    keep_only(prs, lambda s: keep[id(s)])
    retitle(prs, ["ConfidenceOT-UOT in biological applications",
                  "Two applications: sciPlex2 Nutlin-3a and zebrafish heart cryoinjury"],
            ["sciPlex2  |  zebrafish cryoinjury", "Research report, 2026-12-02"])
    prs.save(str(a.out))
    print("kept", len(prs.slides), "of", len(groups), "->", a.out,
          ascii({g: groups.count(g) for g in KEEP}))


if __name__ == "__main__":
    main()
