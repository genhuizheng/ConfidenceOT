"""Shared paths and helpers for the three application figures (2026-11-30). Style = report_20261118/figstyle.py
(NBT tokens, one sheet per figure, panel files cropped from the same rendering, no grey small text)."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO / "report_20261118"))
import figstyle as fs  # noqa: E402
import glyphs as gl  # noqa: E402

OUT = HERE / "out"
APP = REPO / "results/app_search_20261117"
RES = APP / "tacc_ot_20261123"
SZ = RES / "sz_20261130"
LARRY = REPO / "results/larry_20261112/score_tacc_20261113"
BEST, LOGCPM = "l5best", "logcpm_pca"
CFG_COL = {BEST: fs.REJECT, LOGCPM: "#8FB0C6"}
CFG_NAME = {BEST: "best preprocessing", LOGCPM: "logCPM only"}


def tsv(p, **kw):
    return pd.read_csv(p, sep="\t", **kw)


def write_data(name, tables: dict):
    d = OUT / name / "data"
    d.mkdir(parents=True, exist_ok=True)
    for k, t in tables.items():
        t.to_csv(d / f"{k}.tsv", sep="\t", index=False)


def write_text(name, caption, sources, notes):
    o = OUT / name
    o.mkdir(parents=True, exist_ok=True)
    (o / "caption.md").write_text(caption.strip() + "\n", encoding="utf-8")
    (o / "sources.md").write_text(sources.strip() + "\n", encoding="utf-8")
    (o / "panel_notes.json").write_text(json.dumps(notes, indent=1), encoding="utf-8")


def sch_frame(ax, title="schematic"):
    """Visually separate a schematic sub-area: dashed light frame; the word 'schematic' goes in the panel title."""
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((0.005, 0.005), 0.99, 0.99, boxstyle="round,pad=0,rounding_size=0.02", transform=ax.transAxes,
                                fc="#FAFAFA", ec=fs.NEUTRAL, lw=0.6, ls=(0, (2.5, 1.8)), zorder=0))
