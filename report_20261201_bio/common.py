"""Shared paths and helpers for the four biological application figures (user brief 2026-12-01, Part I).
Style = report_20261118/figstyle.py (NBT tokens, absolute-inch sheet, panel files cropped from the same rendering,
no grey small text). Data = results/app_bio_20261201/analysis/fig*/ written by lineage_validation/app_bio_20261201/11_-15_.
"""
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
AN = REPO / "results/app_bio_20261201/analysis"
METHODS = ["BOT", "UOT", "ConfidenceOT-BOT", "ConfidenceOT-UOT"]
MCOL = {"BOT": "#9A9A9A", "UOT": "#37536B", "ConfidenceOT-BOT": "#E39A86", "ConfidenceOT-UOT": fs.REJECT}
MSHORT = {"BOT": "BOT", "UOT": "UOT", "ConfidenceOT-BOT": "CoT-BOT", "ConfidenceOT-UOT": "CoT-UOT"}
DIV = "RdBu_r"


def tsv(p, **kw):
    return pd.read_csv(p, sep="\t", **kw)


def write_data(name, tables: dict):
    d = OUT / name / "source_data"
    d.mkdir(parents=True, exist_ok=True)
    for k, t in tables.items():
        t.to_csv(d / f"{k}.tsv", sep="\t", index=False)


def write_text(name, caption, sources, notes):
    o = OUT / name
    o.mkdir(parents=True, exist_ok=True)
    (o / "caption.md").write_text(caption.strip() + "\n", encoding="utf-8")
    (o / "sources.md").write_text(sources.strip() + "\n", encoding="utf-8")
    (o / "panel_notes.json").write_text(json.dumps(notes, indent=1), encoding="utf-8")


def sch_frame(ax):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((0.005, 0.005), 0.99, 0.99, boxstyle="round,pad=0,rounding_size=0.02", transform=ax.transAxes,
                                fc="#FAFAFA", ec=fs.NEUTRAL, lw=0.6, ls=(0, (2.5, 1.8)), zorder=0))


def method_legend(ax, x, y, methods=METHODS, dy=0.13, size=None, marker="s"):
    """Inline method key in axes coordinates (one row per method, text in ink, swatch in the method colour)."""
    for k, m in enumerate(methods):
        ax.scatter([x], [y - k * dy], s=14, marker=marker, color=MCOL[m], transform=ax.transAxes, clip_on=False, lw=0)
        ax.text(x + 0.04, y - k * dy, MSHORT[m], transform=ax.transAxes, va="center", ha="left", fontsize=size or fs.FS_SMALL, color=fs.INK)


def nes_heatmap(sh, ax, M, F, cax=None, vmax=3.0, title_cols=None, fdr=0.05):
    """Hallmark NES heatmap: rows = sets, columns = contrasts; a dot marks FDR < 0.05. One quantity (NES)."""
    im = ax.imshow(M.to_numpy(float), cmap=DIV, vmin=-vmax, vmax=vmax, aspect="auto", interpolation="nearest")
    rr, cc = np.where((F.to_numpy(float) < fdr))
    ax.scatter(cc, rr, s=2.2, color=fs.INK, lw=0)
    ax.set_yticks(range(len(M.index))); ax.set_yticklabels([s.replace("HALLMARK_", "").replace("_", " ").lower() for s in M.index], fontsize=5.0)
    ax.set_xticks(range(len(M.columns))); ax.set_xticklabels(title_cols or list(M.columns), rotation=90, fontsize=5.2)
    ax.tick_params(length=1.2, pad=1)
    for s in ax.spines.values():
        s.set_linewidth(0.4)
    if cax is not None:
        cb = sh.fig.colorbar(im, cax=cax); cb.set_ticks([-vmax, 0, vmax]); cb.outline.set_linewidth(0.4)
        cb.ax.tick_params(labelsize=5.2, length=1.5); cb.set_label("NES, rejected vs retained", fontsize=5.4)
    return im
