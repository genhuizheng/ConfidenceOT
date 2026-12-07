"""One composite figure per representation: the 15 mice's clade UMAPs side by side (user 2026-12-06: "组合成一个大图，
RNA一张CNV一张，RNA+CNV一张").

    python lineage_validation/clade_umap_20261203/03_composite.py --data UMAP_ROOT --out FIGURE_DIR \
        [--reps l5best cnv l5best_cnv]

Each panel is 02_plot_clade_umap.py's panel without its legend (clade as colour, primary circle / metastasis triangle,
cells without a clade light; colours fixed per mouse, so a clade has the same colour in every composite). Panel title:
mouse, number of clades, primary / metastasis cells. One figure per dataset x representation (user: "分两个数据集", 6 figures). Writes FIGURE_DIR/
composite_<dataset>_<rep>.{pdf,png}; refuses to overwrite.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = Path(__file__).resolve().parent
_s = importlib.util.spec_from_file_location("plot02", HERE / "02_plot_clade_umap.py")
P2 = importlib.util.module_from_spec(_s); _s.loader.exec_module(P2)

TITLE = {"l5best": "RNA (l5best: ranknm256-midrank, scale, cos, 50 PCs of 2,000 genes)",
         "logcpm_pca": "RNA (logcpm_pca: logCPM, sqeuc, 30 PCs of 2,000 genes)",
         "cnv": "CNV (infercnvpy, 30 PCs)",
         "l5best_cnv": "RNA + CNV (l5best RNA block + CNV block, equal weight)",
         "logcpm_pca_cnv": "RNA + CNV (logcpm_pca RNA block + CNV block, equal weight)"}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--reps", nargs="+", default=["l5best", "cnv", "l5best_cnv"])
    ap.add_argument("--ncol", type=int, default=4)
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    allm = sorted(p.name for p in a.data.iterdir() if p.is_dir())
    for ds, rep in [(ds, rep) for ds in ("KPTracer", "Quinn2021") for rep in a.reps]:
        mice = [m for m in allm if m.split("_")[0] == ds]
        stem = a.out / f"composite_{ds}_{rep}"
        if stem.with_suffix(".png").exists():
            print(f"{stem}.png exists; not overwritten"); continue
        nrow = int(np.ceil(len(mice) / a.ncol))
        fig, axes = plt.subplots(nrow, a.ncol, figsize=(2.5 * a.ncol, 2.6 * nrow + 1.1), squeeze=False)
        for ax in axes.flat[len(mice):]:
            ax.axis("off")
        for ax, m in zip(axes.flat, mice):
            d = a.data / m
            tables = {cd.name: cd for cd in sorted(d.iterdir()) if (cd / "umap.tsv.gz").exists()}
            first = pd.read_csv(tables[next(iter(tables))] / "umap.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
            pal = P2.palette(first)                     # the same palette as the per-mouse panels
            t = pd.read_csv(d / rep / "umap.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
            colour = np.array([pal.get(c, P2.NOCLADE) for c in t.clade], dtype=object)
            has = (t.clade != "").to_numpy(); prim = (t.side == "primary").to_numpy()
            x, y = t.umap_1.astype(float).to_numpy(), t.umap_2.astype(float).to_numpy()
            order_ = np.random.default_rng(0).permutation(len(t))
            s0 = max(0.3, min(5.0, 3000.0 / max(len(t), 1)))
            ax.scatter(x[~has & prim], y[~has & prim], c=P2.NOCLADE, s=s0, marker="o", lw=0, rasterized=True)
            ax.scatter(x[~has & ~prim], y[~has & ~prim], c=P2.NOCLADE, s=s0 * 1.6, marker="^", lw=0, rasterized=True)
            for mask, mk, k in ((prim, "o", 1.0), (~prim, "^", 1.6)):
                o = order_[(mask & has)[order_]]
                ax.scatter(x[o], y[o], c=list(colour[o]), s=s0 * k, marker=mk, lw=0, rasterized=True)
            ax.set_xticks([]); ax.set_yticks([])
            for k in ("top", "right"):
                ax.spines[k].set_visible(False)
            n_cl = t.loc[has, "clade"].nunique()
            ax.set_title(f"{P2.short(m)}\n{n_cl} clades, {int(prim.sum()):,} / {int((~prim).sum()):,}", fontsize=8)
        fig.legend(handles=[Line2D([], [], marker="o", ls="", color="#222222", ms=5, label="primary"),
                            Line2D([], [], marker="^", ls="", color="#222222", ms=5, label="metastasis"),
                            Line2D([], [], marker="o", ls="", color=P2.NOCLADE, ms=5, label="no clade")],
                   loc="lower center", ncol=3, fontsize=8, frameon=False, bbox_to_anchor=(0.5, 0.0))
        fig.suptitle(f"{'KP-Tracer' if ds == 'KPTracer' else 'Quinn 2021'}, {TITLE[rep]}\n"
                     f"joint UMAP per mouse; colour = CRISPR clade (fixed per mouse); panel title = clades, primary / metastasis cells",
                     fontsize=9)
        H = 2.6 * nrow + 1.1
        fig.subplots_adjust(left=0.02, right=0.98, top=1 - 0.95 / H, bottom=0.4 / H, wspace=0.08, hspace=0.45)
        for ext in ("pdf", "png"):
            fig.savefig(f"{stem}.{ext}", dpi=300)
        plt.close(fig)
        print(f"{stem}.png")


if __name__ == "__main__":
    main()
