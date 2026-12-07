"""Panels of the joint clade UMAP (01_clade_umap.py output), one PDF + PNG per panel.

    python lineage_validation/clade_umap_20261203/02_plot_clade_umap.py --data UMAP_ROOT --out FIGURE_DIR

Per mouse x representation (l5best, logcpm_pca; cnv, l5best_cnv, logcpm_pca_cnv when computed), six panels on the same coordinates:
    side        primary vs metastasis
    site        the tumour / tissue sample
    clade       every cell by CRISPR clade (cells without a clade underneath, light)
    clade_side  clade as colour and primary (circle) / metastasis (triangle) as shape, in one panel
    primary     primary cells by clade; metastasis cells as a light background
    metastasis  metastasis cells by clade; primary cells as a light background
Clade colours are fixed per mouse (the same clade has the same colour in every panel and configuration), ordered by total
size; past 20 clades the rest are drawn together as "other clades". Legend entries give primary / metastasis counts.
Writes FIGURE_DIR/<mouse>__<config>__<panel>.{pdf,png} and index.tsv. Refuses to overwrite.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

MAX_CLADES = 20
SIDE = {"primary": "#3b6fb6", "metastasis": "#c8553d"}
BACK, NOCLADE, OTHER = "#e6e6e6", "#d0d0d0", "#7a7a7a"


def short(mouse: str) -> str:
    d, m = mouse.split("_", 1)
    return f"KP-Tracer {m}" if d == "KPTracer" else f"Quinn {m}"


def palette(t: pd.DataFrame) -> dict:
    sizes = t[t.clade != ""].clade.value_counts()
    t20 = list(plt.get_cmap("tab20").colors)
    cols = t20[:14] + t20[16:] + [plt.get_cmap("tab20b").colors[k] for k in (0, 8)]  # tab20's two greys replaced
    return {c: (cols[i] if i < MAX_CLADES else OTHER) for i, c in enumerate(sizes.index)}


def counts(t: pd.DataFrame) -> pd.DataFrame:
    return t[t.clade != ""].groupby(["clade", "side"]).size().unstack(fill_value=0).reindex(columns=["primary", "metastasis"], fill_value=0)


def scatter(ax, x, y, colour, n_all):
    s = max(0.6, min(8.0, 6000.0 / max(n_all, 1)))
    ax.scatter(x, y, c=colour, s=s, lw=0, rasterized=True)


def frame(ax, title: str):
    ax.set_xticks([]); ax.set_yticks([])
    for k in ("top", "right"):
        ax.spines[k].set_visible(False)
    ax.set_xlabel("UMAP 1", fontsize=7); ax.set_ylabel("UMAP 2", fontsize=7)
    ax.set_title(title, fontsize=8)


def clade_legend(ax, pal: dict, n: pd.DataFrame, extra=()):
    hs, seen_other = [], False
    for c, col in pal.items():
        if col == OTHER:
            seen_other = True; continue
        p, m = n.loc[c] if c in n.index else (0, 0)
        hs.append(Line2D([], [], marker="o", ls="", color=col, ms=4, label=f"{c}  ({p} / {m})"))
    if seen_other:
        rest = [c for c, col in pal.items() if col == OTHER]
        hs.append(Line2D([], [], marker="o", ls="", color=OTHER, ms=4,
                         label=f"other clades x{len(rest)}  ({int(n.loc[rest, 'primary'].sum())} / {int(n.loc[rest, 'metastasis'].sum())})"))
    hs.append(Line2D([], [], marker="o", ls="", color=NOCLADE, ms=4, label="no clade"))
    hs += list(extra)
    ax.legend(handles=hs, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=6, frameon=False,
              title="clade (primary / metastasis)", title_fontsize=6)


def save(fig, out: Path, stem: str, index: list, **info):
    for ext in ("pdf", "png"):
        fig.savefig(out / f"{stem}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    index.append({"file": stem, **info})


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    if (a.out / "index.tsv").exists():
        raise SystemExit(f"{a.out}/index.tsv exists; not overwritten")
    a.out.mkdir(parents=True, exist_ok=True)
    index = []
    for ud in sorted(p for p in a.data.iterdir() if p.is_dir()):
        tables = {cd.name: pd.read_csv(cd / "umap.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
                  for cd in sorted(ud.iterdir()) if (cd / "umap.tsv.gz").exists()}
        if not tables:
            continue
        first = next(iter(tables.values()))
        pal, n = palette(first), counts(first)
        for cname, t in tables.items():
            run = json.loads((ud / cname / "run.json").read_text())
            colour = np.array([pal.get(c, NOCLADE) for c in t.clade], dtype=object)
            has = (t.clade != "").to_numpy(); prim = (t.side == "primary").to_numpy()
            x, y = t["umap_1"].astype(float).to_numpy(), t["umap_2"].astype(float).to_numpy()
            if cname == "cnv":
                head = f"{short(ud.name)}, CNV (infercnvpy, {run['n_pcs']} PCs)"
            elif cname.endswith("_cnv"):
                head = f"{short(ud.name)}, {cname.removesuffix('_cnv')} RNA + CNV (equal weight)"
            else:
                head = f"{short(ud.name)}, {cname} (RNA, {run['n_pcs']} PCs of {run['n_hvg']} genes)"
            info = {"mouse": ud.name, "config": cname, "metric": run["metric"]}
            rng = np.random.default_rng(0); order = rng.permutation(len(t))
            stem = f"{ud.name}__{cname}"

            fig, ax = plt.subplots(figsize=(3.2, 3.0))
            scatter(ax, x[order], y[order], [SIDE[s] for s in t.side.to_numpy()[order]], len(t))
            frame(ax, f"{head}\nprimary {prim.sum()}, metastasis {(~prim).sum()}")
            ax.legend(handles=[Line2D([], [], marker="o", ls="", color=c, ms=4, label=k) for k, c in SIDE.items()],
                      loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=6, frameon=False)
            save(fig, a.out, f"{stem}__side", index, **info, panel="side")

            sites = t.groupby("site").side.agg(["first", "size"]).sort_values(["first", "size"], ascending=[False, False])
            sc = {k: c for k, c in zip(sites.index, list(plt.get_cmap("Dark2").colors) + list(plt.get_cmap("Set1").colors))}
            fig, ax = plt.subplots(figsize=(3.2, 3.0))
            scatter(ax, x[order], y[order], [sc.get(s, OTHER) for s in t.site.to_numpy()[order]], len(t))
            frame(ax, f"{head}\nby site")
            ax.legend(handles=[Line2D([], [], marker="o", ls="", color=sc.get(k, OTHER), ms=4,
                                      label=f"{k} ({r['first']}, {r['size']})") for k, r in sites.iterrows()],
                      loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=6, frameon=False)
            save(fig, a.out, f"{stem}__site", index, **info, panel="site")

            fig, ax = plt.subplots(figsize=(3.2, 3.0))
            scatter(ax, x[~has], y[~has], NOCLADE, len(t))
            o = order[has[order]]
            scatter(ax, x[o], y[o], list(colour[o]), len(t))
            frame(ax, f"{head}\nall cells by clade")
            clade_legend(ax, pal, n)
            save(fig, a.out, f"{stem}__clade", index, **info, panel="clade")

            fig, ax = plt.subplots(figsize=(3.2, 3.0))
            s0 = max(0.6, min(8.0, 6000.0 / max(len(t), 1)))
            ax.scatter(x[~has & prim], y[~has & prim], c=NOCLADE, s=s0, marker="o", lw=0, rasterized=True)
            ax.scatter(x[~has & ~prim], y[~has & ~prim], c=NOCLADE, s=s0 * 1.6, marker="^", lw=0, rasterized=True)
            for mask, mk, k in ((prim, "o", 1.0), (~prim, "^", 1.6)):
                o = order[(mask & has)[order]]
                ax.scatter(x[o], y[o], c=list(colour[o]), s=s0 * k, marker=mk, lw=0, rasterized=True)
            frame(ax, f"{head}\nclade (colour) and primary / metastasis (shape)")
            clade_legend(ax, pal, n, extra=[Line2D([], [], ls="", label=" "),
                                            Line2D([], [], marker="o", ls="", color="#222222", ms=4, label="primary"),
                                            Line2D([], [], marker="^", ls="", color="#222222", ms=4, label="metastasis")])
            save(fig, a.out, f"{stem}__clade_side", index, **info, panel="clade_side")

            for side, mask in (("primary", prim), ("metastasis", ~prim)):
                fig, ax = plt.subplots(figsize=(3.2, 3.0))
                scatter(ax, x[~mask], y[~mask], BACK, len(t))
                scatter(ax, x[mask & ~has], y[mask & ~has], NOCLADE, len(t))
                o = order[(mask & has)[order]]
                scatter(ax, x[o], y[o], list(colour[o]), len(t))
                frame(ax, f"{head}\n{side} cells by clade (other side light)")
                clade_legend(ax, pal, n)
                save(fig, a.out, f"{stem}__{side}", index, **info, panel=side)
        print(ud.name, flush=True)
    pd.DataFrame(index).to_csv(a.out / "index.tsv", sep="\t", index=False)
    print(f"{len(index)} panels -> {a.out}")


if __name__ == "__main__":
    main()
