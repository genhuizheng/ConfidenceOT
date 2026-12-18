"""Standard biological figure framework, ConfidenceOT-UOT only (user 2026-12-01). Shared panel builders.

Inputs per application: results/app_bio_20261201/analysis/framework/<app>/ (20_framework_export.py, TACC) and the local GSEA
of its DEG tables (fw_gsea.py). Output: report_20261201_bio/framework/<app>/ main_figure.{png,pdf,svg}, panels/, source_data/,
captions.md, biological_interpretation.md, analysis_manifest.json, supplementary_qc.{png,pdf,svg}.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd

from common import REPO, fs, gl, sch_frame

FW = REPO / "results/app_bio_20261201/analysis/framework"
OUTROOT = Path(__file__).resolve().parent / "framework"
REJ, RET = fs.REJECT, fs.RETAIN
PAL = ["#5B8DB8", "#D08770", "#7FB07F", "#B07AA1", "#C9A54B", "#7A9E9F", "#6C6FA8", "#8F8F5A", "#E39A86", "#9DBBD6", "#A3C28A", "#D4B9DA"]
GREY = "#D3D6D9"
KFS = 5.0  # key text (type floor)


def dot_handle(label, color, marker="o", ms=3.4, mec=None):
    from matplotlib.lines import Line2D
    return Line2D([], [], ls="", marker=marker, ms=ms, color=color, mec=mec or color, mew=0.6, label=label)


def key(sh, x, y, w, h, handles, ncol=1, **kw):
    """Frameless category key in its own axis (x, y = lower-left, inches); entries fill from the top-left."""
    a = sh.ax(x, y, w, h); a.set_axis_off()
    kw = {"frameon": False, "fontsize": KFS, "handletextpad": 0.25, "columnspacing": 0.8, "labelspacing": 0.35,
          "borderaxespad": 0, "handlelength": 1.0, **kw}
    a.legend(handles=handles, ncol=ncol, loc="upper left", **kw)
    return a


def hbar(sh, x, y, w, cmap, vmin, vmax, label, ticks, ticklabels, h=0.045):
    """Horizontal colourbar key with its quantity on top; clipped ends are labelled with <= / >= by the caller."""
    cax = sh.ax(x, y, w, h)
    cax.imshow(np.linspace(vmin, vmax, 100)[None, :], aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax, extent=(vmin, vmax, 0, 1))
    cax.set_yticks([]); cax.set_xticks(ticks); cax.set_xticklabels(ticklabels)
    cax.tick_params(length=1.0, labelsize=KFS, pad=0.8)
    for s_ in cax.spines.values():
        s_.set_linewidth(0.3)
    if label:
        cax.set_title(label, fontsize=KFS, pad=1.2, color=fs.INK, loc="left")
    return cax


def key_rows(n, ncol):
    return int(np.ceil(n / ncol)) if n else 0


def tsv(p, **kw):
    return pd.read_csv(p, sep="\t", **kw)


class App:
    def __init__(self, name, primary, states=None, max_states=10, cond_order=None, cond_label="condition", state_label="state"):
        self.name, self.primary = name, primary
        d = FW / name
        self.cells = tsv(d / "cells.tsv.gz", dtype={"cell": str, "condition": str, "state": str}); self.cells["condition"] = self.cells.condition.fillna("NULL")
        self.emb = tsv(d / "embedding.tsv.gz", index_col=0); self.emb.index = self.emb.index.astype(str)
        self.trans = tsv(d / "transitions.tsv", dtype={"source_state": str, "target_state": str}); self.rej = tsv(d / "rejection_by_state.tsv", dtype={"state": str})
        self.links = tsv(d / "links.tsv.gz", dtype={"source_cell": str, "target_cell": str, "source_state": str, "target_state": str})
        self.delta = tsv(d / "ot_weighted_delta.tsv.gz", dtype={"cell": str, "state": str}); self.cov = tsv(d / "coverage.tsv")
        self.degi = tsv(d / "deg_index.tsv"); self.dir = d
        gp = d / "gsea_hallmark.tsv"
        self.gsea = tsv(gp) if gp.exists() else pd.DataFrame()
        pc = self.cells[self.cells.job == primary]
        cnt = pc.state.value_counts()
        self.states = states or list(cnt.index[:max_states])
        self.scol = {s: PAL[k % len(PAL)] for k, s in enumerate(self.states)}
        self.cond_order = cond_order or list(pd.unique(self.cells.condition))
        self.cond_label, self.state_label = cond_label, state_label
        self.ccol = {c: PAL[(k * 3 + 1) % len(PAL)] for k, c in enumerate(self.cond_order)}
        self.out = OUTROOT / name; self.out.mkdir(parents=True, exist_ok=True)
        (self.out / "source_data").mkdir(exist_ok=True); (self.out / "panels").mkdir(exist_ok=True)
        self.tables = {}

    def scolor(self, s):
        return self.scol.get(s, GREY)

    def short(self, s, n=16):
        s = str(s).replace("Fibroblasts ", "fib. ").replace("Endocardium ", "endoc. ").replace("Epicardium ", "epic. ").replace("Cardiomyocytes ", "CM ")
        return s if len(s) <= n else s[: n - 1] + "."

    def keylabel(self, s, n=19):
        """Key text: whole words, abbreviated, never cut mid-word unless still too long."""
        s = str(s)
        for a, b in (("Fibroblasts ", "fib. "), ("Endocardium ", "endoc. "), ("Epicardium ", "epic. "), ("Cardiomyocytes ", "CM "),
                     ("(Ventricle)", "(vent.)"), ("(Atrium)", "(atr.)"), ("proliferating", "prolif."), ("Monocytes", "mono."),
                     ("Smooth muscle cells", "smooth muscle"), ("Perivascular cells", "perivascular"), ("Valve fibroblasts", "valve fib."),
                     ("Dendritic cells", "dendritic"), ("Undifferentiated", "undiff."), ("Megakaryocytes", "megakaryocytes")):
            s = s.replace(a, b)
        return s if len(s) <= n else s[: n - 1] + "."

    def save_table(self, key, t):
        self.tables[key] = t
        t.to_csv(self.out / "source_data" / f"{key}.tsv", sep="\t", index=False)


# ------------------------------------------------------------------------------------------------------------- panels
def design(sh, app, box, lines, title="Design (schematic)"):
    x0, y0, x1, y1 = box
    sh.panel("a", x0, y0, x1, y1, title)
    ax = sh.ax(x0 + 0.05, y0 + 0.05, x1 - x0 - 0.1, y1 - y0 - 0.35); ax.set_xlim(0, 1); ax.set_ylim(0, 1); fs.blank(ax); sch_frame(ax)
    n = len(lines)
    for k, (txt, col) in enumerate(lines):
        ax.text(0.5, 0.92 - k * (0.84 / max(n - 1, 1)), txt, ha="center", va="center", fontsize=fs.FS_SMALL, color=col or fs.INK)


def umap_views(sh, app, box, jobs=None, letter="b", title=None):
    """Three aligned views on one fixed embedding: state, condition, ConfidenceOT-UOT retained / rejected (primary unit).
    Each view's key sits under it. The state key also serves d (directly below) and the arrows of c; the gate key also
    serves e (directly below)."""
    x0, y0, x1, y1 = box
    sh.panel(letter, x0, y0, x1, y1, title or "Joint UMAP, one fixed embedding: state | condition | CoT-UOT gate")
    E = app.emb
    c = app.cells.drop_duplicates("cell").set_index("cell")
    pc = app.cells[app.cells.job == (jobs or app.primary)]
    w = (x1 - x0 - 0.15) / 3 - 0.08
    cc = c.reindex(E.index)
    has_other = bool((~c.state.isin(app.states)).any())
    st_h = [dot_handle(app.keylabel(s), app.scolor(s)) for s in app.states[:12]] + ([dot_handle("other", GREY)] if has_other else [])
    co_h = [dot_handle(app.keylabel(v), app.ccol.get(v, GREY)) for v in app.cond_order[:12]]
    ga_h = [dot_handle("retained", RET), dot_handle("rejected", REJ), dot_handle("source", "white", "o", mec=fs.INK),
            dot_handle("target", "white", "^", mec=fs.INK)]
    nc = lambda hs: 2
    rows = max(key_rows(len(st_h), nc(st_h)), key_rows(len(co_h), nc(co_h)), 2 + 2)
    kh = 0.04 + 0.085 * rows
    for k, view in enumerate(("state", "condition", "gate")):
        xa = x0 + 0.08 + k * (w + 0.08)
        ax = sh.ax(xa, y0 + kh + 0.04, w, y1 - y0 - kh - 0.42); ax.set_xticks([]); ax.set_yticks([])
        for s_ in ("top", "right", "left", "bottom"):
            ax.spines[s_].set_visible(False)
        ax.scatter(E.umap1, E.umap2, s=0.6, color="#EEEEEE", lw=0, rasterized=True)
        if view == "state":
            ax.scatter(E.umap1, E.umap2, s=0.8, c=[app.scolor(s) for s in cc.state], lw=0, rasterized=True)
            key(sh, xa, y0 + 0.02, w, kh, st_h, ncol=nc(st_h))
            ax.set_title(app.state_label, fontsize=fs.FS_SMALL)
        elif view == "condition":
            ax.scatter(E.umap1, E.umap2, s=0.8, c=[app.ccol.get(v, GREY) for v in cc.condition], lw=0, rasterized=True)
            key(sh, xa, y0 + 0.02, w, kh, co_h, ncol=nc(co_h))
            ax.set_title(app.cond_label, fontsize=fs.FS_SMALL)
        else:
            for side, mk in (("source", "o"), ("target", "^")):
                p = pc[pc.side == side]
                ax.scatter(p.umap1, p.umap2, s=1.0, c=np.where(p.cot_retained, RET, REJ), marker=mk, lw=0, rasterized=True)
            key(sh, xa, y0 + 0.02, w * 0.42, kh, ga_h, ncol=1)
            for j, side in enumerate(("source", "target")):
                p = pc[pc.side == side]
                sh.text(xa + w * 0.44, y0 + kh - 0.02 - j * 0.17, f"{side}: {int(p.cot_retained.sum())} retained /\n"
                        f"{int((~p.cot_retained).sum())} rejected ({(~p.cot_retained).mean():.0%})", fontsize=KFS, va="top", color=fs.INK)
            ax.set_title(f"CoT-UOT gate, {app.primary}", fontsize=fs.FS_SMALL)
    app.save_table("b_umap_cells", cc.reset_index().assign(umap1=E.umap1.to_numpy(), umap2=E.umap2.to_numpy()))


def links_panel(sh, app, box, job=None, letter="c", n_top=150, n_flow=8):
    x0, y0, x1, y1 = box
    job = job or app.primary
    sh.panel(letter, x0, y0, x1, y1, "CoT-UOT links and state flows")
    ax = sh.ax(x0 + 0.08, y0 + 0.44, x1 - x0 - 0.16, y1 - y0 - 0.76); ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)
    E = app.emb; pc = app.cells[app.cells.job == job]
    ax.scatter(E.umap1, E.umap2, s=0.5, color="#EEEEEE", lw=0, rasterized=True)
    s = pc[pc.side == "source"].set_index("cell"); t = pc[pc.side == "target"].set_index("cell")
    ax.scatter(s.umap1, s.umap2, s=0.8, color=fs.SRC, alpha=0.35, lw=0, rasterized=True)
    ax.scatter(t.umap1, t.umap2, s=0.8, color=fs.TGT, alpha=0.35, lw=0, rasterized=True)
    L = app.links[(app.links.job == job) & (app.links.method == "ConfidenceOT-UOT")].head(n_top)
    wmax = L.weight.max() if len(L) else 1
    for _, r in L.iterrows():
        if r.source_cell in s.index and r.target_cell in t.index:
            a, b = s.loc[r.source_cell], t.loc[r.target_cell]
            ax.plot([a.umap1, b.umap1], [a.umap2, b.umap2], color=fs.INK, lw=0.25, alpha=0.15 + 0.6 * r.weight / wmax)
    tr = app.trans[(app.trans.job == job) & (app.trans.method == "ConfidenceOT-UOT")].sort_values("mass_ab", ascending=False).head(n_flow)
    cs = s.groupby("state")[["umap1", "umap2"]].median(); ct = t.groupby("state")[["umap1", "umap2"]].median()
    mmax = tr.mass_ab.max() if len(tr) else 1
    from matplotlib.patches import FancyArrowPatch
    for _, r in tr.iterrows():
        if r.source_state in cs.index and r.target_state in ct.index:
            a, b = cs.loc[r.source_state], ct.loc[r.target_state]
            ax.add_patch(FancyArrowPatch((a.umap1, a.umap2), (b.umap1, b.umap2), arrowstyle="-|>", mutation_scale=5,
                                         lw=0.4 + 2.0 * r.mass_ab / mmax, color=app.scolor(r.source_state), alpha=0.9,
                                         connectionstyle="arc3,rad=0.2", zorder=4))
    share = L.share_of_transported_mass.sum()
    from matplotlib.lines import Line2D
    key(sh, x0 + 0.08, y0 + 0.30, x1 - x0 - 0.10, 0.10, [dot_handle("source cells", fs.SRC), dot_handle("target cells", fs.TGT)], ncol=2)
    key(sh, x0 + 0.08, y0 + 0.02, x1 - x0 - 0.10, 0.27,
        [Line2D([], [], color=fs.INK, lw=0.5, alpha=0.6, label=f"{n_top} largest couplings ({share:.1%} of mass)"),
         Line2D([], [], color=fs.RULE, lw=1.6, label=f"{n_flow} largest state flows\n(colour: source state as in b; width: mass)")], ncol=1, labelspacing=0.3)
    app.save_table("c_links", L); app.save_table("c_state_flows", tr)


def composition(sh, app, box, letter="d", rep_col=None, title="Composition by condition"):
    x0, y0, x1, y1 = box
    sh.panel(letter, x0, y0, x1, y1, title)
    ax = sh.ax(x0 + 0.45, y0 + 0.50, x1 - x0 - 0.65, y1 - y0 - 0.85); fs.tidy(ax)
    c = app.cells.drop_duplicates("cell")
    c = c.assign(st=c.state.where(c.state.isin(app.states), "other"))
    tab = c.groupby(["condition", "st"]).size().unstack(fill_value=0).reindex(app.cond_order).dropna(how="all")
    frac = tab.div(tab.sum(1), axis=0)
    left = np.zeros(len(frac))
    for s in app.states + (["other"] if "other" in frac else []):
        if s not in frac:
            continue
        ax.bar(range(len(frac)), frac[s], 0.75, bottom=left, color=app.scolor(s) if s != "other" else GREY, edgecolor="white", lw=0.3)
        left += frac[s].to_numpy()
    ax.set_xticks(range(len(frac))); ax.set_xticklabels([str(v)[:10] for v in frac.index], rotation=60, ha="right", fontsize=5.0)
    ax.set_ylabel("share of cells"); ax.set_ylim(0, 1)
    for k, n in enumerate(tab.sum(1)):
        ax.text(k, 1.01, f"{int(n)}", ha="center", fontsize=4.6, rotation=90, va="bottom")
    app.save_table("d1_composition", frac.reset_index())


def retain_reject(sh, app, box, job=None, letter="e", title="Retained / rejected cells per state (colours as in b)"):
    x0, y0, x1, y1 = box
    job = job or app.primary
    sh.panel(letter, x0, y0, x1, y1, title)
    r = app.rej[app.rej.job == job]
    w = (x1 - x0 - 0.9) / 2
    out = []
    sh.text(x0 + 0.22, y1 - 0.19, "bar labels: % rejected in the state; E = P(rejected | state) / P(rejected)", fontsize=KFS, va="top", color=fs.INK)
    for k, side in enumerate(("source", "target")):
        ax = sh.ax(x0 + 0.75 + k * (w + 0.12), y0 + 0.40, w, y1 - y0 - 0.88); fs.tidy(ax)
        rr = r[r.side == side].set_index("state").reindex([s for s in app.states if s in set(r[r.side == side].state)])
        y = np.arange(len(rr))
        ax.barh(y, rr.retained, 0.7, color=RET); ax.barh(y, rr.rejected, 0.7, left=rr.retained, color=REJ)
        for yi, (_, q) in zip(y, rr.iterrows()):
            ax.text(q.cells * 1.02, yi, f"{q.rejected_fraction:.0%}  E={q.E_k:.1f}", va="center", fontsize=4.6)
        ax.set_yticks(y); ax.set_yticklabels([app.short(s) for s in rr.index] if k == 0 else [], fontsize=5.0); ax.invert_yaxis()
        ax.set_xlabel("cells"); ax.set_title(f"{side} (all {(~app.cells[(app.cells.job == job) & (app.cells.side == side)].cot_retained).mean():.0%} rejected)", fontsize=fs.FS_SMALL)
        ax.set_xlim(0, rr.cells.max() * 1.55 if len(rr) else 1)
        out.append(rr.reset_index().assign(side=side))
    app.save_table("e_retain_reject", pd.concat(out))


def transition_heatmap(sh, app, box, job=None, letter="f", title=None):
    x0, y0, x1, y1 = box
    job = job or app.primary
    sh.panel(letter, x0, y0, x1, y1, title or "State transitions T_ab (rows: source state, retained / cells)")
    tr = app.trans[(app.trans.job == job) & (app.trans.method == "ConfidenceOT-UOT")]
    srcs = [s for s in app.states if s in set(tr.source_state)]; tgts = [s for s in app.states if s in set(tr.target_state)]
    M = tr.pivot_table(index="source_state", columns="target_state", values="T_ab").reindex(index=srcs, columns=tgts)
    ax = sh.ax(x0 + 0.85, y0 + 0.75, x1 - x0 - 1.35, y1 - y0 - 1.10)
    im = ax.imshow(M.to_numpy(float), cmap="Greys", vmin=0, vmax=1, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.iat[i, j]
            if np.isfinite(v) and v >= 0.15:
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=4.4, color="white" if v > 0.55 else fs.INK)
    cov = tr.drop_duplicates("source_state").set_index("source_state").reindex(srcs)
    ax.set_yticks(range(len(srcs))); ax.set_yticklabels([f"{app.short(s, 13)} ({int(q.source_state_retained)}/{int(q.source_state_cells)})" for s, q in cov.iterrows()], fontsize=4.8)
    ax.set_xticks(range(len(tgts))); ax.set_xticklabels([app.short(s, 13) for s in tgts], rotation=60, ha="right", fontsize=4.8)
    ax.set_xlabel("target state")
    cax = sh.ax(x1 - 0.42, y0 + 1.2, 0.05, 0.6); cb = sh.fig.colorbar(im, cax=cax); cb.set_ticks([0, 0.5, 1]); cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=4.8); cb.set_label("share of the source state's\noutgoing mass", fontsize=4.8)
    app.save_table("f_transitions", tr)


def markers(sh, app, box, genes, letter="g", job=None, feature_genes=None, score=None, title="Marker genes and feature UMAPs"):
    x0, y0, x1, y1 = box
    job = job or app.primary
    sh.panel(letter, x0, y0, x1, y1, title)
    pc = app.cells[app.cells.job == job]
    groups = [(s, side) for side in ("source", "target") for s in app.states if ((pc.side == side) & (pc.state == s)).sum() >= 5]
    groups = groups[:14]
    ax = sh.ax(x0 + 0.62, y0 + 0.75, 1.40, y1 - y0 - 1.05)
    vmax = float(np.nanmax([pc[(pc.side == sd) & (pc.state == s)][f"gene_{g}"].mean() for g in genes if f"gene_{g}" in pc for s, sd in groups]) or 1)
    rows = []
    for i, g in enumerate(genes):
        if f"gene_{g}" not in pc:
            continue
        for j, (s, side) in enumerate(groups):
            v = pc[(pc.side == side) & (pc.state == s)][f"gene_{g}"]
            ax.scatter(j, i, s=1 + 20 * (v > 0).mean(), c=[[v.mean()]], cmap="Reds", vmin=0, vmax=vmax, lw=0.15, edgecolors=fs.INK)
            rows.append({"gene": g, "state": s, "side": side, "mean_log1p": v.mean(), "detected": (v > 0).mean(), "cells": len(v)})
    ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, style="italic", fontsize=4.8)
    ax.set_xticks(range(len(groups))); ax.set_xticklabels([f"{app.short(s, 11)} {'S' if side == 'source' else 'T'}" for s, side in groups], rotation=70, ha="right", fontsize=4.6)
    ax.set_ylim(len(genes) - 0.5, -0.5); ax.set_xlim(-0.6, len(groups) - 0.4)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    app.save_table("g_markers", pd.DataFrame(rows))
    # dot-plot key, in the column between the dot plot and the feature UMAPs
    kx = x0 + 2.10
    cax = sh.ax(kx + 0.02, y0 + 1.18, 0.05, 0.58)
    cax.imshow(np.linspace(vmax, 0, 100)[:, None], aspect="auto", cmap="Reds", vmin=0, vmax=vmax, extent=(0, 1, 0, vmax))
    cax.set_xticks([]); cax.yaxis.tick_right(); cax.set_yticks([0, vmax]); cax.set_yticklabels(["0", f"{vmax:.1f}"])
    cax.tick_params(length=1.0, labelsize=KFS, pad=0.8)
    for s_ in cax.spines.values():
        s_.set_linewidth(0.3)
    sh.text(kx - 0.02, y0 + 1.82, "mean\nlog1p\nexpr.", fontsize=KFS, va="bottom", color=fs.INK, linespacing=1.0)
    sz = sh.ax(kx, y0 + 0.25, 0.34, 0.62); sz.set_axis_off(); sz.set_xlim(0, 1); sz.set_ylim(0, 3.6)
    for k, d in enumerate((1.0, 0.5, 0.25)):
        sz.scatter(0.18, 0.5 + k * 0.95, s=1 + 20 * d, c="white", edgecolors=fs.INK, linewidths=0.3)
        sz.text(0.42, 0.5 + k * 0.95, f"{int(d * 100)}%", va="center", fontsize=KFS, color=fs.INK)
    sh.text(kx - 0.02, y0 + 0.90, "cells\ndetected", fontsize=KFS, va="bottom", color=fs.INK, linespacing=1.0)
    feats = (feature_genes or genes[:3])[:3] + ([score] if score else [])
    E = app.emb; c = app.cells.drop_duplicates("cell").set_index("cell").reindex(E.index)
    for k, f in enumerate(feats):
        col = f if f.startswith("score_") else f"gene_{f}"
        yr = y0 + 0.20 + (1 - k // 2) * (y1 - y0 - 0.40) / 2
        a2 = sh.ax(x0 + 2.58 + (k % 2) * 0.86, yr + 0.13, 0.80, (y1 - y0 - 0.55) / 2 - 0.26)
        a2.set_xticks([]); a2.set_yticks([])
        for s_ in a2.spines.values():
            s_.set_visible(False)
        v = c[col].to_numpy(float) if col in c else np.full(len(E), np.nan)
        o = np.argsort(np.nan_to_num(v, nan=-1))
        cm = "Reds" if not f.startswith("score_") else "viridis"
        fin = v[np.isfinite(v)]
        lo, hi = (0.0, float(np.percentile(fin, 99))) if not f.startswith("score_") else tuple(np.percentile(fin, [1, 99]).astype(float))
        hi = hi if hi > lo else lo + 1e-6
        a2.scatter(E.umap1.to_numpy()[o], E.umap2.to_numpy()[o], s=0.5, c=v[o], cmap=cm, vmin=lo, vmax=hi, lw=0, rasterized=True)
        hbar(sh, x0 + 2.66 + (k % 2) * 0.86, yr + 0.06, 0.62, cm, lo, hi, None, [lo, hi],
             [("0" if lo == 0 else f"≤{lo:.2f}"), (f"≥{hi:.1f}" if not f.startswith("score_") else f"≥{hi:.2f}")], h=0.03)
        a2.set_title(f.replace("score_", "").replace("_", " ").lower()[:24] if f.startswith("score_") else f, fontsize=4.9, style="normal" if f.startswith("score_") else "italic")


def volcano(sh, app, box, job=None, side="target", within="all", letter="h", label_n=8, title=None):
    x0, y0, x1, y1 = box
    job = job or app.primary
    f = app.dir / f"deg_{job}_{side}_{within}.tsv.gz"
    sh.panel(letter, x0, y0, x1, y1, title or f"DEG, rejected vs retained ({side})")
    ax = sh.ax(x0 + 0.45, y0 + 0.40, x1 - x0 - 0.65, y1 - y0 - 0.75); fs.tidy(ax)
    if not f.exists():
        ax.text(0.5, 0.5, "not enough cells for this contrast", transform=ax.transAxes, ha="center", fontsize=fs.FS_SMALL); return
    d = tsv(f); d = d[np.isfinite(d.log2fc)]
    y = -np.log10(np.maximum(d.padj, 1e-300)); x = d.log2fc.clip(-6, 6)
    sig = d.padj < 0.05
    ax.scatter(x[~sig], y[~sig], s=1.5, color=fs.NEUTRAL, lw=0, rasterized=True)
    ax.scatter(x[sig & (d.log2fc > 0)], y[sig & (d.log2fc > 0)], s=2, color=REJ, lw=0, rasterized=True)
    ax.scatter(x[sig & (d.log2fc < 0)], y[sig & (d.log2fc < 0)], s=2, color=RET, lw=0, rasterized=True)
    top = pd.concat([d[sig].sort_values("statistic").head(label_n // 2), d[sig].sort_values("statistic").tail(label_n // 2)])
    ymax = float(y.max()) if len(y) else 1.0
    ax.set_ylim(0, ymax * 1.75)  # empty top band holds the key, so the key never sits on points or gene labels
    placed = []  # greedy vertical repel: a label moves down until it clears every label already placed near its x
    for _, r in top.sort_values("padj").iterrows():
        lx = max(min(r.log2fc, 6), -6); ly = -np.log10(max(r.padj, 1e-300))
        while any(abs(lx - px) < 1.6 and abs(ly - py) < ymax * 0.07 for px, py in placed):
            ly -= ymax * 0.07
        placed.append((lx, ly))
        ax.text(lx, ly, r.gene, fontsize=4.6, style="italic")
    ax.set_xlabel("log2 fold change (rejected / retained)"); ax.set_ylabel("-log10 adjusted P")
    n = d.iloc[0]
    ax.text(0.02, 0.98, f"{int(n.n_rejected)} rejected vs {int(n.n_retained)} retained", transform=ax.transAxes, va="top", fontsize=KFS)
    ax.legend(handles=[dot_handle(f"higher in rejected ({int((sig & (d.log2fc > 0)).sum())})", REJ, ms=2.6),
                       dot_handle(f"higher in retained ({int((sig & (d.log2fc < 0)).sum())})", RET, ms=2.6),
                       dot_handle("FDR >= 0.05", fs.NEUTRAL, ms=2.6)],
              loc="upper left", bbox_to_anchor=(0.0, 0.90), frameon=False, fontsize=KFS, handletextpad=0.2, labelspacing=0.25,
              borderaxespad=0, handlelength=0.8, title="FDR < 0.05:", title_fontsize=KFS, alignment="left")
    app.save_table(f"h_deg_{side}_{within}", d.sort_values("padj").head(200))


def gsea_dot_size(fdr):
    return 4 + 28 * min(-np.log10(max(fdr, 1e-3)), 3) / 3


def gsea_legend(sh, x, y):
    """Key for gsea_dots, in the free corner below the set names (x, y = its lower-left corner, inches; 1.20 x 0.64 in)."""
    cax = sh.ax(x + 0.05, y + 0.52, 0.60, 0.045)
    cax.imshow(np.linspace(-3, 3, 100)[None, :], aspect="auto", cmap="RdBu_r", vmin=-3, vmax=3, extent=(-3, 3, 0, 1))
    cax.set_yticks([]); cax.set_xticks([-3, 0, 3]); cax.set_xticklabels(["≤−3", "0", "≥3"])
    cax.tick_params(length=1.0, labelsize=KFS, pad=0.8)
    for s_ in cax.spines.values():
        s_.set_linewidth(0.3)
    cax.set_title("NES (red: higher in rejected)", fontsize=KFS, pad=1.2, color=fs.INK, loc="left")
    kax = sh.ax(x, y, 1.20, 0.30); kax.set_axis_off(); kax.set_xlim(0, 4.8); kax.set_ylim(0, 1)
    kax.text(0.05, 0.98, "FDR (dot size)", ha="left", va="center", fontsize=KFS, color=fs.INK)
    for k, (fdr, lab) in enumerate([(0.1, "0.1"), (0.01, "0.01"), (0.001, "≤0.001")]):
        kax.scatter(0.25 + 0.75 * k, 0.52, s=gsea_dot_size(fdr), c="white", edgecolors=fs.INK, linewidths=0.3)
        kax.text(0.25 + 0.75 * k, 0.08, lab, ha="center", va="bottom", fontsize=KFS, color=fs.INK)
    kax.scatter(2.55, 0.52, s=gsea_dot_size(0.01), c="#B0B5B9", edgecolors=fs.INK, linewidths=0.6)
    kax.text(2.75, 0.52, "ring:\nFDR < 0.05", ha="left", va="center", fontsize=KFS, color=fs.INK, linespacing=1.0)


def gsea_dots(sh, app, box, sets, contrasts, letter="i", title="Hallmark GSEA, rejected vs retained"):
    """contrasts: list of (job, side, within, label)."""
    x0, y0, x1, y1 = box
    sh.panel(letter, x0, y0, x1, y1, title)
    g = app.gsea
    ax = sh.ax(x0 + 1.35, y0 + 0.70, x1 - x0 - 1.55, y1 - y0 - 1.00)
    rows = []
    for j, (job, side, within, lab) in enumerate(contrasts):
        h = g[(g.job == job) & (g.side == side) & (g.within == within)].set_index("Term") if len(g) else pd.DataFrame()
        for i, s in enumerate(sets):
            t = f"HALLMARK_{s}"
            if t in h.index:
                nes, fdr = float(h.at[t, "NES"]), float(h.at[t, "fdr"])
                ax.scatter(j, i, s=gsea_dot_size(fdr), c=[[nes]], cmap="RdBu_r", vmin=-3, vmax=3,
                           lw=0.6 if fdr < 0.05 else 0, edgecolors=fs.INK)
                rows.append({"job": job, "side": side, "within": within, "set": t, "NES": nes, "fdr": fdr})
    ax.set_yticks(range(len(sets))); ax.set_yticklabels([s.replace("_", " ").lower()[:28] for s in sets], fontsize=4.8)
    ax.set_xticks(range(len(contrasts))); ax.set_xticklabels([c[3] for c in contrasts], rotation=60, ha="right", fontsize=4.8)
    ax.set_xlim(-0.6, len(contrasts) - 0.4); ax.set_ylim(len(sets) - 0.5, -0.5)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    gsea_legend(sh, x0 + 0.06, y0 + 0.04)
    app.save_table("i_gsea_selected", pd.DataFrame(rows))
    if len(g):
        app.save_table("i_gsea_all_sets", g)


def delta_panel(sh, app, box, progs, job=None, letter="j", title="OT-weighted programme change"):
    x0, y0, x1, y1 = box
    job = job or app.primary
    sh.panel(letter, x0, y0, x1, y1, title)
    d = app.delta[(app.delta.job == job) & (app.delta.method == "ConfidenceOT-UOT") & app.delta.eligible]
    w = (x1 - x0 - 0.5) / len(progs)
    out = []
    for k, pg in enumerate(progs):
        ax = sh.ax(x0 + 0.45 + k * w, y0 + 0.70, w - 0.40, y1 - y0 - 1.05); fs.tidy(ax)
        dd = d[d.programme == pg]
        sts = [s for s in app.states if (dd.state == s).sum() >= 20][:8]
        for i, s in enumerate(sts):
            v = dd[dd.state == s].delta.to_numpy()
            q = np.percentile(v, [10, 25, 50, 75, 90])
            ax.plot([i, i], [q[0], q[4]], color=app.scolor(s), lw=0.6); ax.plot([i, i], [q[1], q[3]], color=app.scolor(s), lw=2.2)
            ax.scatter(i, q[2], s=6, color=fs.INK, zorder=3)
            out.append({"programme": pg, "state": s, "n": len(v), "median": q[2], "q25": q[1], "q75": q[3]})
        ax.axhline(0, **fs.REF_KW)
        ax.set_xticks(range(len(sts))); ax.set_xticklabels([app.short(s, 9) for s in sts], rotation=70, ha="right", fontsize=4.6)
        ax.set_title(pg.replace("_", " ").lower()[:22], fontsize=4.9)
        if k == 0:
            ax.set_ylabel("Δ score (matched target - source)")
    n_el = d.cell.nunique(); n_all = app.delta[(app.delta.job == job) & (app.delta.method == "ConfidenceOT-UOT")].cell.nunique()
    sh.text(x0 + 0.45, y0 + 0.13, "● median; thick bar 25-75%, thin bar 10-90% of cells", fontsize=KFS, color=fs.INK)
    sh.text(x0 + 0.45, y0 + 0.02, f"colour: state (b); eligible source cells: {n_el} / {n_all}", fontsize=KFS, color=fs.INK)
    app.save_table("j_ot_weighted_delta", pd.DataFrame(out))


def finish(sh, app, caption, interpretation, manifest):
    sh.save(app.out)  # Sheet named "main_figure": writes <app>/main_figure/..., moved up below
    src = app.out / "main_figure"
    for f in src.iterdir():
        dest = app.out / ("panels" if "_panel_" in f.name else "") / f.name.replace("main_figure_panel_", "panel_")
        dest.parent.mkdir(exist_ok=True)
        shutil.move(str(f), str(dest))
    src.rmdir()
    (app.out / "captions.md").write_text(caption.strip() + "\n", encoding="utf-8")
    (app.out / "biological_interpretation.md").write_text(interpretation.strip() + "\n", encoding="utf-8")
    man = {"app": app.name, "primary_unit": app.primary, "method": "ConfidenceOT-UOT only (user 2026-12-01)",
           "ot_preprocessing": "ranknm256-midrank|none|scale|cos|pca50 (production); couplings from the saved fits, no refit",
           "embedding": json.loads((app.dir / "manifest.json").read_text()).get("embedding"),
           "source_tables": sorted(app.tables), **manifest}
    (app.out / "analysis_manifest.json").write_text(json.dumps(man, indent=1, default=str), encoding="utf-8")


def qc_figure(app, job=None):
    """Supplementary QC: depth, detected genes, mitochondrial and ribosomal fraction, retained vs rejected, per side."""
    job = job or app.primary
    sh = fs.Sheet(7.20, 2.20, "supplementary_qc")
    pc = app.cells[app.cells.job == job]
    rows = []
    for k, col in enumerate(("total_counts", "detected_genes", "mito_fraction", "ribo_fraction")):
        ax = sh.ax(0.55 + k * 1.70, 0.45, 1.30, 1.40); fs.tidy(ax)
        for i, side in enumerate(("source", "target")):
            for j, ret in enumerate((True, False)):
                v = pc[(pc.side == side) & (pc.cot_retained == ret)][col].dropna().to_numpy()
                if not len(v):
                    continue
                q = np.percentile(v, [10, 25, 50, 75, 90]); x = i * 2.6 + j
                ax.plot([x, x], [q[0], q[4]], color=RET if ret else REJ, lw=0.6); ax.plot([x, x], [q[1], q[3]], color=RET if ret else REJ, lw=3)
                ax.scatter(x, q[2], s=5, color=fs.INK, zorder=3)
                rows.append({"metric": col, "side": side, "retained": ret, "n": len(v), "median": q[2], "q25": q[1], "q75": q[3]})
        ax.set_xticks([0.5, 3.1]); ax.set_xticklabels(["source", "target"]); ax.set_title(col.replace("_", " "), fontsize=fs.FS_SMALL)
        if col == "total_counts":
            ax.set_yscale("log")
    sh.text(0.55, 2.05, f"QC of retained (green) vs rejected (red) cells, {job}", fontsize=fs.FS_ANNOT)
    sh.save(app.out)
    d = app.out / "supplementary_qc"
    for f in d.iterdir():
        shutil.move(str(f), str(app.out / ("panels" if "_panel_" in f.name else "") / f.name))
    d.rmdir()
    app.save_table("supp_qc", pd.DataFrame(rows))
