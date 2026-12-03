"""ConfidenceOT (M4-E) clade-to-clade flow, one figure per unit and arm (user 2026-12-02: every KP mouse and Quinn, like
the RNA-OT vs CRISPR-OT flow of 92_flow_figure.py, but ConfidenceOT only; the question is whether the retained source
and target cells are matched within the same clade; then RNA + CNV drawn the same way for comparison).

    python lineage_validation/rna_cnv_clade_20261123/20_cot_clade_flow.py [--arm rna=ROWS --arm infercnvpy=ROWS ...]
        [--tag l5best] [--out DIR] [--check .../score_tools_20261201/units.tsv]

Arms: NAME=ROWS, a v3-grid rows/ directory (<unit>/<key>/<config>/{coupling_m4e.npz, cell_confidence.csv.gz}). The
first arm is the reference of the comparison PDFs. Default: rna = the local 2026-11-04 RNA fits
(results/rna_lineage_discordance_20261110/inputs_A/v3_grid_20261104/kp/rows), whose M4-E gates equal the kp_rna arm
of the RNA + CNV runs for every cell (environment check 2026-11-27).
Other inputs (read-only):
  bundles  results/crispr_matrix_benchmark_20261108/bundles/*.pkl (49 units: 40 KP pairs, 5 KP pooled, 4 Quinn)
  clades   KP: results/rna_lineage_discordance_20261110/state_lineage_ext/all_cells__original/cells.tsv.gz (the A2
           clades: UPGMA on 1 - s within a tumour family, cut 0.5, clusters < 20 cells pooled as "minor"; minor and
           unassigned = no clade). Quinn: the bundle's LineageGroup.
Per unit and arm, the definition of 10_score_arms.py (same_clade, ev_share):
  F        the M4-E coupling on retained sources x retained targets, normalised to total mass 1
  blocks   F summed into source clade x target clade. Display only: a named clade with < 2% of the unit's cells on both
           sides is drawn inside "Other" (the 92_ rule, on all cells so every arm draws the same columns in the same
           order); the numbers are computed per cell, before merging.
  ribbons  same clade (source and target in one named clade), different clade (target has a clade, the source has
           another one or none), target without clade (not scored)
  bar      over the mass reaching targets with a clade: same clade / different clade; same clade = same_clade
Writes OUT/<arm>/{units.tsv, flows/<unit>.tsv, <group>/<unit>.{png,pdf}, all_units.pdf},
OUT/compare_<ref>_vs_<arm>.pdf (pages alternate the reference and that arm, unit by unit) and OUT/CAPTION.md. Text
notes are in the caption, not in the figures.
"""

from __future__ import annotations

import argparse
import importlib.util
import pickle
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RES = REPO / "results"
DISC = REPO / "lineage_validation" / "rna_lineage_discordance_20261110"
sys.path.insert(0, str(REPO / "realdata_benchmark" / "v3_grid" / "figures"))
sys.path.insert(0, str(REPO / "lineage_validation" / "crispr_matrix_benchmark_20261108"))
sys.path.insert(0, str(DISC))
import nbt_style as st  # noqa: E402
import lineage_tree as LT  # noqa: E402

CONFIGS = {"l5best": ("ranknm256-midrank__none", "ranknm256-midrank__none__scale__cos__pca50"),
           "logcpm_pca": ("logcpm__none", "logcpm__none__noscale__sqeuc__pca30")}
NO_CLADE = {"minor", "unassigned", "nan", "", "None"}
SPECIAL = ("minor", "Other", "unassigned")
OTHER_SHARE, MIN_RIBBON = 0.02, 0.002
C_SAME, C_DIFF, C_NONE = "#2C6E9B", "#D98C2B", "#B0B5B9"
C_RET, C_QUINN_BAR = "#5F666B", "#C9CED2"
ARM_TITLE = {"rna": "ConfidenceOT: RNA", "rna_cnv": "ConfidenceOT: RNA + CNV (infercnvpy)",
             "infercnvpy": "ConfidenceOT: RNA + CNV (infercnvpy)", "infercnv": "ConfidenceOT: RNA + CNV (inferCNV)",
             "pyinfercnv": "ConfidenceOT: RNA + CNV (pyinfercnv)", "copykat": "ConfidenceOT: RNA + CNV (CopyKAT)",
             "pycopykat": "ConfidenceOT: RNA + CNV (pycopykat)", "conicsmat": "ConfidenceOT: RNA + CNV (CONICSmat)",
             "genomicinstability_noref": "ConfidenceOT: RNA + CNV (genomicInstability)",
             "scevan": "ConfidenceOT: RNA + CNV (SCEVAN)"}


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


F92 = load("flow92", DISC / "92_flow_figure.py")          # ribbon(), spread(), STATE_COL


def unit_labels(b, kp, cl):
    sid, tid = np.asarray(b["source_ids"]).astype(str), np.asarray(b["target_ids"]).astype(str)
    if kp:
        ls = cl.clade.reindex(sid).fillna("unassigned").astype(str).to_numpy(dtype=object)
        lt = cl.clade.reindex(tid).fillna("unassigned").astype(str).to_numpy(dtype=object)
        ss = cl.state.reindex(sid).fillna("NA").astype(str).to_numpy(dtype=object)
        stt = cl.state.reindex(tid).fillna("NA").astype(str).to_numpy(dtype=object)
    else:
        def q(side, ids):
            s_ = pd.Series(np.asarray(b[f"{side}_lineage"]).astype(str), index=np.asarray(b[f"{side}_ids"]).astype(str))
            return s_[~s_.index.duplicated()].reindex(ids).fillna("unassigned").astype(str).to_numpy(dtype=object)
        ls, lt = q("source", sid), q("target", tid)
        ss, stt = np.full(len(sid), "NA", object), np.full(len(tid), "NA", object)
    for arr in (ls, lt):
        arr[np.isin(arr, list(NO_CLADE - {"minor"}))] = "unassigned"
    return sid, tid, ls, lt, ss, stt


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm", action="append", help="NAME=ROWS; repeatable, the first is the reference")
    ap.add_argument("--bundles", type=Path, default=RES / "crispr_matrix_benchmark_20261108" / "bundles")
    ap.add_argument("--inputs", type=Path, default=RES / "crispr_matrix_benchmark_20261108" / "inputs")
    ap.add_argument("--clades", type=Path, default=RES / "rna_lineage_discordance_20261110" / "state_lineage_ext" / "all_cells__original" / "cells.tsv.gz")
    ap.add_argument("--trees", type=Path, default=RES / "rna_lineage_discordance_20261110" / "explore" / "trees")
    ap.add_argument("--tag", default="l5best", choices=list(CONFIGS))
    ap.add_argument("--out", type=Path)
    ap.add_argument("--check", type=Path, help="10_score_arms.py units.tsv: compare same_clade / gates with its arm of the same name")
    a = ap.parse_args()
    default = RES / "rna_lineage_discordance_20261110" / "inputs_A" / "v3_grid_20261104" / "kp" / "rows"
    arms = dict(x.split("=", 1) for x in (a.arm or [f"rna={default}"]))
    ref = next(iter(arms))
    out = a.out or RES / "rna_cnv_clade_20261123" / f"cot_clade_flow_{a.tag}"
    for arm in arms:
        (out / arm / "flows").mkdir(parents=True, exist_ok=True)
    st.apply()
    cl = pd.read_csv(a.clades, sep="\t", dtype={"cell": str, "mouse": str}).set_index("cell")
    cl_fam = cl.reset_index()[["cell", "family", "clade"]]
    tables = {}

    def tree_of(fam):
        if not (a.trees / f"{fam}.npz").exists() and "t" not in tables:   # only when the cache lacks the family
            cot = load("cot", DISC / "10_crispr_ot.py"); bb = cot.bundles_module()
            tables["t"], tables["prior"] = bb.load_tables(a.inputs)["KPTracer"]
            tables["mc"] = __import__("matrix_core")
        return LT.family_tree(fam, cl_fam[cl_fam.family == fam], tables.get("t"), tables.get("prior"), tables.get("mc"), a.trees)

    key, cid = CONFIGS[a.tag]
    recs = {arm: [] for arm in arms}
    bun = sorted(a.bundles.glob("*.pkl"), key=lambda f: ("Quinn" in f.stem, f.stem))
    pdf_arm = {arm: PdfPages(out / arm / "all_units.pdf") for arm in arms}
    pdf_cmp = {arm: PdfPages(out / f"compare_{ref}_vs_{arm}.pdf") for arm in arms if arm != ref}
    for f in bun:
        b = pickle.load(open(f, "rb")); u = f.stem
        kp = b["dataset"] == "KPTracer"
        sid, tid, ls_all, lt_all, ss_all, st_all = unit_labels(b, kp, cl)
        # display groups from all cells of the unit: every arm draws the same clades in the same order
        fs = pd.Series(ls_all).value_counts(normalize=True); ft = pd.Series(lt_all).value_counts(normalize=True)
        allc = sorted(set(fs.index) | set(ft.index))
        small = [c for c in allc if c not in SPECIAL and fs.get(c, 0) < OTHER_SHARE and ft.get(c, 0) < OTHER_SHARE]
        mp = {c: ("Other" if c in small else c) for c in allc}
        gs_all = np.array([mp[c] for c in ls_all]); gt_all = np.array([mp[c] for c in lt_all])
        named = sorted({c for c in set(gs_all) | set(gt_all) if c not in SPECIAL})
        Z = None
        if kp and named:
            tree = tree_of(named[0].split("|")[0])
            order, pr = LT.pruned_order(tree, named)
            Z = (pr, tree["names"]) if tree is not None else None
        else:
            nt = pd.Series(gt_all).value_counts()
            order = sorted(named, key=lambda c: (-nt.get(c, 0), c))
        order = order + [c for c in SPECIAL if c in set(gs_all) | set(gt_all)]
        k = len(order); ix = {c: i for i, c in enumerate(order)}
        figs = {}
        for arm, rows in arms.items():
            d = Path(rows) / u / key / cid
            rec = {"unit": u, "dataset": b["dataset"], "level": u.split("__")[0], "mouse": str(b["mouse"]), "config": a.tag,
                   "arm": arm, "n_source": len(sid), "n_target": len(tid),
                   "merged_into_other": ", ".join(x.split("|")[-1] for x in small)}
            if not (d / "coupling_m4e.npz").exists():
                recs[arm].append(rec | {"status": "missing"}); print(u, arm, "missing"); continue
            z = np.load(d / "coupling_m4e.npz", allow_pickle=True)
            P = z["coupling"][np.ix_(pd.Index(z["source_ids"].astype(str)).get_indexer(sid),
                                     pd.Index(z["target_ids"].astype(str)).get_indexer(tid))].astype(np.float64)
            g = pd.read_csv(d / "cell_confidence.csv.gz", usecols=["method", "side", "observation_id", "retained"],
                            dtype={"observation_id": str})
            g = g[g.method == "M4-E"]
            keep = {s_: g[g.side == s_].drop_duplicates("observation_id").set_index("observation_id").retained.reindex(ids)
                    .fillna(False).to_numpy(bool) for s_, ids in (("source", sid), ("target", tid))}
            S, T = np.flatnonzero(keep["source"]), np.flatnonzero(keep["target"])
            rec |= {"source_retained": float(keep["source"].mean()), "target_retained": float(keep["target"].mean())}
            if len(S) == 0 or len(T) == 0 or P[np.ix_(S, T)].sum() <= 0:
                recs[arm].append(rec | {"status": "empty retained block"}); print(u, arm, "empty retained block"); continue
            cs, ct = ls_all[S], lt_all[T]
            Fc = P[np.ix_(S, T)]; Fc = Fc / Fc.sum()
            named_s = ~np.isin(cs, list(NO_CLADE)); named_t = ~np.isin(ct, list(NO_CLADE))
            same_cell = named_s[:, None] & named_t[None, :] & (cs[:, None] == ct[None, :])
            w = Fc.sum(0); ev_mass = float(w[named_t].sum())
            m_same = float(Fc[same_cell].sum())
            m_diff_named = float(Fc[np.ix_(named_s, named_t)].sum()) - m_same
            m_diff_nosrc = float(Fc[np.ix_(~named_s, named_t)].sum())
            rec |= {"status": "ok", "ev_share": ev_mass, "same_clade": m_same / ev_mass if ev_mass > 0 else np.nan,
                    "diff_clade_named_source": m_diff_named / ev_mass if ev_mass > 0 else np.nan,
                    "diff_clade_source_without_clade": m_diff_nosrc / ev_mass if ev_mass > 0 else np.nan,
                    "target_without_clade_mass": 1 - ev_mass, "retained_sources": len(S), "retained_targets": len(T),
                    "source_minor_share": float(np.mean(cs == "minor")), "target_minor_share": float(np.mean(ct == "minor"))}
            gs, gt = gs_all[S], gt_all[T]
            Os, Ot = np.eye(k)[[ix[c] for c in gs]], np.eye(k)[[ix[c] for c in gt]]
            cat_same = np.where(same_cell, Fc, 0.0)
            cat_none = Fc * (~named_t)[None, :]
            cat_diff = Fc - cat_same - cat_none
            M = {kn: Os.T @ X @ Ot for kn, X in (("same", cat_same), ("diff", cat_diff), ("none", cat_none))}
            pd.DataFrame([{"source_clade": order[i], "target_clade": order[j], "same_clade": M["same"][i, j],
                           "different_clade": M["diff"][i, j], "target_without_clade": M["none"][i, j]}
                          for i in range(k) for j in range(k)]).to_csv(out / arm / "flows" / f"{u}.tsv", sep="\t", index=False)
            grp = ("Quinn" if not kp else ("KP_pair" if rec["level"] == "L1" else "KP_pooled")) + f"_{rec['mouse']}"
            (out / arm / grp).mkdir(exist_ok=True)
            cells = pd.DataFrame([{"side": side, "clade": c, "retained": int((gg[keep[side]] == c).sum()),
                                   "rejected": int((gg[~keep[side]] == c).sum())}
                                  for side, gg in (("source", gs_all), ("target", gt_all)) for c in order])
            (out / arm / "cells").mkdir(exist_ok=True)
            cells.to_csv(out / arm / "cells" / f"{u}.tsv", sep="\t", index=False)
            fig = draw(u, b, kp, order, Z, M, gs, gt, ss_all[S], st_all[T], keep, rec, arm, cells)
            for ext in ("png", "pdf"):
                fig.savefig(out / arm / grp / f"{u}.{ext}", dpi=300 if ext == "png" else None)
            pdf_arm[arm].savefig(fig); figs[arm] = fig
            recs[arm].append(rec)
            print(f"{u} [{arm}]: same clade {rec['same_clade']:.3f}, ev {ev_mass:.3f}, "
                  f"retained {rec['source_retained']:.2f} / {rec['target_retained']:.2f}", flush=True)
        for arm, pdf in pdf_cmp.items():
            for nm in (ref, arm):
                if nm in figs:
                    pdf.savefig(figs[nm])
        for fig in figs.values():
            plt.close(fig)
    for pdf in list(pdf_arm.values()) + list(pdf_cmp.values()):
        pdf.close()
    for arm in arms:
        R = pd.DataFrame(recs[arm]); R.to_csv(out / arm / "units.tsv", sep="\t", index=False)
        if a.check and "same_clade" in R:
            c = pd.read_csv(a.check, sep="\t"); c = c[(c.arm == arm) & (c.config == a.tag)].set_index("unit")
            if len(c):
                j = R.set_index("unit")[["same_clade", "source_retained", "target_retained"]].join(
                    c[["same_clade", "source_retained", "target_retained"]], rsuffix="_10")
                for v in ("same_clade", "source_retained", "target_retained"):
                    print(f"check {arm} vs 10_score_arms: {v} max |diff| {np.nanmax(np.abs(j[v] - j[v + '_10'])):.2e}")
    (out / "CAPTION.md").write_text(caption(a.tag), encoding="utf-8")
    print(f"done -> {out}")


def draw(u, b, kp, order, Z, M, gs, gt, st_s, st_t, keep, rec, arm, cells):
    k = len(order)
    H0 = 4.9; Pc = max(1.1, 0.45 + 0.105 * k); H = H0 + Pc        # flow part as before, the cell panel below it
    yy = lambda f_, h_: [(f_ * H0 + Pc) / H, h_ * H0 / H]  # noqa: E731
    fig = plt.figure(figsize=(7.2, H))
    ax = fig.add_axes([0.0, *yy(0.25, 0.75)[:1], 1.0, yy(0.25, 0.75)[1]]); ax.set_xlim(0, 10); ax.set_ylim(0, 1); ax.axis("off")
    XS0, XS1, XT0, XT1 = 2.25, 2.5, 7.5, 7.75
    gap = 0.012; top = 0.80; Htot = 0.74 - gap * (k - 1)
    tot = sum(m.sum() for m in M.values())
    U = M["same"] + M["diff"] + M["none"]
    # Each side fills its column with retained mass (solid) + rejected cells (dashed, no mass). A rejected cell is drawn
    # as tall as an average retained cell of its side, so the dashed share of a column = the side's rejected share.
    cnt = {sd: cells[cells.side == sd].set_index("clade").reindex(order).fillna(0) for sd in ("source", "target")}
    rr = {sd: cnt[sd].rejected.to_numpy(float) / max(int(keep[sd].sum()), 1) for sd in cnt}
    sc_s, sc_t = Htot / (1 + rr["source"].sum()), Htot / (1 + rr["target"].sum())
    hs = U.sum(1) / tot * sc_s; ht = U.sum(0) / tot * sc_t
    ds = rr["source"] * sc_s; dt = rr["target"] * sc_t
    ys = top - np.r_[0, np.cumsum((hs + ds)[:-1] + gap)]; yt = top - np.r_[0, np.cumsum((ht + dt)[:-1] + gap)]

    def col_bar(x0, x1, ytops, hh, labs, states, dd):
        for i, c in enumerate(order):
            if dd[i] > 0:
                ax.add_patch(Rectangle((x0, ytops[i] - hh[i] - dd[i]), x1 - x0, dd[i], facecolor="white",
                                       edgecolor=st.INK, lw=0.5, linestyle=(0, (2.2, 1.6))))
            if hh[i] <= 0:
                continue
            m = labs == c; y = ytops[i]
            comp = pd.Series(states[m]).value_counts(normalize=True) if (m.any() and kp) else pd.Series({"NA": 1.0})
            for s_, fr in comp.items():
                col = F92.STATE_COL.get(s_, "#E3E6E8") if kp else C_QUINN_BAR
                ax.add_patch(Rectangle((x0, y - fr * hh[i]), x1 - x0, fr * hh[i], facecolor=col, edgecolor="none"))
                y -= fr * hh[i]
            ax.add_patch(Rectangle((x0, ytops[i] - hh[i]), x1 - x0, hh[i], facecolor="none", edgecolor=st.INK, lw=0.5))
    col_bar(XS0, XS1, ys, hs, gs, st_s, ds); col_bar(XT0, XT1, yt, ht, gt, st_t, dt)
    kinds = (("same", C_SAME, 0.85), ("diff", C_DIFF, 0.80), ("none", C_NONE, 0.65))
    src_port, tgt_port = {}, {}; y = ys.copy()
    for i in range(k):
        for j in range(k):
            for kn, _, _ in kinds:
                h = M[kn][i, j] / tot * sc_s; src_port[(i, j, kn)] = (y[i] - h, y[i]); y[i] -= h
    y = yt.copy()
    for j in range(k):
        for i in range(k):
            for kn, _, _ in kinds:
                h = M[kn][i, j] / tot * sc_t; tgt_port[(i, j, kn)] = (y[j] - h, y[j]); y[j] -= h
    undrawn = 0.0
    for kn, colr, al in kinds:
        for i in range(k):
            for j in range(k):
                v = M[kn][i, j]
                if v <= 0:
                    continue
                if v / tot < MIN_RIBBON:
                    undrawn += v; continue
                a0, a1 = src_port[(i, j, kn)]; b0, b1 = tgt_port[(i, j, kn)]
                F92.ribbon(ax, XS1, XT0, a1, a0, b1, b0, colr, alpha=al)
    rec["ribbon_mass_not_drawn"] = undrawn / tot
    nice = lambda c: c.split("|")[-1]  # noqa: E731
    TIP = 1.25; LG = 0.03
    src = [i for i in range(k) if hs[i] + ds[i] > 0]; tgt = [i for i in range(k) if ht[i] + dt[i] > 0]
    ly_s = dict(zip(src, F92.spread([ys[i] - (hs[i] + ds[i]) / 2 for i in src], LG, 0.03, top)))
    ly_t = dict(zip(tgt, F92.spread([yt[i] - (ht[i] + dt[i]) / 2 for i in tgt], LG, 0.03, top)))
    def lab(c, side):
        r_ = cnt[side].loc[c]
        return f"{nice(c)} ({int(r_.retained)}" + (f" / {int(r_.rejected)}" if r_.rejected else "") + ")"
    xl = TIP + 0.05 if Z is not None else 1.0
    for i in src:
        c = order[i]; yc = ys[i] - (hs[i] + ds[i]) / 2; yl = ly_s[i]
        ax.text(xl, yl, lab(c, "source"), ha="left", va="center",
                fontsize=st.FS_TICK if c not in SPECIAL else st.FS_MIN, color=st.INK)
        ax.plot([XS0 - 0.14, XS0 - 0.05, XS0], [yl, yl, yc], color="#9AA0A6", lw=0.4)
    for i in tgt:
        c = order[i]; yc = yt[i] - (ht[i] + dt[i]) / 2; yl = ly_t[i]
        ax.text(XT1 + 0.12, yl, lab(c, "target"), ha="left", va="center",
                fontsize=st.FS_TICK if c not in SPECIAL else st.FS_MIN, color=st.INK)
        if abs(yl - yc) > 1e-6:
            ax.plot([XT1, XT1 + 0.04, XT1 + 0.1], [yc, yl, yl], color="#9AA0A6", lw=0.4)
    if Z is not None and Z[0] is not None and Z[0][0] != "leaf":
        y_of = {order[i]: ly_s[i] for i in src if order[i] not in SPECIAL}
        for c in [c for c in order if c not in SPECIAL and c not in y_of and c in set(gt)]:
            y_of[c] = ly_t[order.index(c)]
        LT.draw_pruned(ax, Z[0], Z[1], y_of, 0.1, TIP, y_bar=0.015, color=st.INK, fontsize=st.FS_MIN)
    parts = u.split("__")
    if kp:
        tsites = sorted(pd.Series(b["target_site"]).unique())
        tsite = tsites[0] if len(tsites) == 1 else f"{len(tsites)} sites ({', '.join(s_.split('_')[-1] for s_ in tsites)})"
        s_title, t_title = f"Source: {parts[2]} (primary)", f"Target: {tsite} (metastasis)"
    else:
        s_title, t_title = f"Quinn {parts[1].split('_')[-1]} source: {parts[2]} (lung)", "Target: metastases"
    ax.text(5.0, 0.99, ARM_TITLE.get(arm, arm), ha="center", va="top", fontsize=st.FS_TITLE, fontweight="bold", color=st.INK)
    for xc, title, side in ((1.9, s_title, "source"), (8.1, t_title, "target")):
        ax.text(xc, 0.99, title, ha="center", va="top", fontsize=st.FS_TITLE)
        r = keep[side].mean(); n = len(keep[side])
        ax.add_patch(Rectangle((xc - 0.75, 0.925), 1.5 * r, 0.022, facecolor=C_RET, edgecolor=st.INK, lw=0.3))
        ax.add_patch(Rectangle((xc - 0.75 + 1.5 * r, 0.925), 1.5 * (1 - r), 0.022, facecolor="white", edgecolor=st.INK, lw=0.3))
        ax.text(xc, 0.912, f"M4-E retained {r:.0%} of {n} cells", ha="center", va="top", fontsize=st.FS_MIN, color=st.INK)
    x = 1.15
    for nm, colr in (("Same clade", C_SAME), ("Different clade", C_DIFF), ("Target without clade (not scored)", C_NONE)):
        ax.add_patch(Rectangle((x, 0.857), 0.2, 0.024, facecolor=colr, edgecolor="none", alpha=0.85))
        ax.text(x + 0.26, 0.869, nm, fontsize=st.FS_TICK, va="center", color=st.INK)
        x += 0.45 + 0.072 * len(nm)
    ax.add_patch(Rectangle((x, 0.857), 0.2, 0.024, facecolor="white", edgecolor=st.INK, lw=0.5, linestyle=(0, (2.2, 1.6))))
    ax.text(x + 0.26, 0.869, "Rejected cells (no mass)", fontsize=st.FS_TICK, va="center", color=st.INK)
    if kp:
        present = [s_ for s_ in F92.STATE_COL if s_ in set(st_s) | set(st_t)]
        lx = fig.add_axes([0.0, *yy(0.155, 0.07)[:1], 1.0, yy(0.155, 0.07)[1]]); lx.axis("off"); lx.set_xlim(0, 10); lx.set_ylim(0, 2)
        lx.text(0.15, 1.5, "Bar fill = RNA state:", fontsize=st.FS_MIN, va="center", color=st.INK)
        x, row = 1.35, 1.5
        for s_ in present:
            w_ = 0.32 + 0.058 * len(s_)
            if x + w_ > 9.9:
                x, row = 1.35, row - 1
            lx.add_patch(Rectangle((x, row - 0.3), 0.14, 0.6, facecolor=F92.STATE_COL[s_], edgecolor="none"))
            lx.text(x + 0.18, row, s_, fontsize=st.FS_MIN, va="center", color=st.INK)
            x += w_
    bx = fig.add_axes([0.30, *yy(0.03, 0.10)[:1], 0.50, yy(0.03, 0.10)[1]]); bx.set_xlim(0, 1); bx.set_ylim(-0.6, 1.6); bx.axis("off")
    bx.text(0, 1.3, f"Mass reaching targets with a clade ({rec['ev_share']:.0%} of the retained coupling)",
            fontsize=st.FS_TITLE, va="center", color=st.INK)
    xx = 0
    for v, colr, nm in ((rec["same_clade"], C_SAME, "Same clade"), (1 - rec["same_clade"], C_DIFF, "Different clade")):
        bx.barh(0, v, left=xx, color=colr, height=0.7, edgecolor="white", lw=0.6)
        lab = f"{nm} {v:.0%}"
        if v >= 0.06 + 0.012 * len(lab):
            bx.text(xx + v / 2, 0, lab, ha="center", va="center", fontsize=st.FS_TICK, color="white")
        elif v > 0:
            bx.text(1.01 if xx > 0 else -0.01, 0, lab, ha="left" if xx > 0 else "right", va="center", fontsize=st.FS_MIN, color=st.INK)
        xx += v
    # cell panel: every clade of the unit (also those M4-E rejects entirely), retained and rejected cells per side
    nice = lambda c: c.split("|")[-1]  # noqa: E731
    h_ax = (Pc - 0.55) / H
    for x0, side, ttl in ((0.10, "source", "Source cells by clade"), (0.60, "target", "Target cells by clade")):
        cx = fig.add_axes([x0, 0.30 / H, 0.30, h_ax])
        c = cells[cells.side == side].set_index("clade").reindex(order).fillna(0)
        xmax = float((c.retained + c.rejected).max()) or 1.0                  # per side: source and target differ in size
        yv = np.arange(k)[::-1]
        cx.barh(yv, c.retained, color=C_RET, height=0.62, edgecolor=st.INK, lw=0.3)
        cx.barh(yv, c.rejected, left=c.retained, color="white", height=0.62, edgecolor=st.INK, lw=0.3)
        for yv_, (cl_, r_) in zip(yv, c.iterrows()):
            n_ = r_.retained + r_.rejected
            if n_ > 0:
                cx.text(n_ + 0.01 * xmax, yv_, f"{int(r_.retained)} / {int(r_.rejected)}" + (f" ({r_.rejected / n_:.0%} rejected)" if r_.rejected else ""),
                        va="center", ha="left", fontsize=st.FS_MIN, color=st.INK)
        cx.set_yticks(yv); cx.set_yticklabels([nice(c_) for c_ in order], fontsize=st.FS_MIN)
        cx.set_xlim(0, xmax * 1.45); cx.set_ylim(-0.6, k - 0.4)
        cx.tick_params(axis="x", labelsize=st.FS_MIN); cx.set_xlabel("cells (retained / rejected)", fontsize=st.FS_MIN)
        for sp in ("top", "right"):
            cx.spines[sp].set_visible(False)
        cx.set_title(ttl, fontsize=st.FS_TITLE, loc="left", color=st.INK)
    lg = fig.add_axes([0.42, (Pc - 0.22) / H, 0.16, 0.12 / H]); lg.axis("off"); lg.set_xlim(0, 1); lg.set_ylim(0, 1)
    for i_, (nm, fc) in enumerate((("retained", C_RET), ("rejected", "white"))):
        lg.add_patch(Rectangle((0.05 + 0.5 * i_, 0.25), 0.1, 0.5, facecolor=fc, edgecolor=st.INK, lw=0.3))
        lg.text(0.18 + 0.5 * i_, 0.5, nm, va="center", fontsize=st.FS_MIN, color=st.INK)
    return fig


def caption(tag):
    return f"""# ConfidenceOT clade-to-clade flow ({tag}), one figure per unit and arm

Generated by `lineage_validation/rna_cnv_clade_20261123/20_cot_clade_flow.py`. All fits are v3 grid M4-E (frozen
calibration v3, acceptance 0.99). The RNA arm is the 2026-11-04 fit, whose gates equal kp_rna. The RNA + CNV arms are
the beta 1 runs (c_rna / median + c_cnv / median, CNV PCA 30).

- **Header.** The arm. For each side, the share of the unit's cells that M4-E retains (dark) or rejects (white).
- **Columns.** Source cells (left) and target cells (right), stacked by CRISPR clade.
  - Solid segment: the clade's retained cells, height = their share of the retained coupling mass.
  - Dashed segment directly below it: the clade's rejected cells (no mass). On each side a rejected cell is drawn as
    tall as an average retained cell (retained mass / retained cells), so the dashed share of a column equals the
    side's rejected share; a clade that is rejected entirely is a dashed box only.
  - KP clades are the A2 clades of the original annotation (UPGMA on 1 - s within a tumour family, cut 0.5). They are
    ordered by the family's clade tree (average linkage on the mean 1 - s between clades; a summary of the edits, not
    the authors' Cassiopeia tree).
  - Quinn clades are the authors' LineageGroups, ordered by target cell count. They have no tree.
  - The numbers in brackets are retained cells / rejected cells.
  - Clade groups and order are fixed per unit from all of its cells, so every arm draws the same columns.
- **Special groups.**
  - "minor": the cells of KP clusters with < 20 cells, pooled. They count as no clade.
  - "unassigned": cells without a clade.
  - "Other": named clades with < 2% of the unit's cells on both sides, merged for display only. The numbers are
    computed per cell, before merging.
- **Bar fill.** The authors' RNA state of the cells (KP). Quinn has no state annotation, so its bars are grey.
- **Ribbon width.** The M4-E coupling mass between a source and a target clade, on the retained cells, normalised to
  1. It is clade-level mass, not cell-to-cell matches.
  - Blue: source and target in the same named clade.
  - Orange: the target has a clade and the source has another one, or none.
  - Grey: the target has no clade (not scored).
  - Ribbons below 0.2% of the mass are not drawn (units.tsv `ribbon_mass_not_drawn`), but they are kept in the bar.
- **Bottom bar.** Of the mass that reaches targets with a clade, the same-clade and different-clade shares. The
  same-clade share is the same_clade of `10_score_arms.py`. The header gives that mass as a share of all retained
  mass (ev_share).
- No chance baseline (user 2026-11-23). units.tsv splits the different-clade share into sources with another clade
  and sources without one, and gives the minor share of retained cells per side.
"""


if __name__ == "__main__":
    main()
