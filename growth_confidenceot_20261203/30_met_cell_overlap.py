"""Metastasis-cell clade match (user 2026-12-03: "就看clade overlap，现在改成metastasis的cell clade overlap"; definition
user 2026-12-06: "metastasis retained的细胞，细胞跟原来clade的匹配，匹配的定义应该是transition概率最大的细胞"),
read-only on finished v3-grid rows.

    python growth_confidenceot_20261203/30_met_cell_overlap.py --arm baseline=ROOT --arm A=ROOT ...         --bundles CRISPR_BUNDLES --clades CELLS_TSV_GZ --out OUT [--units U ...] [--stdout]

Units, configurations, clades, cell gates and couplings exactly as 10_score_arms.py (its load / clade_of / CONFIGS are
imported, not copied): the 49 bundle units, l5best and logcpm_pca, M4-E coupling.

J_R = retained metastasis (target) cells with a clade (minor / unassigned = no clade, not in J_R). For each j in J_R:
    i*(j) = argmax over retained primary (source) cells i of P_ij   (the largest backward transition probability
            P_ij / sum_i P_ij; the denominator is constant in i)
    match_j = 1 if clade(i*(j)) = clade(j), else 0
    met_cell_match = mean of match_j over J_R
A primary cell without a clade never matches. A j that receives no mass from retained primaries has no i* and counts
as 0 (n_met_zero_mass). Ties for the largest P_ij take the first cell (n_met_ties reported). Reported with |J|, |J_R|,
both sides' retained fractions, and 10_'s mass-weighted same_clade for continuity. No chance baseline (user
2026-11-23). Writes OUT/met_cell_overlap.tsv; refuses to overwrite.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
import importlib.util
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("score_arms_10", REPO / "lineage_validation" / "rna_cnv_clade_20261123" / "10_score_arms.py")
S10 = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(S10)


def met_cell_match(g: pd.DataFrame, P: np.ndarray, sid, tid, cs_of: np.ndarray, ct_of: np.ndarray) -> dict:
    gs = g[g.side == "source"].drop_duplicates("observation_id").set_index("observation_id")
    gt = g[g.side == "target"].drop_duplicates("observation_id").set_index("observation_id")
    s = gs.retained.reindex(sid).fillna(False).to_numpy(bool); t = gt.retained.reindex(tid).fillna(False).to_numpy(bool)
    J = np.array([bool(c) for c in ct_of])
    rec = {"n_met_clade": int(J.sum()), "n_met_clade_retained": int((J & t).sum()),
           "source_retained": float(s.mean()), "target_retained": float(t.mean())}
    if not J.any():
        return rec | {"status": "no metastasis cell with a clade"}
    JR = np.flatnonzero(J & t)
    if not len(JR) or not s.any():
        return rec | {"status": "no retained metastasis cell with a clade" if not len(JR) else "no retained source",
                      "met_cell_match": 0.0 if len(JR) else np.nan}
    Ps = P[s][:, JR]; cs = cs_of[s]; ct = ct_of[JR]
    col = Ps.max(axis=0)
    top = Ps.argmax(axis=0)
    ties = int((((Ps == col[None, :]).sum(axis=0) > 1) & (col > 0)).sum())
    match = (col > 0) & (cs[top] == ct)
    return rec | {"status": "ok", "n_met_zero_mass": int((col <= 0).sum()), "n_met_ties": ties,
                  "met_cell_match": float(match.mean())}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--arm", action="append", required=True, help="NAME=ROOT (a v3-grid root with rows/)")
    ap.add_argument("--bundles", type=Path, required=True)
    ap.add_argument("--clades", type=Path, required=True)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--units", nargs="*", default=None, help="only these bundle units (tests)")
    ap.add_argument("--stdout", action="store_true", help="print the table, write nothing (tests)")
    a = ap.parse_args()
    if not a.stdout:
        if a.out is None:
            raise SystemExit("--out or --stdout")
        if (a.out / "met_cell_overlap.tsv").exists():
            raise SystemExit(f"{a.out}/met_cell_overlap.tsv exists; not overwritten")
    arms = dict(x.split("=", 1) for x in a.arm)
    c = pd.read_csv(a.clades, sep="\t", usecols=["cell", "family", "clade"], dtype=str)
    ok = ~c.clade.fillna("").isin(S10.NO_CLADE)
    kp_map = dict(zip(c.cell[ok], c.family[ok] + "/" + c.clade[ok]))
    rows = []
    for f in sorted(a.bundles.glob("*.pkl")):
        u = f.stem
        if a.units and u not in a.units:
            continue
        b = pickle.load(open(f, "rb"))
        for cname, (key, cid) in S10.CONFIGS.items():
            for arm, root in arms.items():
                d = Path(root) / "rows" / u / key / cid
                base = {"unit": u, "dataset": b["dataset"], "level": u.split("__")[0], "mouse": str(b["mouse"]),
                        "config": cname, "arm": arm}
                if not (d / "coupling_m4e.npz").exists():
                    rows.append(base | {"status": "missing"}); continue
                g, P, sid, tid = S10.load(d)
                cs, ct = S10.clade_of(b, kp_map, sid, "source"), S10.clade_of(b, kp_map, tid, "target")
                m = S10.same_clade(g, P, sid, tid, cs, ct)
                rows.append(base | met_cell_match(g, P, sid, tid, cs, ct) | {"same_clade_mass": m.get("same_clade", np.nan)})
        print(u, flush=True, file=sys.stderr)
    t = pd.DataFrame(rows)
    if a.stdout:
        with pd.option_context("display.width", 250, "display.max_columns", 30):
            print(t.drop(columns=["dataset", "mouse"]).to_string(index=False))
        return
    a.out.mkdir(parents=True, exist_ok=True)
    t.to_csv(a.out / "met_cell_overlap.tsv", sep="\t", index=False)
    print(f"{len(t)} rows -> {a.out}/met_cell_overlap.tsv")


if __name__ == "__main__":
    main()
